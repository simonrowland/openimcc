from __future__ import annotations

import math
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest

import openimcc.mqm_mgo_sio2 as mqm_mgo_sio2_module
from openimcc import kernel as kernel_module
from openimcc import (
    ImccCompositionOutsideValidatedEnvelopeError,
    ImccMQMCandidateNonconvexError,
    ImccMQMCandidateOutOfScopeError,
    ImccNonconvergenceError,
    evaluate,
    evaluate_mgo_sio2_mqm,
    evaluate_redox,
    load_datapack,
    load_profile,
)
from openimcc._constants import R_J_MOL_K
from openimcc.equilibrium import CrystalCandidate, equilibrate
from openimcc.gas import load_gas_datapack, species_thermo
from openimcc.kernel import (
    _mqm_candidate_excess_hessian,
    _mqm_candidate_gibbs_j_mol,
    _mqm_excess_gibbs_j_mol,
    _mqm_free_pool_state,
    _minimum_gibbs_stable_mqm_root,
    _solve_species_pair_active,
)
from openimcc.mqm_mgo_sio2 import (
    _mixing_excess_gibbs_derivative_j_mol,
    _mixing_gibbs_j_mol,
    _wu_liquid_gibbs_j_mol,
)

ROOT = Path(__file__).resolve().parents[1]


_MARKOVA_PANEL_VI_WT = (
    (2069.15, {"SiO2": 35.57, "Al2O3": 7.39, "FeO": 1.11, "MgO": 44.67, "CaO": 11.27}),
    (2156.15, {"SiO2": 13.60, "Al2O3": 13.09, "FeO": 1.79, "MgO": 46.61, "CaO": 16.34}),
)
_OXIDE_MOLAR_MASS = {
    "SiO2": 60.0843, "Al2O3": 101.9613, "FeO": 71.8444,
    "MgO": 40.3044, "CaO": 56.0774,
}
_HASHIMOTO_START = {
    "SiO2": 0.3379238246485715,
    "Al2O3": 0.01776054124964631,
    "FeO": 0.2794942400441881,
    "MgO": 0.3389669610365858,
    "CaO": 0.02585443302100831,
}
_CAS_ZERO_MG = {"SiO2": 0.50, "Al2O3": 0.20, "CaO": 0.20, "Na2O": 0.10}
_MNO_BASALT = {
    "SiO2": 30.0,
    "MgO": 40.0,
    "FeO": 10.4,
    "CaO": 8.0,
    "Al2O3": 8.0,
    "TiO2": 2.06,
    "Na2O": 0.77,
    "K2O": 0.61,
    "MnO": 0.16,
}


def _mole_fractions_from_wt(weight_percent: dict[str, float]) -> dict[str, float]:
    moles = {
        oxide: amount / _OXIDE_MOLAR_MASS[oxide]
        for oxide, amount in weight_percent.items()
    }
    total = math.fsum(moles.values())
    return {oxide: amount / total for oxide, amount in moles.items()}


def _mqm_edge_series_reference(
    y_sio2: float, temperature: float
) -> tuple[float, float, float, float, float]:
    """Derived O(t^2) edge series: gE, dgE/dy, gE'', muMgE, muSiE."""
    z_mgo, z_sio2 = 1.37744375, 2.7548875
    rt = R_J_MOL_K * temperature
    if y_sio2 < 0.5:
        t = y_sio2
        delta_0 = -86090.0
        d_delta_dy_0 = -48974.0 + 37.656 * temperature
        pair_constant = math.exp(-delta_0 / rt)
        a = z_sio2 * delta_0 / 2.0
        b = z_sio2**2 / (2.0 * z_mgo) * (
            d_delta_dy_0 - delta_0 / pair_constant
            + rt * (1.0 - (1.0 + math.log(pair_constant)) / pair_constant)
        )
        derivative = a + 2.0 * b * t
        mu_mgo = -b * t**2
        mu_sio2 = derivative - b * t**2
    else:
        t = 1.0 - y_sio2
        delta_1 = 193045.0 - 87.864 * temperature
        d_delta_dy_1 = 2247789.0 - 840.984 * temperature
        pair_constant = math.exp(-delta_1 / rt)
        a = z_mgo * delta_1 / 2.0
        b = z_mgo**2 / (2.0 * z_sio2) * (
            -d_delta_dy_1 - delta_1 / pair_constant
            + rt * (1.0 - (1.0 + math.log(pair_constant)) / pair_constant)
        )
        derivative = -a - 2.0 * b * t
        mu_mgo = -derivative - b * t**2
        mu_sio2 = -b * t**2
    return a * t + b * t**2, derivative, 2.0 * b, mu_mgo, mu_sio2


def test_binary_join_matches_wu_standard_mixing_before_conversion() -> None:
    temperature = 1873.15
    profile = load_profile("mqm-candidate")
    standards = load_gas_datapack()
    for x_sio2 in (0.10, 0.30, 0.50, 0.563):
        composition = {"MgO": 1.0 - x_sio2, "SiO2": x_sio2}
        result = evaluate(
            composition, temperature, profile=profile, allow_extrapolation=True,
        )
        binary = evaluate_mgo_sio2_mqm(composition, temperature)
        for oxide, candidate_activity, converted_activity in (
            ("MgO", result.activity("MgO"), binary.a_mgo),
            ("SiO2", result.activity("SiO2"), binary.a_sio2),
        ):
            standard_shift = (
                _wu_liquid_gibbs_j_mol(oxide, temperature)
                - species_thermo(oxide, "l", temperature, standards).G_J_mol
            )
            wu_activity = converted_activity * math.exp(
                -standard_shift / (R_J_MOL_K * temperature)
            )
            assert candidate_activity == pytest.approx(
                wu_activity, rel=1.0e-9, abs=0.0
            )


def test_mg_free_cas_na_face_is_out_of_scope_and_default_is_unchanged() -> None:
    temperature = 1800.0
    before = evaluate(_CAS_ZERO_MG, temperature, allow_extrapolation=True)
    with pytest.raises(ImccMQMCandidateOutOfScopeError) as refusal:
        evaluate(
            _CAS_ZERO_MG, temperature, profile="mqm-candidate",
            allow_extrapolation=True,
        )
    after = evaluate(_CAS_ZERO_MG, temperature, allow_extrapolation=True)

    assert refusal.value.code == "imcc_mqm_candidate_binary_only"
    assert before.parent_activity.tobytes() == after.parent_activity.tobytes()
    assert before.parent_gamma.tobytes() == after.parent_gamma.tobytes()
    assert before.parent_x_star.tobytes() == after.parent_x_star.tobytes()
    assert before.D == after.D


def test_exposed_mg_free_sodium_silicate_is_outside_candidate_scope() -> None:
    # Tsaplin et al. (2000), Table 1, x(Na2O)=0.291 and 1673 K; this
    # historical Mg-free control is now refused by the binary-only profile.
    composition = {"Na2O": 0.291, "SiO2": 0.709}
    evaluate(composition, 1673.0, allow_extrapolation=True)
    with pytest.raises(ImccMQMCandidateOutOfScopeError) as refusal:
        evaluate(
            composition, 1673.0, profile="mqm-candidate",
            allow_extrapolation=True,
        )
    assert refusal.value.code == "imcc_mqm_candidate_binary_only"


def test_exposed_mare_basalt_is_refused_as_multicomponent() -> None:
    composition = {
        "SiO2": 45, "TiO2": 3, "Al2O3": 10, "FeO": 19,
        "MgO": 10, "CaO": 11, "Na2O": 0.4, "K2O": 0.1,
    }
    with pytest.raises(ImccMQMCandidateOutOfScopeError) as refusal:
        evaluate(
            composition,
            1800.0,
            basis_type="wt",
            profile="mqm-candidate",
            allow_extrapolation=True,
            max_iter=1,
        )
    assert refusal.value.code == "imcc_mqm_candidate_binary_only"


def test_composition_envelope_refusal_precedes_mqm_scope_refusal() -> None:
    composition = {"MgO": 20.0, "SiO2": 20.0, "Na2O": 60.0}
    with pytest.raises(ImccCompositionOutsideValidatedEnvelopeError):
        evaluate(composition, 1873.0, profile="mqm-candidate")

    with pytest.raises(ImccMQMCandidateOutOfScopeError) as refusal:
        evaluate(
            composition, 1873.0, profile="mqm-candidate",
            allow_out_of_envelope=True,
        )
    assert refusal.value.code == "imcc_mqm_candidate_binary_only"


def test_selector_chooses_stable_root_when_direct_and_continuation_compete(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    x_target = np.asarray((0.45, 0.54, 0.01))
    nu = np.asarray(((2.0,), (0.0,), (0.0,)))
    ln_k = np.asarray((6.25,))
    formula_units = np.asarray((2.0,))
    temperature = 1960.0
    parent_names = ("MgO", "SiO2", "Na2O")
    block = load_profile("mqm-candidate").melt_pack.mqm_candidate

    def solve() -> tuple[
        np.ndarray, np.ndarray, float, int, float, float, float, str, int
    ]:
        return _solve_species_pair_active(
            x_target,
            nu,
            ln_k,
            formula_units,
            None,
            temperature,
            1.0e-12,
            100,
            mqm_candidate=block,
            parent_names=parent_names,
        )

    # Isolate speciation-root ranking from the independent pool-split test.
    monkeypatch.setattr(mqm_mgo_sio2_module, "_two_liquid_bounds", lambda _t: None)
    original_selector = kernel_module._minimum_gibbs_stable_mqm_root
    selector_calls: list[tuple[list[tuple[Any, float]], Any, float]] = []

    def observe_selection(
        roots: Any, gibbs_energy: Any, stability_tolerance: float
    ) -> Any:
        candidates = list(roots)
        selected = original_selector(candidates, gibbs_energy, stability_tolerance)
        selector_calls.append((candidates, selected, stability_tolerance))
        return selected

    monkeypatch.setattr(
        kernel_module, "_minimum_gibbs_stable_mqm_root", observe_selection
    )
    outcome = solve()
    species_x = np.concatenate((np.exp(outcome[0]), outcome[1]))
    nullspace = np.vstack((-nu, np.eye(nu.shape[1])))
    ideal_projected = R_J_MOL_K * temperature * (
        nullspace.T @ (nullspace / species_x[:, None])
        - np.outer(np.sum(nullspace, axis=0), np.sum(nullspace, axis=0))
    )
    excess_hessian, _g_excess, _pool_y = _mqm_candidate_excess_hessian(
        species_x, temperature, parent_names
    )
    projected = ideal_projected + nullspace.T @ excess_hessian @ nullspace
    diagonal = np.diag(projected)
    scale = 1.0 / np.sqrt(diagonal)
    least_eigenvalue = float(np.linalg.eigvalsh(
        projected * scale[:, None] * scale[None, :]
    )[0])
    assert least_eigenvalue >= -1.0e-12
    assert outcome[4] <= 2.0e-12

    assert selector_calls
    candidates, selected, tolerance = selector_calls[0]
    assert candidates
    assert all(eigenvalue >= -tolerance for _root, eigenvalue in candidates)
    assert selected[1] == pytest.approx(species_x, abs=1.0e-12)


def test_mqm_selector_filters_unstable_root_before_gibbs_ranking() -> None:
    roots = (
        ("lower-energy unstable direct root", -1.0e-6),
        ("stable continuation root", 1.0e-3),
        ("higher-energy stable root", 2.0e-3),
    )
    energies = {
        "lower-energy unstable direct root": -170.56,
        "stable continuation root": 0.0,
        "higher-energy stable root": 1.0,
    }
    ranked: list[str] = []

    def gibbs_energy(root: str) -> float:
        ranked.append(root)
        return energies[root]

    selected = _minimum_gibbs_stable_mqm_root(roots, gibbs_energy, 1.0e-12)

    assert selected == "stable continuation root"
    assert ranked == ["stable continuation root", "higher-energy stable root"]


def test_mqm_gap_filter_precedes_root_deduplication_independent_of_order(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    x_target = np.asarray((0.4, 0.6))
    nu = np.empty((2, 0))
    ln_k = np.empty(0)
    formula_units = np.empty(0)
    parent_names = ("MgO", "SiO2")
    block = load_profile("mqm-candidate").melt_pack.mqm_candidate
    edge = 0.6 - mqm_mgo_sio2_module._BINODAL_STEP
    inside_gap = edge + 2.0e-9
    outside_gap = edge - 2.0e-9
    endpoints = (inside_gap, outside_gap)

    monkeypatch.setattr(
        mqm_mgo_sio2_module, "_two_liquid_bounds", lambda _temperature: (0.6, 0.8)
    )
    monkeypatch.setattr(
        kernel_module,
        "_solve_active",
        lambda *_args, **_kwargs: (np.log(x_target), np.empty(0)),
    )

    def residual_jacobian(
        z: np.ndarray,
        _target: np.ndarray,
        _nu: np.ndarray,
        _ln_k: np.ndarray,
        _formula_units: np.ndarray,
        _temperature: float,
        _parents: tuple[str, ...],
        _strength: float = 1.0,
    ) -> tuple[np.ndarray, np.ndarray, float, np.ndarray]:
        species_x = np.exp(z)
        return np.zeros(2), species_x, 1.0, np.zeros((2, 2))

    monkeypatch.setattr(
        kernel_module, "_mqm_candidate_residual_jacobian", residual_jacobian
    )

    selected_silica_fractions = []
    for ordered_endpoints in (endpoints, endpoints[::-1]):
        direct_targets = (
            *ordered_endpoints,
            ordered_endpoints[0],
            ordered_endpoints[1],
            ordered_endpoints[0],
        )
        direct_calls = 0

        def least_squares(_fun: Any, _start: np.ndarray, **_kwargs: Any) -> Any:
            nonlocal direct_calls
            if direct_calls >= len(direct_targets):
                raise ValueError("stop continuation attempts in the fixture")
            silica_fraction = direct_targets[direct_calls]
            direct_calls += 1
            return SimpleNamespace(
                x=np.log((1.0 - silica_fraction, silica_fraction)), nfev=1
            )

        monkeypatch.setattr(kernel_module, "least_squares", least_squares)
        result = _solve_species_pair_active(
            x_target,
            nu,
            ln_k,
            formula_units,
            None,
            1960.0,
            1.0e-12,
            10,
            mqm_candidate=block,
            parent_names=parent_names,
        )
        selected_silica_fractions.append(float(np.exp(result[0])[1]))

    assert selected_silica_fractions == pytest.approx(
        [outside_gap, outside_gap], abs=1.0e-12
    )


def test_continuation_endpoint_agrees_with_direct_root_when_branches_match(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    x_target = np.asarray((0.4, 0.6))
    nu = np.asarray(((1.0,), (1.0,)))
    ln_k = np.asarray((1.0,))
    formula_units = np.asarray((2.0,))
    temperature = 2500.0
    parent_names = ("MgO", "SiO2")
    block = load_profile("mqm-candidate").melt_pack.mqm_candidate

    def solve() -> tuple[
        np.ndarray, np.ndarray, float, int, float, float, float, str, int
    ]:
        return _solve_species_pair_active(
            x_target,
            nu,
            ln_k,
            formula_units,
            None,
            temperature,
            1.0e-12,
            100,
            mqm_candidate=block,
            parent_names=parent_names,
        )

    with_continuation = solve()
    original_residual = kernel_module._mqm_candidate_residual_jacobian
    continuation_strengths: list[float] = []

    def reject_wu_continuation(*args: Any, **kwargs: Any) -> Any:
        strength = float(
            kwargs.get("mqm_strength", args[7] if len(args) > 7 else 1.0)
        )
        result = original_residual(*args, **kwargs)
        if strength < 1.0:
            continuation_strengths.append(strength)
            return result[0] + 1.0, result[1], result[2], result[3]
        return result

    with monkeypatch.context() as patcher:
        patcher.setattr(
            kernel_module,
            "_mqm_candidate_residual_jacobian",
            reject_wu_continuation,
        )
        direct_only = solve()

    assert continuation_strengths
    assert with_continuation[0] == pytest.approx(direct_only[0], abs=1.0e-10)
    assert with_continuation[1] == pytest.approx(direct_only[1], abs=1.0e-10)
    assert with_continuation[2] == pytest.approx(direct_only[2], abs=1.0e-12)


def test_continuation_retry_exhaustion_is_typed_and_counted(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    x_target = np.asarray((0.4, 0.6))
    nu = np.asarray(((1.0,), (1.0,)))
    ln_k = np.asarray((1.0,))
    formula_units = np.asarray((2.0,))
    block = load_profile("mqm-candidate").melt_pack.mqm_candidate
    solver_nfev: list[int] = []

    def fail_ideal_seed(*args: Any, **kwargs: Any) -> Any:
        raise ImccNonconvergenceError("forced ideal seed miss", {})

    def stall_solver(
        fun: Any, start: np.ndarray, **kwargs: Any
    ) -> Any:
        solver_nfev.append(2)
        return SimpleNamespace(x=np.asarray(start) + 0.1, nfev=2)

    original_residual = kernel_module._mqm_candidate_residual_jacobian

    def reject_wu_continuation(*args: Any, **kwargs: Any) -> Any:
        strength = float(
            kwargs.get("mqm_strength", args[7] if len(args) > 7 else 1.0)
        )
        result = original_residual(*args, **kwargs)
        if strength < 1.0:
            return result[0] + 1.0, result[1], result[2], result[3]
        return result

    monkeypatch.setattr(kernel_module, "_solve_active", fail_ideal_seed)
    monkeypatch.setattr(kernel_module, "least_squares", stall_solver)
    monkeypatch.setattr(
        kernel_module,
        "_mqm_candidate_residual_jacobian",
        reject_wu_continuation,
    )
    with pytest.raises(ImccNonconvergenceError) as caught:
        _solve_species_pair_active(
            x_target,
            nu,
            ln_k,
            formula_units,
            None,
            2500.0,
            1.0e-12,
            1,
            mqm_candidate=block,
            parent_names=("MgO", "SiO2"),
        )

    diagnostics = caught.value.diagnostics
    direct_iterations = sum(
        int(item["iterations"]) for item in diagnostics["starts"]
    )
    assert solver_nfev
    assert diagnostics["continuation_attempts"] > 0
    # The stub solver reports two nfev for each attempted continuation stage.
    assert diagnostics["continuation_iterations"] == (
        2 * diagnostics["continuation_attempts"]
    )
    assert diagnostics["iterations"] == (
        direct_iterations + diagnostics["continuation_iterations"]
    )


def test_low_temperature_near_binary_multicomponent_feed_is_out_of_scope() -> None:
    with pytest.raises(ImccMQMCandidateOutOfScopeError):
        evaluate(
            {
                "MgO": 1.0, "SiO2": 0.95, "CaO": 0.01,
                "Al2O3": 0.01, "FeO": 0.02, "Na2O": 0.01,
            },
            1300.0,
            profile="mqm-candidate",
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )


def test_excess_potentials_are_derivatives_of_one_gibbs_function() -> None:
    temperature = 2069.15
    n_mgo, n_sio2 = 0.73, 0.41
    total = n_mgo + n_sio2
    y = n_sio2 / total
    g_ex, mu_mgo, mu_sio2, _gpp, reported_y = _mqm_free_pool_state(
        n_mgo, n_sio2, temperature
    )
    assert reported_y == y
    assert (1.0 - y) * mu_mgo + y * mu_sio2 == pytest.approx(
        g_ex, abs=1.0e-9
    )

    def extensive_gibbs(mg: float, silica: float) -> float:
        amount = mg + silica
        return amount * _mqm_excess_gibbs_j_mol(
            silica / amount, temperature
        )

    step = 1.0e-4
    fd_mgo = (
        extensive_gibbs(n_mgo + step, n_sio2)
        - extensive_gibbs(n_mgo - step, n_sio2)
    ) / (2.0 * step)
    fd_sio2 = (
        extensive_gibbs(n_mgo, n_sio2 + step)
        - extensive_gibbs(n_mgo, n_sio2 - step)
    ) / (2.0 * step)
    assert mu_mgo == pytest.approx(fd_mgo, abs=0.05)
    assert mu_sio2 == pytest.approx(fd_sio2, abs=0.05)


@pytest.mark.parametrize("x_sio2", (0.30, 0.50, 0.70))
def test_candidate_root_gibbs_matches_the_binary_gibbs_curve(
    x_sio2: float,
) -> None:
    temperature = 1960.0
    species_x = np.asarray((1.0 - x_sio2, x_sio2))
    energy = _mqm_candidate_gibbs_j_mol(
        species_x, np.asarray(()), np.asarray(()), temperature,
        ("MgO", "SiO2"),
    )

    assert energy == pytest.approx(
        _mixing_gibbs_j_mol(x_sio2, temperature), abs=1.0e-8
    )


def test_candidate_root_gibbs_uses_the_feed_formula_unit_basis() -> None:
    temperature = 1800.0
    species_x = np.asarray((0.2, 0.3, 0.5))
    ln_k = np.asarray((0.7,))
    formula_units = np.asarray((3.0,))

    # One 3-oxide complex at x=0.5 makes D=1+(3-1)*0.5=2.
    energy = _mqm_candidate_gibbs_j_mol(
        species_x, ln_k, formula_units, temperature, ("MgO", "SiO2")
    )
    g_excess, *_ = _mqm_free_pool_state(0.2, 0.3, temperature)
    species_gibbs = R_J_MOL_K * temperature * (
        0.2 * math.log(0.2) + 0.3 * math.log(0.3) + 0.5 * math.log(0.5)
        - 0.5 * ln_k[0]
    ) + 0.5 * g_excess

    assert energy == pytest.approx(species_gibbs / 2.0, abs=1.0e-10)


@pytest.mark.parametrize(
    "y_sio2",
    (1.0e-8, 1.0e-7, 1.0e-5, 1.0e-3, 0.999, 1.0 - 1.0e-8),
)
def test_excess_potentials_remain_accurate_at_dilute_edges(y_sio2: float) -> None:
    temperature = 1873.15
    n_mgo, n_sio2 = 1.0 - y_sio2, y_sio2
    _g, mu_mgo, mu_sio2, _gpp, _y = _mqm_free_pool_state(
        n_mgo, n_sio2, temperature
    )
    step = min(n_mgo, n_sio2) * 1.0e-3

    def extensive_gibbs(mg: float, silica: float) -> float:
        amount = mg + silica
        return amount * _mqm_excess_gibbs_j_mol(
            silica / amount, temperature
        )

    def five_point_derivative(index: int) -> float:
        values = []
        for multiplier in (-2, -1, 1, 2):
            amounts = [n_mgo, n_sio2]
            amounts[index] += multiplier * step
            values.append(extensive_gibbs(*amounts))
        return (
            values[0] - 8.0 * values[1] + 8.0 * values[2] - values[3]
        ) / (12.0 * step)

    assert mu_mgo == pytest.approx(five_point_derivative(0), abs=1.0)
    assert mu_sio2 == pytest.approx(five_point_derivative(1), abs=1.0)


@pytest.mark.parametrize(
    "y_sio2",
    (
        1.0e-14, 1.0e-12, 1.0e-11,
        1.0 - 1.0e-11, 1.0 - 1.0e-12, 1.0 - 1.0e-14,
    ),
)
def test_excess_potentials_match_derived_high_precision_edge_series(
    y_sio2: float,
) -> None:
    temperature = 1873.15
    expected_g, _expected_dg, _expected_gpp, expected_mu_mgo, expected_mu_sio2 = (
        _mqm_edge_series_reference(y_sio2, temperature)
    )
    g, mu_mgo, mu_sio2, _gpp, _y = _mqm_free_pool_state(
        1.0 - y_sio2, y_sio2, temperature
    )

    assert g == pytest.approx(expected_g, rel=1.0e-14, abs=1.0e-20)
    assert mu_mgo == pytest.approx(expected_mu_mgo, abs=1.0e-15)
    assert mu_sio2 == pytest.approx(expected_mu_sio2, abs=1.0e-15)


@pytest.mark.parametrize(
    ("temperature", "y_sio2"),
    (
        (1200.0, 1.0e-8), (1200.0, 1.0 - 1.0e-8),
        (1873.15, 1.0e-8), (1873.15, 1.0 - 1.0e-8),
        (3000.0, 1.0e-8), (3000.0, 1.0 - 1.0e-8),
    ),
)
def test_regular_edge_derivative_matches_series_at_switch(
    temperature: float, y_sio2: float
) -> None:
    expected = _mqm_edge_series_reference(y_sio2, temperature)[1]
    actual = _mixing_excess_gibbs_derivative_j_mol(y_sio2, temperature)
    assert actual == pytest.approx(expected, abs=1.0)


def test_excess_potentials_have_finite_limits_when_free_pool_ratio_underflows() -> None:
    temperature = 1873.15
    smallest = math.nextafter(0.0, 1.0)
    dilute_silica = _mqm_free_pool_state(1.0e308, smallest, temperature)
    dilute_magnesia = _mqm_free_pool_state(smallest, 1.0e308, temperature)
    silica_endpoint_derivative = _mixing_excess_gibbs_derivative_j_mol(
        0.0, temperature
    )
    magnesia_endpoint_derivative = _mixing_excess_gibbs_derivative_j_mol(
        1.0, temperature
    )

    assert dilute_silica[4] == 0.0
    assert dilute_silica[0] == 0.0
    assert dilute_silica[1] == 0.0
    assert dilute_silica[2] == silica_endpoint_derivative
    assert dilute_silica[3] == 0.0
    assert all(math.isfinite(value) for value in dilute_silica)

    assert dilute_magnesia[4] == 1.0
    assert dilute_magnesia[0] == 0.0
    assert dilute_magnesia[1] == -magnesia_endpoint_derivative
    assert dilute_magnesia[2] == 0.0
    assert dilute_magnesia[3] == 0.0
    assert all(math.isfinite(value) for value in dilute_magnesia)


def test_mno_multicomponent_feed_is_outside_candidate_scope() -> None:
    profile = load_profile("mqm-candidate")
    assert profile.melt_pack.mqm_candidate is not None
    with pytest.raises(ImccMQMCandidateOutOfScopeError):
        evaluate(
            _MNO_BASALT, 1800.0, profile=profile, basis_type="wt",
            allow_extrapolation=True, allow_out_of_envelope=True,
        )


def test_binary_gap_refusal_and_multicomponent_scope_refusals() -> None:
    with pytest.raises(ImccMQMCandidateNonconvexError):
        evaluate(
            {"MgO": 0.30, "SiO2": 0.70}, 1960.0,
            profile="mqm-candidate", allow_extrapolation=True,
        )

    with pytest.raises(ImccMQMCandidateNonconvexError):
        evaluate(
            {"MgO": 0.30, "SiO2": 0.70, "Na2O": 1.0e-8}, 1960.0,
            profile="mqm-candidate", allow_extrapolation=True,
        )

    for temperature, weight_percent in _MARKOVA_PANEL_VI_WT:
        with pytest.raises(ImccMQMCandidateOutOfScopeError):
            evaluate(
                _mole_fractions_from_wt(weight_percent), temperature,
                profile="mqm-candidate", allow_extrapolation=True,
                allow_out_of_envelope=True,
            )
    with pytest.raises(ImccMQMCandidateOutOfScopeError):
        evaluate(
            _HASHIMOTO_START, 1973.15, profile="mqm-candidate",
            allow_extrapolation=True, allow_out_of_envelope=True,
        )


def test_default_output_is_bitwise_unchanged_by_candidate_evaluation() -> None:
    temperature = 1973.15
    before = evaluate(
        _HASHIMOTO_START, temperature, allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    with pytest.raises(ImccMQMCandidateOutOfScopeError):
        evaluate(
            _HASHIMOTO_START, temperature, profile="mqm-candidate",
            allow_extrapolation=True, allow_out_of_envelope=True,
        )
    after = evaluate(
        _HASHIMOTO_START, temperature, allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

    assert before.parent_activity.tobytes() == after.parent_activity.tobytes()
    assert before.parent_gamma.tobytes() == after.parent_gamma.tobytes()
    assert before.parent_x_star.tobytes() == after.parent_x_star.tobytes()
    assert before.complex_x.tobytes() == after.complex_x.tobytes()
    assert before.species_x.tobytes() == after.species_x.tobytes()
    assert before.D == after.D
    assert before.labels.flags == after.labels.flags


def test_redox_refuses_multicomponent_candidate_and_equilibrate_is_explicit() -> None:
    inventory = {
        "Si": 0.1, "Mg": 1.5, "Fe": 0.15, "O": 1.85,
    }
    default_redox = evaluate_redox(inventory, 3000.0, "closed")
    assert default_redox.parent_activity["MgO"] > 0.0
    with pytest.raises(ImccMQMCandidateOutOfScopeError):
        evaluate_redox(
            inventory, 3000.0, "closed", profile="mqm-candidate"
        )

    equilibrium = equilibrate(
        {"MgO": 0.30, "SiO2": 0.70}, 1800.0,
        pack=load_profile("mqm-candidate").melt_pack,
    )
    assert equilibrium.refusal is not None
    assert equilibrium.refusal.code == "unsupported_nonconvex_model"
    above_consolute = equilibrate(
        {"MgO": 0.30, "SiO2": 0.70}, 2300.0,
        candidates=(), pack=load_profile("mqm-candidate").melt_pack,
    )
    assert above_consolute.refusal is not None
    assert above_consolute.refusal.code == "unsupported_nonconvex_model"

    temperature = 2000.0
    silica_liquid_g = species_thermo(
        "SiO2", "l", temperature, load_gas_datapack()
    ).G_J_mol
    mg_free = equilibrate(
        {"SiO2": 1.0}, temperature,
        candidates=(CrystalCandidate(
            "high-G-silica-control", {"SiO2": 1.0}, silica_liquid_g + 100_000.0,
        ),),
        pack=load_profile("mqm-candidate").melt_pack,
    )
    assert mg_free.refusal is not None
    assert mg_free.refusal.code == "imcc_mqm_candidate_binary_only"

    from openimcc.equilibrium import (
        _EquilibriumModelRefusalError,
        _boundary_context,
    )

    with pytest.raises(_EquilibriumModelRefusalError) as scope_refusal:
        _boundary_context(
            {"SiO2": 1.0}, 2000.0, (),
            load_profile("mqm-candidate").melt_pack,
        )
    assert scope_refusal.value.code == "imcc_mqm_candidate_binary_only"
    with pytest.raises(_EquilibriumModelRefusalError) as refusal:
        _boundary_context(
            {"MgO": 1.0, "SiO2": 1.0}, 2000.0, (),
            load_profile("mqm-candidate").melt_pack,
        )
    assert refusal.value.code == "unsupported_nonconvex_model"


def test_loaded_default_pack_has_no_candidate_block() -> None:
    assert load_datapack().mqm_candidate is None


def test_candidate_pack_and_liquid_standards_builders_are_current() -> None:
    result = subprocess.run(
        [sys.executable, "tools/build_mqm_candidate_pack.py", "--check"],
        cwd=ROOT,
        check=False,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
