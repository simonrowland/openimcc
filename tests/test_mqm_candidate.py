from __future__ import annotations

import math
import json
import re
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest

import openimcc.mqm_mgo_sio2 as mqm_mgo_sio2_module
import openimcc.model as model_module
from openimcc import kernel as kernel_module
from openimcc.bench import (
    _convert_solid_activity_to_liquid,
    composition_wt_pct_for_point,
    load_bench_set,
)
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
from openimcc.gas import evaluate_gas, load_gas_datapack, species_thermo
from openimcc.kernel import (
    _mqm_candidate_excess_hessian,
    _mqm_candidate_gibbs_j_mol,
    _mqm_candidate_pool_tangent_plane_distance,
    _mqm_excess_gibbs_j_mol,
    _mqm_free_pool_state,
    _mqm_multicomponent_pool_core,
    _mqm_multicomponent_pool_state,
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


def _published_binary_pair_excess(
    first: str,
    second: str,
    n_first: float,
    n_second: float,
    temperature: float,
) -> float:
    z = {"CaO": 1.37744375, "MgO": 1.37744375,
         "FeO": 1.37744375, "SiO2": 2.7548875}
    pair_basis = z[first] * n_first + z[second] * n_second
    y_first = z[first] * n_first / pair_basis
    y_second = z[second] * n_second / pair_basis
    pair_fraction = n_first / (n_first + n_second)
    if {first, second} == {"MgO", "SiO2"}:
        y = y_second if second == "SiO2" else y_first
        omega = -86090.0 - 48974.0 * y + 328109.0 * y**7
        eta = -37.656 * y + 125.52 * y**7
    elif {first, second} == {"CaO", "SiO2"}:
        y = y_second if second == "SiO2" else y_first
        omega = -158218.0 - 37932.0 * y - 90148.0 * y**5 + 439893.0 * y**7
        eta = -19.456 + 133.888 * y**7
    elif {first, second} == {"FeO", "SiO2"}:
        y = y_second if second == "SiO2" else y_first
        omega = (
            -17697.0 - 38528.0 * y + 842570.0 * y**5
            - 1549201.0 * y**6 + 962015.0 * y**7
        )
        eta = -16.736 + 62.76 * y**7
    elif {first, second} == {"CaO", "MgO"}:
        y_ca = pair_fraction if first == "CaO" else 1.0 - pair_fraction
        omega, eta = 45329.0 - 30583.0 * y_ca, 0.0
    elif {first, second} == {"CaO", "FeO"}:
        y_fe = pair_fraction if first == "FeO" else 1.0 - pair_fraction
        omega, eta = -82362.0 - 40052.0 * y_fe**7, -20.92
    elif {first, second} == {"FeO", "MgO"}:
        omega, eta = 3347.0, 0.0
    else:
        raise AssertionError((first, second))
    delta = omega - eta * temperature
    target = -delta / (R_J_MOL_K * temperature)
    low, high = 0.0, min(y_first, y_second)
    for _ in range(100):
        q = 0.5 * (low + high)
        if q <= 0.0:
            quotient = -math.inf
        else:
            quotient = (
                2.0 * math.log(q)
                - math.log(y_first - q)
                - math.log(y_second - q)
            )
        if quotient < target:
            low = q
        else:
            high = q
    q = 0.5 * (low + high)
    pairs = (y_first - q, y_second - q, 2.0 * q)
    entropy = math.fsum((
        pairs[0] * math.log(pairs[0] / y_first**2),
        pairs[1] * math.log(pairs[1] / y_second**2),
        pairs[2] * math.log(pairs[2] / (2.0 * y_first * y_second)),
    ))
    return pair_basis / (2.0 * (n_first + n_second)) * (
        R_J_MOL_K * temperature * entropy + q * delta
    )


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
    profile = load_profile("mqm-candidate-v2")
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
            _CAS_ZERO_MG, temperature, profile="mqm-candidate-v2",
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
    # historical Mg-free control is outside the candidate parent set.
    composition = {"Na2O": 0.291, "SiO2": 0.709}
    evaluate(composition, 1673.0, allow_extrapolation=True)
    with pytest.raises(ImccMQMCandidateOutOfScopeError) as refusal:
        evaluate(
            composition, 1673.0, profile="mqm-candidate-v2",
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
            profile="mqm-candidate-v2",
            allow_extrapolation=True,
            max_iter=1,
        )
    assert refusal.value.code == "imcc_mqm_candidate_binary_only"


def test_gas_composition_path_enforces_mqm_candidate_scope() -> None:
    with pytest.raises(ImccMQMCandidateOutOfScopeError) as refusal:
        evaluate_gas(
            {},
            1873.15,
            1.0e-8,
            gas_species=("O2",),
            composition_wt_pct={"SiO2": 85.0, "Al2O3": 15.0},
            profile="mqm-candidate-v2",
        )
    assert refusal.value.code == "imcc_mqm_candidate_binary_only"


@pytest.mark.parametrize(
    ("first", "second"),
    (
        ("MgO", "SiO2"),
        ("CaO", "SiO2"),
        ("FeO", "SiO2"),
        ("CaO", "MgO"),
        ("CaO", "FeO"),
        ("FeO", "MgO"),
    ),
)
def test_multicomponent_candidate_reduces_to_each_published_binary(
    first: str, second: str,
) -> None:
    block = load_profile("mqm-candidate-v2").melt_pack.mqm_candidate
    assert block is not None and block.pair_parameters
    amounts = {first: 0.37, second: 0.63}
    pool = np.asarray([amounts.get(name, 0.0) for name in block.free_pool])
    temperature = 1900.0
    g_excess, _mu, equivalent, pairs, _enthalpy = (
        _mqm_multicomponent_pool_core(pool, temperature, block)
    )

    expected = _published_binary_pair_excess(
        first, second, amounts[first], amounts[second], temperature
    )
    assert g_excess == pytest.approx(expected, abs=1.0e-7)
    assert float(np.sum(np.triu(pairs))) == pytest.approx(1.0, abs=1.0e-13)
    for name in (first, second):
        index = block.free_pool.index(name)
        paired_ends = pairs[index, index] + 0.5 * (
            float(np.sum(pairs[index, :])) - pairs[index, index]
        )
        assert paired_ends == pytest.approx(equivalent[index], abs=1.0e-13)


def test_mqm_v2_keeps_the_existing_mgsi_coefficient_bytes() -> None:
    pack_dir = ROOT / "src/openimcc/data/packs"
    v1 = json.loads(
        (pack_dir / "imcc-sf04-d066-mqm-candidate-v1.json").read_text(
            encoding="utf-8"
        )
    )["mqm_candidate"]
    v2 = json.loads(
        (pack_dir / "imcc-sf04-d066-mqm-candidate-v2.json").read_text(
            encoding="utf-8"
        )
    )["mqm_candidate"]
    for key in ("omega_J_mol", "eta_J_mol_K"):
        v1_bytes = json.dumps(
            v1[key], ensure_ascii=False, separators=(",", ":")
        ).encode("utf-8")
        v2_bytes = json.dumps(
            v2[key], ensure_ascii=False, separators=(",", ":")
        ).encode("utf-8")
        assert v2_bytes == v1_bytes


def test_multicomponent_candidate_is_continuous_at_the_mgsi_binary_edge() -> None:
    block = load_profile("mqm-candidate-v2").melt_pack.mqm_candidate
    assert block is not None and block.pair_parameters
    temperature = 2000.0
    binary = np.asarray((0.0, 0.60, 0.0, 0.40))
    ternary = np.asarray((1.0e-9, 0.60, 0.0, 0.40))
    g_binary, *_ = _mqm_multicomponent_pool_core(binary, temperature, block)
    g_ternary, *_ = _mqm_multicomponent_pool_core(ternary, temperature, block)

    assert g_ternary == pytest.approx(g_binary, abs=0.1)


def _assert_pool_chemical_potentials_match_finite_difference(
    pool: np.ndarray, temperature: float, block: Any
) -> None:
    total = float(np.sum(pool))
    g, mu, *_ = _mqm_multicomponent_pool_core(pool, temperature, block)
    base_extensive = total * g
    step = total * 1.0e-5
    for index, name in enumerate(block.free_pool):
        perturbed = pool.copy()
        perturbed[index] += step
        g_plus, *_ = _mqm_multicomponent_pool_core(
            perturbed, temperature, block
        )
        plus_extensive = (total + step) * g_plus
        if pool[index] > step:
            perturbed[index] -= 2.0 * step
            g_minus, *_ = _mqm_multicomponent_pool_core(
                perturbed, temperature, block
            )
            minus_extensive = (total - step) * g_minus
            finite_difference = (
                plus_extensive - minus_extensive
            ) / (2.0 * step)
        else:
            finite_difference = (plus_extensive - base_extensive) / step
        relative_error = abs(float(mu[index]) - finite_difference) / max(
            abs(finite_difference), 1.0
        )
        assert relative_error < 1.0e-3, (
            name, float(mu[index]), finite_difference, relative_error
        )


@pytest.mark.parametrize(
    ("pair", "first_fraction"),
    tuple(
        (pair, first_fraction)
        for pair in (
            ("MgO", "SiO2"),
            ("CaO", "SiO2"),
            ("FeO", "SiO2"),
            ("CaO", "MgO"),
            ("CaO", "FeO"),
            ("FeO", "MgO"),
        )
        for first_fraction in (0.2, 0.5, 0.8)
    ),
)
def test_multicomponent_pool_binary_potentials_match_finite_difference(
    pair: tuple[str, str], first_fraction: float
) -> None:
    block = load_profile("mqm-candidate-v2").melt_pack.mqm_candidate
    assert block is not None and block.pair_parameters
    amounts = {pair[0]: first_fraction, pair[1]: 1.0 - first_fraction}
    pool = np.asarray(
        [amounts.get(name, 0.0) for name in block.free_pool], dtype=float
    )
    _assert_pool_chemical_potentials_match_finite_difference(
        pool, 1873.15, block
    )


@pytest.mark.parametrize(
    "amounts",
    (
        {"CaO": 0.20, "MgO": 0.30, "SiO2": 0.50},
        {"CaO": 0.40, "MgO": 0.40, "SiO2": 0.20},
        {"CaO": 0.25, "MgO": 0.50, "SiO2": 0.25},
        {"CaO": 0.25, "MgO": 0.25, "FeO": 0.25, "SiO2": 0.25},
        {"CaO": 0.10, "MgO": 0.30, "FeO": 0.25, "SiO2": 0.35},
        {"CaO": 0.40, "MgO": 0.20, "FeO": 0.10, "SiO2": 0.30},
    ),
)
def test_multicomponent_pool_interior_potentials_match_finite_difference(
    amounts: dict[str, float],
) -> None:
    block = load_profile("mqm-candidate-v2").melt_pack.mqm_candidate
    assert block is not None and block.pair_parameters
    pool = np.asarray(
        [amounts.get(name, 0.0) for name in block.free_pool], dtype=float
    )
    _assert_pool_chemical_potentials_match_finite_difference(
        pool, 1873.15, block
    )


def test_multicomponent_pool_potentials_and_tangent_plane_are_consistent() -> None:
    block = load_profile("mqm-candidate-v2").melt_pack.mqm_candidate
    assert block is not None and block.pair_parameters
    temperature = 2200.0
    pool = np.asarray((0.21, 0.33, 0.16, 0.30))
    g, mu, hessian, _equivalent, _enthalpy = (
        _mqm_multicomponent_pool_state(pool, temperature, block)
    )
    assert float(np.dot(pool / np.sum(pool), mu)) == pytest.approx(
        g, abs=1.0e-8
    )
    assert np.all(np.isfinite(hessian))
    tangent_plane = _mqm_candidate_pool_tangent_plane_distance(
        pool, temperature, block
    )
    assert math.isfinite(tangent_plane)
    assert tangent_plane <= 1.0e-5


def test_multicomponent_trace_pool_hessian_ignores_absent_insertion_potential() -> None:
    block = load_profile("mqm-candidate-v2").melt_pack.mqm_candidate
    assert block is not None and block.pair_parameters
    pool = np.asarray((0.0, 0.40, 1.0e-12, 0.60))
    _g, mu, hessian, _equivalent, _enthalpy = (
        _mqm_multicomponent_pool_state(pool, 1873.15, block)
    )

    cao_index = block.free_pool.index("CaO")
    feo_index = block.free_pool.index("FeO")
    assert mu[cao_index] != 0.0
    assert hessian[cao_index, feo_index] == pytest.approx(0.0, abs=1.0e-8)
    assert hessian[feo_index, cao_index] == pytest.approx(0.0, abs=1.0e-8)


@pytest.mark.parametrize(
    "composition",
    (
        {"CaO": 1.0, "MgO": 1.0, "SiO2": 2.0},
        {"CaO": 1.0, "MgO": 1.0, "SiO2": 1.0},
    ),
)
def test_mqm_candidate_accepts_stable_cao_mgo_sio2_liquids(
    composition: dict[str, float],
) -> None:
    result = evaluate(
        composition,
        1873.15,
        profile="mqm-candidate-v2",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    assert np.all(np.isfinite(result.parent_activity))


@pytest.mark.parametrize("x_sio2", (0.10, 0.30, 0.50))
def test_mqm_v2_pure_mgo_sio2_outputs_match_v1_byte_for_byte(
    x_sio2: float,
) -> None:
    v1 = load_datapack(
        ROOT / "src/openimcc/data/packs/imcc-sf04-d066-mqm-candidate-v1.json"
    )
    v2 = load_profile("mqm-candidate-v2").melt_pack
    v1_block = v1.mqm_candidate
    v2_block = v2.mqm_candidate
    assert v1_block is not None and v2_block is not None
    composition = {"MgO": 1.0 - x_sio2, "SiO2": x_sio2}
    v1_pool = np.asarray(
        [composition.get(name, 0.0) for name in v1_block.free_pool], dtype=float
    )
    v2_pool = np.asarray(
        [composition.get(name, 0.0) for name in v2_block.free_pool], dtype=float
    )
    v1_state = _mqm_multicomponent_pool_state(v1_pool, 1873.15, v1_block)
    v2_state = _mqm_multicomponent_pool_state(v2_pool, 1873.15, v2_block)
    assert v2_state[0].hex() == v1_state[0].hex()
    assert v2_state[4].hex() == v1_state[4].hex()
    for oxide in ("MgO", "SiO2"):
        v1_index = v1_block.free_pool.index(oxide)
        v2_index = v2_block.free_pool.index(oxide)
        assert v2_state[1][v2_index].hex() == v1_state[1][v1_index].hex()
        assert v2_state[3][v2_index].hex() == v1_state[3][v1_index].hex()
        for other in ("MgO", "SiO2"):
            v1_other = v1_block.free_pool.index(other)
            v2_other = v2_block.free_pool.index(other)
            assert v2_state[2][v2_index, v2_other].hex() == (
                v1_state[2][v1_index, v1_other].hex()
            )

    v1_result = evaluate(
        composition, 1873.15, pack=v1, allow_extrapolation=True
    )
    v2_result = evaluate(
        composition, 1873.15, pack=v2, allow_extrapolation=True
    )
    for oxide in ("MgO", "SiO2"):
        assert v2_result.activity(oxide).hex() == v1_result.activity(oxide).hex()


def test_effectively_within_candidate_pool_scope_accepts_cas_mg_fe_si() -> None:
    from openimcc.model import _effectively_within_parent_set_moles

    names = ("SiO2", "MgO", "FeO", "CaO", "Al2O3", "Na2O")
    amounts = np.asarray((0.40, 0.25, 0.15, 0.19, 0.005, 0.005))
    assert _effectively_within_parent_set_moles(
        names, amounts, ("CaO", "MgO", "FeO", "SiO2")
    )
    amounts[-1] = 0.0101
    assert not _effectively_within_parent_set_moles(
        names, amounts, ("CaO", "MgO", "FeO", "SiO2")
    )


def test_ca_sio2_candidate_activities_compare_with_exposed_kume_2000_table_1() -> None:
    fixture = load_bench_set(ROOT / "benchmarks/sets/basalt-bench-set-v1.yaml")
    compositions = fixture["compositions"]
    points = [
        point for point in fixture["points"]
        if point["population"] == "kume2000_slag_si_alloy"
        and point.get("provenance", {}).get("table") == "Table 1"
        and set(compositions[point["composition_id"]]["published_mole_fraction"])
        == {"CaO", "SiO2"}
    ]
    predictions: dict[tuple[str, float], Any] = {}
    residuals = []
    for point in points:
        composition_id = str(point["composition_id"])
        temperature = float(point["temperature_K"])
        cache_key = (composition_id, temperature)
        if cache_key not in predictions:
            predictions[cache_key] = evaluate(
                composition_wt_pct_for_point(point, compositions),
                temperature,
                profile="mqm-candidate-v2",
                basis_type="wt",
                allow_extrapolation=True,
                allow_out_of_envelope=True,
            )
        predicted = predictions[cache_key].activity(str(point["parent_oxide"]))
        measured_liquid = _convert_solid_activity_to_liquid(
            float(point["measured"]), str(point["parent_oxide"]), temperature
        )
        residuals.append(math.log10(predicted / measured_liquid))

    residuals_array = np.asarray(residuals, dtype=float)
    assert len(points) == 24
    assert len(predictions) == 12
    assert np.all(np.isfinite(residuals_array))
    assert float(np.median(np.abs(residuals_array))) == pytest.approx(
        0.191289476214, abs=1.0e-11
    )
    assert float(np.median(residuals_array)) == pytest.approx(
        0.191289476214, abs=1.0e-11
    )


def test_composition_envelope_refusal_precedes_mqm_scope_refusal() -> None:
    composition = {"MgO": 20.0, "SiO2": 20.0, "Na2O": 60.0}
    with pytest.raises(ImccCompositionOutsideValidatedEnvelopeError):
        evaluate(
            composition, 1873.0, profile="mqm-candidate-v2",
            allow_out_of_envelope=False,
        )

    with pytest.raises(ImccMQMCandidateOutOfScopeError) as refusal:
        evaluate(
            composition, 1873.0, profile="mqm-candidate-v2",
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
    block = load_profile("mqm-candidate-v2").melt_pack.mqm_candidate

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
    block = load_profile("mqm-candidate-v2").melt_pack.mqm_candidate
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
        _candidate: Any = None,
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
    block = load_profile("mqm-candidate-v2").melt_pack.mqm_candidate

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
    block = load_profile("mqm-candidate-v2").melt_pack.mqm_candidate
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
                "Al2O3": 0.03, "FeO": 0.02, "Na2O": 0.01,
            },
            1300.0,
            profile="mqm-candidate-v2",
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
    profile = load_profile("mqm-candidate-v2")
    assert profile.melt_pack.mqm_candidate is not None
    with pytest.raises(ImccMQMCandidateOutOfScopeError):
        evaluate(
            _MNO_BASALT, 1800.0, profile=profile, basis_type="wt",
            allow_extrapolation=True, allow_out_of_envelope=True,
        )


def test_binary_gap_refusal_and_multicomponent_scope_refusals() -> None:
    with pytest.raises(ImccMQMCandidateNonconvexError) as binary_refusal:
        evaluate(
            {"MgO": 0.30, "SiO2": 0.70}, 1960.0,
            profile="mqm-candidate-v2", allow_extrapolation=True,
        )
    assert "y_Si=0.7" in str(binary_refusal.value)
    assert "J/mol" not in str(binary_refusal.value)

    with pytest.raises(ImccMQMCandidateNonconvexError):
        evaluate(
            {"MgO": 0.30, "SiO2": 0.70, "Na2O": 1.0e-8}, 1960.0,
            profile="mqm-candidate-v2", allow_extrapolation=True,
        )

    for temperature, weight_percent in _MARKOVA_PANEL_VI_WT:
        with pytest.raises(ImccMQMCandidateOutOfScopeError):
            evaluate(
                _mole_fractions_from_wt(weight_percent), temperature,
                profile="mqm-candidate-v2", allow_extrapolation=True,
                allow_out_of_envelope=True,
            )
    with pytest.raises(ImccMQMCandidateOutOfScopeError):
        evaluate(
            _HASHIMOTO_START, 1973.15, profile="mqm-candidate-v2",
            allow_extrapolation=True, allow_out_of_envelope=True,
        )


@pytest.mark.parametrize(
    ("temperature", "composition"),
    (
        (
            1726.15,
            {"CaO": 0.297431, "MgO": 0.135613, "SiO2": 0.563640,
             "Al2O3": 0.003316},
        ),
        (
            1722.15,
            {"CaO": 0.207519, "MgO": 0.265902, "SiO2": 0.523394,
             "Al2O3": 0.003185},
        ),
    ),
)
def test_full_liquid_confirmation_accepts_pool_only_false_refusals(
    temperature: float,
    composition: dict[str, float],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    pool_distances: list[float] = []
    full_liquid_distances: list[float] = []
    original_pool_minimum = (
        kernel_module._mqm_candidate_pool_tangent_plane_minimum
    )
    original_full_liquid = (
        kernel_module._mqm_candidate_full_liquid_tangent_plane_distance
    )

    def observe_pool_minimum(*args: Any, **kwargs: Any) -> Any:
        result = original_pool_minimum(*args, **kwargs)
        pool_distances.append(float(result[0]))
        return result

    def observe_full_liquid(*args: Any, **kwargs: Any) -> float:
        result = original_full_liquid(*args, **kwargs)
        full_liquid_distances.append(float(result))
        return result

    monkeypatch.setattr(
        kernel_module,
        "_mqm_candidate_pool_tangent_plane_minimum",
        observe_pool_minimum,
    )
    monkeypatch.setattr(
        kernel_module,
        "_mqm_candidate_full_liquid_tangent_plane_distance",
        observe_full_liquid,
    )
    result = evaluate(
        composition,
        temperature,
        profile="mqm-candidate-v2",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

    assert np.all(np.isfinite(result.parent_activity))
    tolerance = max(1.0e-6, 1.0e-8 * R_J_MOL_K * temperature)
    assert pool_distances
    assert min(pool_distances) < -tolerance
    assert len(full_liquid_distances) == 1
    assert full_liquid_distances[0] >= -tolerance


@pytest.mark.parametrize(
    ("temperature", "composition"),
    (
        (
            1722.15,
            {"CaO": 0.137340, "MgO": 0.274521, "SiO2": 0.584947,
             "Al2O3": 0.003192},
        ),
        (
            1771.15,
            {"CaO": 0.048864, "MgO": 0.371310, "SiO2": 0.576209,
             "Al2O3": 0.003618},
        ),
    ),
)
def test_full_liquid_confirmation_preserves_negative_tpd_refusals(
    temperature: float,
    composition: dict[str, float],
) -> None:
    with pytest.raises(ImccMQMCandidateNonconvexError) as refusal:
        evaluate(
            composition,
            temperature,
            profile="mqm-candidate-v2",
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )

    match = re.search(
        r"pool TPD=([+-]?[\d.eE+-]+) J/mol oxide, "
        r"full-liquid TPD=([+-]?[\d.eE+-]+) J/mol oxide, "
        r"tolerance=([+-]?[\d.eE+-]+) J/mol oxide",
        str(refusal.value),
    )
    assert match is not None
    assert refusal.value.code == "imcc_mqm_candidate_nonconvex"
    pool_tpd, full_tpd, tolerance = (float(value) for value in match.groups())
    assert pool_tpd < -tolerance
    assert full_tpd < -tolerance


def test_failed_full_liquid_witness_solve_keeps_pool_refusal(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    composition = {
        "CaO": 0.137340,
        "MgO": 0.274521,
        "SiO2": 0.584947,
        "Al2O3": 0.003192,
    }
    original_full_liquid = (
        kernel_module._mqm_candidate_full_liquid_tangent_plane_distance
    )
    failed_solves: list[bool] = []

    def fail_inner_solve(*_args: Any, **_kwargs: Any) -> Any:
        failed_solves.append(True)
        raise ValueError("forced witness equilibrium failure")

    def fail_witness_confirmation(*args: Any, **kwargs: Any) -> float:
        with monkeypatch.context() as patcher:
            patcher.setattr(kernel_module, "least_squares", fail_inner_solve)
            return original_full_liquid(*args, **kwargs)

    monkeypatch.setattr(
        kernel_module,
        "_mqm_candidate_full_liquid_tangent_plane_distance",
        fail_witness_confirmation,
    )
    with pytest.raises(ImccMQMCandidateNonconvexError) as refusal:
        evaluate(
            composition,
            1722.15,
            profile="mqm-candidate-v2",
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )

    assert refusal.value.code == "imcc_mqm_candidate_nonconvex"
    assert failed_solves
    assert "full-liquid TPD=unavailable" in str(refusal.value)
    assert "confirmation could not be evaluated; pool result stands" in str(
        refusal.value
    )


def test_pool_gate_judges_lowest_gibbs_stable_root(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    parent_names = ("CaO", "MgO", "SiO2")
    x_target = np.asarray((0.25, 0.30, 0.45))
    nu = np.empty((3, 0))
    ln_k = np.empty(0)
    formula_units = np.empty(0)
    temperature = 1722.15
    block = load_profile("mqm-candidate-v2").melt_pack.mqm_candidate
    assert block is not None
    lower_g_z = np.log(np.asarray((0.20, 0.30, 0.50)))
    higher_g_z = np.log(np.asarray((0.50, 0.30, 0.20)))
    lower_g_witness = {"CaO": 0.15, "MgO": 0.25, "SiO2": 0.60}
    higher_g_witness = {"CaO": 0.65, "MgO": 0.20, "SiO2": 0.15}
    full_liquid_calls: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []

    def residual_jacobian(
        z: np.ndarray,
        _target: np.ndarray,
        _nu: np.ndarray,
        _ln_k: np.ndarray,
        _formula_units: np.ndarray,
        _temperature: float,
        _parents: tuple[str, ...],
        _strength: float = 1.0,
        _candidate: Any = None,
    ) -> tuple[np.ndarray, np.ndarray, float, np.ndarray]:
        species_x = np.exp(z)
        return (
            np.zeros_like(z),
            species_x,
            1.0,
            np.zeros((z.size, z.size)),
        )

    solve_count = 0

    def roots_from_starts(
        _fun: Any,
        _start: np.ndarray,
        **_kwargs: Any,
    ) -> Any:
        nonlocal solve_count
        result = (higher_g_z, lower_g_z)[solve_count % 2]
        solve_count += 1
        return SimpleNamespace(x=result.copy(), nfev=1, success=True)

    def pool_minimum(
        pool_moles: np.ndarray,
        _temperature: float,
        candidate_block: Any,
    ) -> tuple[float, np.ndarray]:
        ca_index = candidate_block.free_pool.index("CaO")
        composition = (
            lower_g_witness
            if float(pool_moles[ca_index]) < 0.35
            else higher_g_witness
        )
        witness = np.zeros(len(candidate_block.free_pool))
        for index, oxide in enumerate(candidate_block.free_pool):
            witness[index] = composition.get(oxide, 0.0)
        return -100.0, witness

    def full_liquid_tpd(
        reference_z: np.ndarray,
        parent_composition: np.ndarray,
        pool_witness: np.ndarray,
        *_args: Any,
        **_kwargs: Any,
    ) -> float:
        full_liquid_calls.append((
            np.asarray(reference_z).copy(),
            np.asarray(parent_composition).copy(),
            np.asarray(pool_witness).copy(),
        ))
        return -200.0

    def gibbs_energy(
        species_x: np.ndarray,
        *_args: Any,
        **_kwargs: Any,
    ) -> float:
        return -1.0 if species_x[0] < 0.35 else 1.0

    monkeypatch.setattr(
        kernel_module, "_mqm_candidate_residual_jacobian", residual_jacobian
    )
    monkeypatch.setattr(kernel_module, "least_squares", roots_from_starts)
    monkeypatch.setattr(
        kernel_module, "_mqm_candidate_pool_tangent_plane_minimum", pool_minimum
    )
    monkeypatch.setattr(
        kernel_module,
        "_mqm_candidate_full_liquid_tangent_plane_distance",
        full_liquid_tpd,
    )
    monkeypatch.setattr(kernel_module, "_mqm_candidate_gibbs_j_mol", gibbs_energy)

    with pytest.raises(ImccMQMCandidateNonconvexError) as refusal:
        _solve_species_pair_active(
            x_target,
            nu,
            ln_k,
            formula_units,
            None,
            temperature,
            1.0e-12,
            10,
            mqm_candidate=block,
            parent_names=parent_names,
        )

    assert refusal.value.code == "imcc_mqm_candidate_nonconvex"
    assert len(full_liquid_calls) == 1
    reference_z, parent_composition, mapped_witness = full_liquid_calls[0]
    assert np.exp(reference_z) == pytest.approx(np.exp(lower_g_z))
    assert parent_composition == pytest.approx(x_target)
    assert mapped_witness == pytest.approx(
        np.asarray([lower_g_witness.get(oxide, 0.0) for oxide in parent_names])
    )


def test_intermediate_silica_nonconvex_diagnostic_is_not_reported_for_feed(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    composition = {
        "CaO": 0.297431,
        "MgO": 0.135613,
        "SiO2": 0.563640,
        "Al2O3": 0.003316,
    }
    attempted_feeds: list[np.ndarray] = []
    full_liquid_checks: list[bool] = []

    def staged_solver(parent_moles: np.ndarray, *_args: Any, **_kwargs: Any) -> Any:
        attempted_feeds.append(np.asarray(parent_moles, dtype=float).copy())
        full_liquid_checks.append(
            bool(_kwargs.get("confirm_full_liquid_tpd", True))
        )
        if len(attempted_feeds) == 1:
            raise ImccNonconvergenceError("requested-feed solve miss", {})
        if len(attempted_feeds) < 7:
            raise ImccMQMCandidateNonconvexError(
                "intermediate silica-stage diagnostic"
            )
        raise ImccMQMCandidateNonconvexError("exact-feed diagnostic")

    monkeypatch.setattr(
        model_module, "_solve_imcc_sf04_with_seed", staged_solver
    )
    with pytest.raises(ImccMQMCandidateNonconvexError) as refusal:
        evaluate(
            composition,
            1726.15,
            profile="mqm-candidate-v2",
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )

    assert len(attempted_feeds) == 7
    assert attempted_feeds[-1] == pytest.approx(attempted_feeds[0], rel=1e-6, abs=0)
    assert full_liquid_checks == [True, False, False, False, False, False, True]
    assert str(refusal.value) == "exact-feed diagnostic"


@pytest.mark.parametrize(
    "composition",
    (
        {"FeO": 0.40, "SiO2": 0.60},
        {"CaO": 0.30, "SiO2": 0.70},
        {"CaO": 0.20, "SiO2": 0.80},
    ),
)
def test_mqm_candidate_refuses_nonconvex_silicate_binaries_without_mgo(
    composition: dict[str, float],
) -> None:
    with pytest.raises(ImccMQMCandidateNonconvexError) as refusal:
        evaluate(
            composition,
            1873.15,
            profile="mqm-candidate-v2",
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
    message = str(refusal.value)
    assert "negative tangent-plane distance" in message
    assert "J/mol oxide" in message


def test_mqm_candidate_fringe_aluminate_mass_action_uses_corrected_activities() -> None:
    temperature = 1873.15
    result = evaluate(
        {"CaO": 0.50, "SiO2": 0.495, "Al2O3": 0.005},
        temperature,
        profile="mqm-candidate-v2",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    pack = load_profile("mqm-candidate-v2").melt_pack.kernel_datapack
    reaction_index = pack.reactions.index("Ca2Al2SiO7")
    stoichiometry = pack.nu[:, reaction_index]
    log_k = math.log(10.0) * (
        float(pack.A[reaction_index])
        + float(pack.B[reaction_index]) / temperature
    )
    log_activity_product = math.fsum(
        float(coefficient) * math.log(result.activity(parent))
        for parent, coefficient in zip(
            pack.parent_oxides, stoichiometry, strict=True
        )
        if coefficient > 0.0
    )
    assert result.complex_x[reaction_index] > 0.0
    assert math.log(float(result.complex_x[reaction_index])) == pytest.approx(
        log_k + log_activity_product,
        abs=1.0e-8,
    )


def test_default_output_is_bitwise_unchanged_by_candidate_evaluation() -> None:
    temperature = 1973.15
    before = evaluate(
        _HASHIMOTO_START, temperature, allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    with pytest.raises(ImccMQMCandidateOutOfScopeError):
        evaluate(
            _HASHIMOTO_START, temperature, profile="mqm-candidate-v2",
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


def test_redox_refuses_out_of_scope_candidate_and_equilibrate_is_explicit() -> None:
    inventory = {
        "Si": 0.1, "Mg": 1.5, "Fe": 0.15, "Al": 0.1, "O": 1.925,
    }
    default_redox = evaluate_redox(inventory, 3000.0, "closed")
    assert default_redox.parent_activity["MgO"] > 0.0
    with pytest.raises(ImccMQMCandidateOutOfScopeError):
        evaluate_redox(
            inventory, 3000.0, "closed", profile="mqm-candidate-v2"
        )
    in_scope_inventory = {
        "Si": 0.1, "Mg": 1.5, "Fe": 0.15, "Ca": 0.1, "O": 1.95,
    }
    candidate_redox = evaluate_redox(
        in_scope_inventory, 3000.0, "closed", profile="mqm-candidate-v2"
    )
    assert candidate_redox.parent_activity["CaO"] > 0.0

    equilibrium = equilibrate(
        {"MgO": 0.30, "SiO2": 0.70}, 1800.0,
        pack=load_profile("mqm-candidate-v2").melt_pack,
    )
    assert equilibrium.refusal is not None
    assert equilibrium.refusal.code == "unsupported_nonconvex_model"
    above_consolute = equilibrate(
        {"MgO": 0.30, "SiO2": 0.70}, 2300.0,
        candidates=(), pack=load_profile("mqm-candidate-v2").melt_pack,
    )
    assert above_consolute.refusal is not None
    assert above_consolute.refusal.code == "unsupported_nonconvex_model"

    temperature = 2000.0
    silica_liquid_g = species_thermo(
        "SiO2", "l", temperature, load_gas_datapack()
    ).G_J_mol
    mg_free = equilibrate(
        {"SiO2": 0.9, "Al2O3": 0.1}, temperature,
        candidates=(CrystalCandidate(
            "high-G-silica-control", {"SiO2": 1.0}, silica_liquid_g + 100_000.0,
        ),),
        pack=load_profile("mqm-candidate-v2").melt_pack,
    )
    assert mg_free.refusal is not None
    assert mg_free.refusal.code == "imcc_mqm_candidate_binary_only"

    from openimcc.equilibrium import (
        _EquilibriumModelRefusalError,
        _boundary_context,
    )

    with pytest.raises(_EquilibriumModelRefusalError) as scope_refusal:
        _boundary_context(
            {"SiO2": 0.9, "Al2O3": 0.1}, 2000.0, (),
            load_profile("mqm-candidate-v2").melt_pack,
        )
    assert scope_refusal.value.code == "imcc_mqm_candidate_binary_only"
    with pytest.raises(_EquilibriumModelRefusalError) as refusal:
        _boundary_context(
            {"MgO": 1.0, "SiO2": 1.0}, 2000.0, (),
            load_profile("mqm-candidate-v2").melt_pack,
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
    result_v2 = subprocess.run(
        [sys.executable, "tools/build_mqm_candidate_pack_v2.py", "--check"],
        cwd=ROOT,
        check=False,
        capture_output=True,
        text=True,
    )
    assert result_v2.returncode == 0, result_v2.stdout + result_v2.stderr
