from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

import openimcc.redox as redox_module
from openimcc import (
    ImccMQMCandidateNonconvexError,
    ImccMQMCandidateOutOfScopeError,
    evaluate,
    evaluate_redox,
    load_profile,
)
from openimcc._constants import R_J_MOL_K
from openimcc.gas import evaluate_gas
from openimcc.kernel import (
    _mqm_candidate_component_basis_correction,
    _mqm_candidate_parent_activity_factors,
    _mqm_candidate_pool_moles_from_parents,
    _mqm_multicomponent_pool_core,
    _mqm_multicomponent_pool_state,
)
from openimcc.model import _mqm_candidate_in_scope


ROOT = Path(__file__).resolve().parents[1]
_NEW_BINARY_PAIRS = (
    ("NaO0.5", "SiO2"),
    ("KO0.5", "SiO2"),
    ("NaO0.5", "AlO1.5"),
    ("KO0.5", "AlO1.5"),
)
_IDEAL_BINARY_PAIRS = (
    ("NaO0.5", "CaO"),
    ("NaO0.5", "MgO"),
    ("NaO0.5", "FeO"),
    ("KO0.5", "CaO"),
    ("KO0.5", "MgO"),
    ("KO0.5", "FeO"),
    ("NaO0.5", "KO0.5"),
)

_W93_TABLE_I_ROWS = {
    # A=H(298.15 K), B=S(298.15 K), and Cp coefficients in J units;
    # Wu, Eriksson & Pelton (1993), Table I, printed p. 2061.
    # The eutectic helper evaluates only rows valid at its calculated T;
    # adjacent phase/temperature segments are retained here for transcription.
    "Na2O(l)": (
        -356602.7, 120.32047,
        (66.21600, 43.86510, -8.13370, 0.0, 0.0, -14.087500, 0.0),
    ),
    "Na2O(l) [above 1405 K]": (
        -372790.9, 91.72250, (104.60000, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
    ),
    "K2O(l)": (-349861.3, 100.09409, (107.00000, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)),
    "K2O(l) [298-1013 K]": (
        -334298.0, 128.85694,
        (75.94700, 17.14600, -5.916400, 0.0, 0.0, 0.0, 0.0),
    ),
    "SiO2(l)": (
        -896795.9, 50.82911,
        (83.51360, 0.0, -24.55360, -374.6930, 2.800722, 0.0, 0.0),
    ),
    "SiO2(l) [above 1996 K]": (
        -926635.5, 9.91714, (85.77200, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
    ),
    "Na2SiO3(s)": (
        -1558601.2, 113.84660,
        (234.77000, 0.0, 0.0, -2218.9000, 1.353000, 0.0, 0.0),
    ),
    "Na2Si2O5(gamma)": (-2521629.8, 63.84223, (292.88000, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)),
    "Na2Si2O5(alpha) [298-951 K]": (
        -2470340.1, 164.05467,
        (250.69000, 0.0, -156.51000, 0.0, 22.17000, 0.0, 0.0),
    ),
    "Na2Si2O5(beta) [951-980 K]": (
        -2522257.4, 63.20183, (292.88000, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
    ),
    "K2SiO3(s)": (
        -1560362.4, 146.14712,
        (225.99000, 0.0, 0.0, -1986.6000, 1.489600, 0.0, 0.0),
    ),
    "K2Si2O5(gamma)": (
        -2518864.8, 186.99840,
        (240.72000, 0.0, -147.93400, 0.0, 22.892100, 0.0, 0.0),
    ),
    "K2Si2O5(alpha) [298-510 K]": (
        -2522541.8, 182.00400,
        (240.72000, 0.0, -147.93400, 0.0, 22.892100, 0.0, 0.0),
    ),
    "K2Si2O5(beta) [510-867 K]": (
        -2521608.8, 183.83340,
        (240.72000, 0.0, -147.93400, 0.0, 22.892100, 0.0, 0.0),
    ),
}
_W93_REPORTED_DH_ADJUSTMENTS = {
    # The paper describes these as optimization adjustments before stating
    # that its final optimized thermodynamic properties appear in Table I.
    # Reapplying them is therefore a diagnostic alternative, not the
    # Table-I-based calculation.
    "Na2SiO3(s)": 2826.0,
    "Na2Si2O5(gamma)": -274.0,
    "K2SiO3(s)": -12282.0,
    "K2Si2O5(gamma)": -13397.0,
}


def _w93_table_i_gibbs(species: str, temperature: float) -> float:
    """Evaluate one transcribed W93 Table I H/S/Cp row in SI units."""
    enthalpy_298, entropy_298, cp = _W93_TABLE_I_ROWS[species]
    a, b, c, d, e, f, g = cp
    t0 = 298.15
    t = temperature
    enthalpy_increment = (
        a * (t - t0)
        + b * 1.0e-3 / 2.0 * (t**2 - t0**2)
        + c * 1.0e5 * (-1.0 / t + 1.0 / t0)
        + 2.0 * d * (math.sqrt(t) - math.sqrt(t0))
        + e * 1.0e8 * (-1.0 / (2.0 * t**2) + 1.0 / (2.0 * t0**2))
        + f * 1.0e-6 / 3.0 * (t**3 - t0**3)
        + g * 1.0e-9 / 4.0 * (t**4 - t0**4)
    )
    entropy_increment = (
        a * math.log(t / t0)
        + b * 1.0e-3 * (t - t0)
        + c * 1.0e5 * (-1.0 / (2.0 * t**2) + 1.0 / (2.0 * t0**2))
        + 2.0 * d * (1.0 / math.sqrt(t0) - 1.0 / math.sqrt(t))
        + e * 1.0e8 * (-1.0 / (3.0 * t**3) + 1.0 / (3.0 * t0**3))
        + f * 1.0e-6 / 2.0 * (t**2 - t0**2)
        + g * 1.0e-9 / 3.0 * (t**3 - t0**3)
    )
    return enthalpy_298 + enthalpy_increment - t * (
        entropy_298 + entropy_increment
    )


def test_w93_disilicate_cp298_supports_the_e_slot_transcription() -> None:
    row = _W93_TABLE_I_ROWS["K2Si2O5(gamma)"][2]
    a, b, c, d, e, f, g = row

    def cp(temperature: float) -> float:
        return (
            a + b * 1.0e-3 * temperature + c * 1.0e5 / temperature**2
            + d / math.sqrt(temperature) + e * 1.0e8 / temperature**3
            + f * 1.0e-6 * temperature**2 + g * 1.0e-9 * temperature**3
        )

    # With 22.8921 in e, Cp(298.15 K) is 160.7 J/mol/K, like the analogous
    # Na2Si2O5 alpha row (158.3); placing it in f would give 76.3.
    assert cp(298.15) == pytest.approx(160.7, abs=0.1)
    assert (
        a + b * 1.0e-3 * 298.15 + c * 1.0e5 / 298.15**2
        + d / math.sqrt(298.15) + f * 1.0e-6 * 298.15**2
        + 22.8921 * 1.0e-6 * 298.15**2 + g * 1.0e-9 * 298.15**3
    ) == pytest.approx(76.3, abs=0.1)
    sodium_alpha = _W93_TABLE_I_ROWS["Na2Si2O5(alpha) [298-951 K]"][2]
    na_a, na_b, na_c, na_d, na_e, na_f, na_g = sodium_alpha
    cp_na = (
        na_a + na_b * 1.0e-3 * 298.15 + na_c * 1.0e5 / 298.15**2
        + na_d / math.sqrt(298.15) + na_e * 1.0e8 / 298.15**3
        + na_f * 1.0e-6 * 298.15**2 + na_g * 1.0e-9 * 298.15**3
    )
    assert cp_na == pytest.approx(158.3, abs=0.1)


def _direct_binary_pair_excess(
    first: str,
    second: str,
    first_moles: float,
    second_moles: float,
    temperature: float,
    block,
) -> float:
    """Evaluate the published binary pair expression independently of Toop."""
    z = dict(zip(block.free_pool, block.coordination_numbers, strict=True))
    basis = z[first] * first_moles + z[second] * second_moles
    y_first = z[first] * first_moles / basis
    y_second = z[second] * second_moles / basis
    parameter = next(
        item for item in block.pair_parameters
        if frozenset((item.first_oxide, item.second_oxide))
        == frozenset((first, second))
    )
    if parameter.expansion == "Y_component":
        variable = y_first if parameter.expansion_oxide == first else y_second
    else:
        component_y = (
            y_first if parameter.expansion_oxide == first else y_second
        )
        variable = component_y / (y_first + y_second)
    omega = math.fsum(
        coefficient * variable**power
        for power, coefficient in parameter.omega_coefficients_J_mol
    )
    eta = math.fsum(
        coefficient * variable**power
        for power, coefficient in parameter.eta_coefficients_J_mol_K
    )
    delta = omega - eta * temperature
    log_k = -delta / (R_J_MOL_K * temperature)
    log_y_first, log_y_second = math.log(y_first), math.log(y_second)
    if log_k <= 0.0:
        low = 0.5 * (log_k + log_y_first + log_y_second) - 64.0
        high = min(log_y_first, log_y_second)

        def log_balance(log_q: float) -> float:
            ratio_first = math.exp(log_q - log_y_first)
            ratio_second = math.exp(log_q - log_y_second)
            if ratio_first >= 1.0 or ratio_second >= 1.0:
                return math.inf
            return (
                2.0 * log_q
                - log_y_first - math.log1p(-ratio_first)
                - log_y_second - math.log1p(-ratio_second)
                - log_k
            )

        for _ in range(128):
            middle = 0.5 * (low + high)
            if log_balance(middle) < 0.0:
                low = middle
            else:
                high = middle
        q = math.exp(0.5 * (low + high))
        homopair_first = y_first - q
        homopair_second = y_second - q
    else:
        small_y = min(y_first, y_second)
        large_y = max(y_first, y_second)
        log_small_y = math.log(small_y)
        difference = large_y - small_y
        log_difference = math.log(difference) if difference > 0.0 else -math.inf
        low = log_small_y - log_k - 64.0
        high = log_small_y

        def log_homopair_balance(log_small_pair: float) -> float:
            ratio = math.exp(log_small_pair - log_small_y)
            if ratio >= 1.0:
                return -math.inf
            log_q = log_small_y + math.log1p(-ratio)
            return (
                2.0 * log_q - log_small_pair
                - float(np.logaddexp(log_difference, log_small_pair))
                - log_k
            )

        for _ in range(128):
            middle = 0.5 * (low + high)
            if log_homopair_balance(middle) > 0.0:
                low = middle
            else:
                high = middle
        log_small_pair = 0.5 * (low + high)
        small_pair = math.exp(log_small_pair)
        q = small_y * -math.expm1(log_small_pair - log_small_y)
        if y_first <= y_second:
            homopair_first = small_pair
            homopair_second = difference + small_pair
        else:
            homopair_first = difference + small_pair
            homopair_second = small_pair
    pair_entropy = math.fsum((
        homopair_first * math.log(homopair_first / y_first**2),
        homopair_second * math.log(homopair_second / y_second**2),
        2.0 * q * math.log(q / (y_first * y_second)) if q > 0.0 else 0.0,
    ))
    pair_objective = R_J_MOL_K * temperature * pair_entropy + q * delta
    return basis / (2.0 * (first_moles + second_moles)) * pair_objective


@pytest.mark.parametrize(("first", "second"), _NEW_BINARY_PAIRS)
@pytest.mark.parametrize("temperature", (950.0, 1600.0))
def test_v4_reduces_to_each_new_published_binary_pair(
    first: str,
    second: str,
    temperature: float,
) -> None:
    block = load_profile("mqm-candidate-v4").melt_pack.mqm_candidate
    assert block is not None and block.pair_parameters
    amounts = {first: 0.37, second: 0.63}
    pool = np.asarray([amounts.get(name, 0.0) for name in block.free_pool])
    actual, _mu, _equivalent, _pairs, _enthalpy = (
        _mqm_multicomponent_pool_core(pool, temperature, block)
    )
    expected = _direct_binary_pair_excess(
        first, second, amounts[first], amounts[second], temperature, block
    )
    assert actual == pytest.approx(expected, abs=1.0e-7)


@pytest.mark.parametrize(("first", "second"), _IDEAL_BINARY_PAIRS)
def test_v4_unpublished_alkali_binaries_are_ideal(
    first: str,
    second: str,
) -> None:
    block = load_profile("mqm-candidate-v4").melt_pack.mqm_candidate
    assert block is not None
    amounts = {first: 0.37, second: 0.63}
    pool = np.asarray([amounts.get(name, 0.0) for name in block.free_pool])
    g_excess, *_ = _mqm_multicomponent_pool_core(pool, 1600.0, block)
    assert g_excess == pytest.approx(0.0, abs=1.0e-9)


def _binary_parent_activities(
    component_moles: dict[str, float],
    temperature: float,
    block,
) -> dict[str, float]:
    parent_names = block.parent_oxide_names
    parent_moles = np.zeros(len(parent_names), dtype=float)
    for component, amount in component_moles.items():
        if component == "NaO0.5":
            parent_moles[parent_names.index("Na2O")] = amount / 2.0
        elif component == "KO0.5":
            parent_moles[parent_names.index("K2O")] = amount / 2.0
        elif component == "AlO1.5":
            parent_moles[parent_names.index("Al2O3")] = amount / 2.0
        else:
            parent_moles[parent_names.index(component)] = amount
    pool_moles, mapping = _mqm_candidate_pool_moles_from_parents(
        parent_moles, parent_names, block
    )
    _g, pool_mu, _hessian, _equivalent, _enthalpy = (
        _mqm_multicomponent_pool_state(
            pool_moles, temperature, block, with_hessian=False
        )
    )
    _basis_gibbs, basis_mu, _basis_hessian = (
        _mqm_candidate_component_basis_correction(
            pool_moles, block, temperature
        )
    )
    factors = dict(_mqm_candidate_parent_activity_factors(
        pool_mu, basis_mu, mapping, temperature
    ))
    total = float(np.sum(parent_moles))
    return {
        name: float(parent_moles[index]) / total * factors[index]
        for index, name in enumerate(parent_names)
        if parent_moles[index] > 0.0
    }


def _eutectic_prediction(
    kind: str,
    *,
    reapply_reported_dh_adjustments: bool = False,
) -> tuple[float, float, np.ndarray]:
    profile = load_profile("mqm-candidate-v4")
    block = profile.melt_pack.mqm_candidate
    assert block is not None
    rt_scale = 100_000.0

    def solid_gibbs(species: str, temperature: float) -> float:
        gibbs = _w93_table_i_gibbs(species, temperature)
        if reapply_reported_dh_adjustments:
            gibbs += _W93_REPORTED_DH_ADJUSTMENTS.get(species, 0.0)
        return gibbs

    if kind == "Na":
        printed_x = 0.46
        start_temperature = 840.0 + 273.15
        lower_temperature = 900.0
        bounds_x = (0.34, 0.50)
        solid_species = ("Na2SiO3(s)", "Na2Si2O5(gamma)")
    else:
        # Figure 1 reports component mole fraction on the KO0.5-SiO2 basis.
        printed_x = 0.396
        start_temperature = 781.0 + 273.15
        # W93 Table I lists K2O(l) only above 1013 K.
        lower_temperature = 1013.01
        bounds_x = (1.0 / 3.0, 0.50)
        solid_species = ("K2SiO3(s)", "K2Si2O5(gamma)")

    def residual(state: np.ndarray) -> np.ndarray:
        temperature, x_silica = map(float, state)
        if kind == "Na":
            components = {"NaO0.5": 1.0 - x_silica, "SiO2": x_silica}
            parents = _binary_parent_activities(components, temperature, block)
            g_alkali = _w93_table_i_gibbs("Na2O(l)", temperature)
            g_silica = _w93_table_i_gibbs("SiO2(l)", temperature)
            mu_alkali = g_alkali + R_J_MOL_K * temperature * math.log(
                parents["Na2O"]
            )
            mu_silica = g_silica + R_J_MOL_K * temperature * math.log(
                parents["SiO2"]
            )
            residuals = (
                mu_alkali + mu_silica
                - solid_gibbs(solid_species[0], temperature),
                mu_alkali + 2.0 * mu_silica
                - solid_gibbs(solid_species[1], temperature),
            )
        else:
            component_moles = {
                "KO0.5": 1.0 - x_silica,
                "SiO2": x_silica,
            }
            parents = _binary_parent_activities(component_moles, temperature, block)
            g_alkali = _w93_table_i_gibbs("K2O(l)", temperature)
            g_silica = _w93_table_i_gibbs("SiO2(l)", temperature)
            mu_alkali = g_alkali + R_J_MOL_K * temperature * math.log(
                parents["K2O"]
            )
            mu_silica = g_silica + R_J_MOL_K * temperature * math.log(
                parents["SiO2"]
            )
            residuals = (
                mu_alkali + mu_silica
                - solid_gibbs(solid_species[0], temperature),
                mu_alkali + 2.0 * mu_silica
                - solid_gibbs(solid_species[1], temperature),
            )
        return np.asarray(residuals) / rt_scale

    solution = least_squares(
        residual,
        np.asarray((start_temperature, printed_x)),
        bounds=(
            np.asarray((lower_temperature, bounds_x[0])),
            np.asarray((1300.0, bounds_x[1])),
        ),
        xtol=1.0e-13,
        ftol=1.0e-13,
        gtol=1.0e-13,
    )
    assert solution.success
    residuals = residual(solution.x)
    temperature, x_silica = map(float, solution.x)
    return temperature - 273.15, x_silica, residuals * rt_scale


@pytest.mark.parametrize(
    ("kind", "printed_temperature_c", "printed_x_silica"),
    (("Na", 840.0, 0.46), ("K", 782.0, 0.396)),
)
def test_v4_reproduces_printed_alkali_silicate_eutectics(
    kind: str,
    printed_temperature_c: float,
    printed_x_silica: float,
) -> None:
    computed_temperature_c, computed_x_silica, residuals = _eutectic_prediction(kind)
    adjusted_temperature_c, adjusted_x_silica, adjusted_residuals = (
        _eutectic_prediction(kind, reapply_reported_dh_adjustments=True)
    )
    assert np.all(np.isfinite(residuals))
    assert np.all(np.isfinite(adjusted_residuals))
    if kind == "Na":
        assert adjusted_temperature_c == pytest.approx(817.153605, abs=0.01)
        assert adjusted_x_silica == pytest.approx(0.44520852, abs=1.0e-5)
        assert np.linalg.norm(adjusted_residuals) < 1.0e-4
    else:
        # The bounded diagnostic reaches 1300 K (1026.85 C), the upper T bound.
        assert adjusted_temperature_c == pytest.approx(1026.85, abs=0.01)
        assert adjusted_x_silica == pytest.approx(0.39007817, abs=1.0e-5)
        assert np.linalg.norm(adjusted_residuals) > 1.0e3
    assert np.linalg.norm(residuals) < 1.0e-4, (
        f"{kind} eutectic residuals remain {residuals} J/mol "
        f"at T={computed_temperature_c + 273.15:.6f} K "
        f"and X_SiO2={computed_x_silica:.8f}"
    )
    assert math.isfinite(adjusted_temperature_c)
    assert math.isfinite(adjusted_x_silica)
    # Both targets are the optimized-diagram labels (Na Fig. 3: 840 C,
    # X_SiO2 0.46; K Fig. 1: 782 C, X_SiO2 0.396). One rule for both: the
    # computed root must round to the printed label, i.e. lie within half a
    # unit of the last printed digit (0.5 C; 0.005 for 0.46, 0.0005 for 0.396).
    silica_tol = {"Na": 0.005, "K": 0.0005}[kind]
    temperature_tol = 0.5
    assert computed_temperature_c == pytest.approx(printed_temperature_c, abs=temperature_tol)
    assert computed_x_silica == pytest.approx(printed_x_silica, abs=silica_tol)


def test_v4_matches_v3_without_alkalis_and_profile_alias_stays_v3() -> None:
    composition = {
        "CaO": 0.16,
        "MgO": 0.19,
        "FeO": 0.12,
        "Al2O3": 0.21,
        "SiO2": 0.32,
    }
    options = {
        "allow_extrapolation": True,
        "allow_out_of_envelope": True,
    }
    v3 = evaluate(composition, 1873.0, profile="mqm-candidate-v3", **options)
    v4 = evaluate(composition, 1873.0, profile="mqm-candidate-v4", **options)
    for attribute in ("parent_activity", "parent_gamma", "parent_x_star"):
        np.testing.assert_array_equal(getattr(v4, attribute), getattr(v3, attribute))
    assert v4.D == v3.D
    bare = load_profile("mqm-candidate")
    v3_profile = load_profile("mqm-candidate-v3")
    assert bare.melt_pack.binding_digest == v3_profile.melt_pack.binding_digest


def test_v3_and_v4_report_activity_for_a_shared_trace_na_feed() -> None:
    feed = {
        "CaO": 0.249,
        "MgO": 0.25,
        "Al2O3": 0.20,
        "SiO2": 0.30,
        "Na2O": 0.001,
    }
    v3 = evaluate(
        feed, 1873.0, profile="mqm-candidate-v3",
        allow_extrapolation=True, allow_out_of_envelope=True,
    )
    v4 = evaluate(
        feed, 1873.0, profile="mqm-candidate-v4",
        allow_extrapolation=True, allow_out_of_envelope=True,
    )
    assert math.isfinite(v3.activity("Na2O")) and v3.activity("Na2O") > 0.0
    assert math.isfinite(v4.activity("Na2O")) and v4.activity("Na2O") > 0.0


def test_v4_parent_scope_and_orthosilicate_bound() -> None:
    block = load_profile("mqm-candidate-v4").melt_pack.mqm_candidate
    assert block is not None
    names = (*block.parent_oxide_names, "TiO2", "MnO", "P2O5", "Cr2O3")
    in_scope = np.asarray((
        0.14, 0.14, 0.14, 0.14, 0.14, 0.14, 0.142,
        0.0045, 0.0045, 0.0045, 0.0045,
    ))
    assert _mqm_candidate_in_scope(names, in_scope, block)
    below_pool_floor = in_scope.copy()
    below_pool_floor[0] -= 0.0021
    below_pool_floor[-2] += 0.0021
    assert not _mqm_candidate_in_scope(names, below_pool_floor, block)
    one_other_too_large = in_scope.copy()
    one_other_too_large[-2] = 0.01
    assert not _mqm_candidate_in_scope(names, one_other_too_large, block)

    # X_SiO2=1/(1+4)=0.20 for the orthosilicate limit on model-component
    # amounts; two Na2O parent moles supply four NaO0.5 component moles.
    orthosilicate = np.asarray((0.0, 0.0, 0.0, 0.0, 2.0, 0.0, 1.0))
    assert _mqm_candidate_in_scope(block.parent_oxide_names, orthosilicate, block)
    below_orthosilicate = orthosilicate.copy()
    below_orthosilicate[4] = 2.01
    assert not _mqm_candidate_in_scope(
        block.parent_oxide_names, below_orthosilicate, block
    )
    with pytest.raises(ImccMQMCandidateOutOfScopeError) as refusal:
        evaluate(
            {"Na2O": 2.01, "SiO2": 1.0},
            1673.0,
            profile="mqm-candidate-v4",
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
    assert refusal.value.code == "imcc_mqm_candidate_binary_only"


def test_v4_stable_in_scope_na_bearing_basalt_at_1673_k() -> None:
    result = evaluate(
        {
            "SiO2": 0.52,
            "Al2O3": 0.13,
            "FeO": 0.09,
            "MgO": 0.14,
            "CaO": 0.09,
            "Na2O": 0.025,
            "K2O": 0.005,
        },
        1673.0,
        profile="mqm-candidate-v4",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    assert np.all(np.isfinite(result.parent_activity))
    assert result.activity("Na2O") > 0.0
    # evaluate() returns only after its MQM Gibbs stability checks accept
    # the selected root.


def test_v4_redox_projection_supplies_alkali_activities_to_gas(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    observed_parent_names: list[str] = []
    original = redox_module._mqm_candidate_parent_activity_factors

    def record_projection(pool_mu, basis_mu, mapping, temperature):
        parent_names = load_profile("mqm-candidate-v4").melt_pack.parent_oxides
        observed_parent_names.extend(
            parent_names[parent_index]
            for _pool_index, parent_index, _multiplier in mapping
        )
        return original(pool_mu, basis_mu, mapping, temperature)

    monkeypatch.setattr(
        redox_module, "_mqm_candidate_parent_activity_factors", record_projection
    )
    inventory = {
        "Ca": 0.09,
        "Mg": 0.14,
        "Fe": 0.09,
        "Al": 0.26,
        "Si": 0.52,
        "Na": 0.05,
        "K": 0.01,
        "O": 1.78,
    }
    redox = evaluate_redox(
        inventory,
        1873.0,
        "imposed",
        lambda_imposed=-8.0,
        profile="mqm-candidate-v4",
    )
    assert "Na2O" in observed_parent_names
    assert "K2O" in observed_parent_names
    assert redox.parent_activity["Na2O"] > 0.0
    assert redox.parent_activity["K2O"] > 0.0

    parents = tuple(redox.parent_activity)
    pressures = evaluate_gas(
        redox.parent_activity,
        1873.0,
        1.0e-8,
        parent_oxides=parents,
        gas_species=("Na", "NaO", "K", "KO"),
        profile="mqm-candidate-v4",
        allow_extrapolation=True,
    )
    for channel in ("Na", "NaO", "K", "KO"):
        assert math.isfinite(pressures[channel]) and pressures[channel] > 0.0


def test_v4_sanity_activities_against_default_at_two_temperatures() -> None:
    feeds = {
        "albite composition": ("mol", {"Na2O": 0.5, "Al2O3": 0.5, "SiO2": 3.0}),
        "low-Na basalt": (
            "wt",
            {
                "SiO2": 52.0,
                "Al2O3": 15.0,
                "FeO": 8.0,
                "MgO": 12.0,
                "CaO": 10.0,
                "Na2O": 2.0,
                "K2O": 1.0,
            },
        ),
    }
    for _label, (basis_type, feed) in feeds.items():
        for temperature in (1473.0, 1773.0):
            default = evaluate(
                feed,
                temperature,
                basis_type=basis_type,
                allow_extrapolation=True,
                allow_out_of_envelope=True,
            )
            assert math.isfinite(default.activity("SiO2"))
            assert math.isfinite(default.activity("Na2O"))
            candidate_options = {
                "profile": "mqm-candidate-v4",
                "basis_type": basis_type,
                "allow_extrapolation": True,
                "allow_out_of_envelope": True,
            }
            if (
                (_label == "albite composition")
                or (_label == "low-Na basalt" and temperature == 1473.0)
            ):
                with pytest.raises(ImccMQMCandidateNonconvexError):
                    evaluate(feed, temperature, **candidate_options)
                continue
            candidate = evaluate(feed, temperature, **candidate_options)
            assert math.isfinite(candidate.activity("SiO2"))
            assert math.isfinite(candidate.activity("Na2O"))


def test_v1_v2_v3_and_default_pack_bytes_are_unchanged() -> None:
    expected = {
        "imcc-sf04-d066-mqm-candidate-v1.json": "5e9b77fad905643983d82b020a67a408eaa2201c2565ca4d62423268a3ef47c7",
        "imcc-sf04-d066-mqm-candidate-v2.json": "a45ea43d3fec6ee0fc6a5468288318bbcbaf1561b07d760c32dd425aa61745ab",
        "imcc-sf04-d066-mqm-candidate-v3.json": "ab16e007003c3ede451cf92b95de5cc7713e02c15a11e35e2ceb1cd4e249df35",
        "imcc-sf04-d066-v4.json": "5ad550f626a49ebd683211b6f5fd6d0269eb3f2eec93d714bf7ccb2475e82d29",
    }
    for filename, digest in expected.items():
        raw = (ROOT / "src/openimcc/data/packs" / filename).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == digest
    manifest = json.loads(
        (ROOT / "src/openimcc/data/packs/MANIFEST.json").read_text(
            encoding="utf-8"
        )
    )
    assert next(
        entry for entry in manifest["packs"]
        if entry["file"] == "imcc-sf04-d066-mqm-candidate-v3.json"
    )["role"] == "opt-in"
    assert load_profile("mqm-candidate-v4").melt_pack.binding_digest == (
        "cb79cc667581b5ce96ab1103ee081e8cc40bad569283b405258ef2368e0ad452"
    )
