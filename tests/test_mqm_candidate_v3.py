from __future__ import annotations

from dataclasses import replace
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

import openimcc.kernel as kernel_module
from openimcc import (
    ImccMQMCandidateOutOfScopeError,
    evaluate,
    load_datapack,
    load_profile,
)
from openimcc._constants import R_J_MOL_K
from openimcc.kernel import (
    _mqm_candidate_pair_value,
    _mqm_candidate_v3_or_later_pair_model_active,
    _mqm_multicomponent_pool_core,
)
from openimcc.model import _effectively_within_parent_set_moles


_COORDINATION = {
    "CaO": 1.37744375,
    "MgO": 1.37744375,
    "FeO": 1.37744375,
    "AlO1.5": 2.066165625,
    "SiO2": 2.7548875,
}


def _binary_pair_excess(
    first: str,
    second: str,
    n_first: float,
    n_second: float,
    temperature: float,
) -> float:
    """Evaluate the published two-component pair Gibbs expression directly."""
    pair_basis = (
        _COORDINATION[first] * n_first
        + _COORDINATION[second] * n_second
    )
    y_first = _COORDINATION[first] * n_first / pair_basis
    y_second = _COORDINATION[second] * n_second / pair_basis
    y = {
        first: y_first,
        second: y_second,
    }
    pair_fraction_first = n_first / (n_first + n_second)
    pair = frozenset((first, second))

    if pair == frozenset(("MgO", "SiO2")):
        silica = y["SiO2"]
        omega = -86090 - 48974 * silica + 328109 * silica**7
        eta = -37.656 * silica + 125.52 * silica**7
    elif pair == frozenset(("CaO", "SiO2")):
        silica = y["SiO2"]
        omega = (
            -158218 - 37932 * silica - 90148 * silica**5
            + 439893 * silica**7
        )
        eta = -19.456 + 133.888 * silica**7
    elif pair == frozenset(("FeO", "SiO2")):
        silica = y["SiO2"]
        omega = (
            -17697 - 38528 * silica + 842570 * silica**5
            - 1549201 * silica**6 + 962015 * silica**7
        )
        eta = -16.736 + 62.76 * silica**7
    elif pair == frozenset(("AlO1.5", "SiO2")):
        silica = y["SiO2"]
        omega = (
            4800 + 100784 * silica**3 - 142068 * silica**5
            + 78571 * silica**7
        )
        eta = 0.0
    elif pair == frozenset(("CaO", "AlO1.5")):
        aluminate = y["AlO1.5"]
        omega = -121164 - 353674 * aluminate**4
        eta = -27.196 - 115.06 * aluminate**4
    elif pair == frozenset(("MgO", "AlO1.5")):
        aluminate = y["AlO1.5"]
        omega = -79220 + 97424 * aluminate**6 - 122913 * aluminate**7
        eta = -19.665
    elif pair == frozenset(("FeO", "AlO1.5")):
        aluminate = y["AlO1.5"]
        omega = -64651 - 28738 * aluminate**2
        eta = -47.698
    elif pair == frozenset(("CaO", "MgO")):
        x_ca = pair_fraction_first if first == "CaO" else 1.0 - pair_fraction_first
        omega, eta = 45329 - 30583 * x_ca, 0.0
    elif pair == frozenset(("CaO", "FeO")):
        x_fe = pair_fraction_first if first == "FeO" else 1.0 - pair_fraction_first
        omega, eta = -82362 - 40052 * x_fe**7, -20.92
    elif pair == frozenset(("FeO", "MgO")):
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
    p_first = y_first - q
    p_second = y_second - q
    p_cross = 2.0 * q
    entropy = math.fsum((
        p_first * math.log(p_first / y_first**2),
        p_second * math.log(p_second / y_second**2),
        p_cross * math.log(p_cross / (2.0 * y_first * y_second)),
    ))
    return pair_basis / (2.0 * (n_first + n_second)) * (
        R_J_MOL_K * temperature * entropy + q * delta
    )


def _binary_activity(
    first: str,
    second: str,
    x_first: float,
    temperature: float,
) -> tuple[float, float]:
    """Differentiate the binary molar excess Gibbs curve for activities."""
    step = 1.0e-5

    def excess(x: float) -> float:
        return _binary_pair_excess(first, second, x, 1.0 - x, temperature)

    g_excess = excess(x_first)
    derivative = (excess(x_first + step) - excess(x_first - step)) / (2.0 * step)
    mu_first = g_excess + (1.0 - x_first) * derivative
    mu_second = g_excess - x_first * derivative
    rt = R_J_MOL_K * temperature
    return (
        x_first * math.exp(mu_first / rt),
        (1.0 - x_first) * math.exp(mu_second / rt),
    )


_BINARY_PAIRS = (
    ("MgO", "SiO2"),
    ("CaO", "SiO2"),
    ("FeO", "SiO2"),
    ("CaO", "MgO"),
    ("CaO", "FeO"),
    ("FeO", "MgO"),
    ("CaO", "AlO1.5"),
    ("AlO1.5", "SiO2"),
    ("MgO", "AlO1.5"),
    ("FeO", "AlO1.5"),
)


@pytest.mark.parametrize(("first", "second"), _BINARY_PAIRS)
def test_v3_reduces_to_each_published_binary_pair(
    first: str,
    second: str,
) -> None:
    block = load_profile("mqm-candidate-v3").melt_pack.mqm_candidate
    assert block is not None and block.pair_parameters
    amounts = {first: 0.37, second: 0.63}
    pool = np.asarray([amounts.get(name, 0.0) for name in block.free_pool])
    temperature = 1900.0

    actual, _mu, _equivalent, _pairs, _enthalpy = (
        _mqm_multicomponent_pool_core(pool, temperature, block)
    )
    expected = _binary_pair_excess(
        first, second, amounts[first], amounts[second], temperature
    )
    assert actual == pytest.approx(expected, abs=1.0e-7)


@pytest.mark.parametrize(
    ("basic", "expected_omega"),
    (
        ("CaO", lambda y: -121164.0 - 353674.0 * y**4),
        ("MgO", lambda y: -79220.0 + 97424.0 * y**6 - 122913.0 * y**7),
        ("FeO", lambda y: -64651.0 - 28738.0 * y**2),
    ),
)
def test_v3_basic_aluminate_pairs_use_pair_normalized_y(
    basic: str,
    expected_omega,
) -> None:
    block = load_profile("mqm-candidate-v3").melt_pack.mqm_candidate
    assert block is not None
    parameter = next(
        item for item in block.pair_parameters
        if frozenset((item.first_oxide, item.second_oxide))
        == frozenset((basic, "AlO1.5"))
    )
    assert parameter.expansion == "pair_fraction"
    assert parameter.expansion_oxide == "AlO1.5"
    fractions = np.asarray((0.11, 0.21, 0.16, 0.31, 0.21))
    y_pair = fractions[block.free_pool.index("AlO1.5")] / math.fsum(
        fractions[block.free_pool.index(name)]
        for name in (basic, "AlO1.5")
    )
    _delta, omega, _gradient = _mqm_candidate_pair_value(
        parameter, fractions, block, 1873.0
    )
    assert omega == pytest.approx(expected_omega(y_pair), abs=1.0e-10)


@pytest.mark.parametrize(
    ("first", "second", "coefficient", "numerator", "power"),
    (
        ("CaO", "SiO2", -88144.0, "AlO1.5", 2),
        ("AlO1.5", "SiO2", -48668.0, "CaO", 1),
    ),
)
def test_v3_ternary_values_and_analytic_derivatives(
    first: str,
    second: str,
    coefficient: float,
    numerator: str,
    power: int,
) -> None:
    block = load_profile("mqm-candidate-v3").melt_pack.mqm_candidate
    assert block is not None
    base_block = replace(block, ternary_parameters=())
    parameter = next(
        item for item in block.pair_parameters
        if frozenset((item.first_oxide, item.second_oxide))
        == frozenset((first, second))
    )
    fractions = np.asarray((0.17, 0.19, 0.13, 0.27, 0.24))
    names = block.free_pool
    denominator_names = ("CaO", "AlO1.5")
    denominator = math.fsum(
        fractions[names.index(name)] for name in denominator_names
    )
    expected_value = coefficient * (
        fractions[names.index(numerator)] / denominator
    ) ** power

    _base_delta, base_omega, base_gradient = _mqm_candidate_pair_value(
        parameter, fractions, base_block, 1873.0
    )
    _full_delta, full_omega, full_gradient = _mqm_candidate_pair_value(
        parameter, fractions, block, 1873.0
    )
    assert full_omega - base_omega == pytest.approx(expected_value, abs=1.0e-10)
    analytic = full_gradient - base_gradient

    def correction(at: np.ndarray) -> float:
        return (
            _mqm_candidate_pair_value(parameter, at, block, 1873.0)[1]
            - _mqm_candidate_pair_value(parameter, at, base_block, 1873.0)[1]
        )

    step = 1.0e-7
    finite_difference = np.zeros(len(names))
    for index in range(len(names)):
        plus, minus = fractions.copy(), fractions.copy()
        plus[index] += step
        minus[index] -= step
        finite_difference[index] = (
            correction(plus) - correction(minus)
        ) / (2.0 * step)
    np.testing.assert_allclose(analytic, finite_difference, rtol=2.0e-8, atol=2.0e-4)


def test_v3_excess_chemical_potentials_differentiate_total_excess_gibbs() -> None:
    block = load_profile("mqm-candidate-v3").melt_pack.mqm_candidate
    assert block is not None
    target_equivalent = np.asarray((0.2, 0.0, 0.0, 0.3, 0.5))
    coordination = np.asarray(block.coordination_numbers)
    pool = target_equivalent / coordination
    pool /= float(np.sum(pool))
    temperature = 1873.0

    _gibbs, chemical_potentials, equivalent, _pairs, _enthalpy = (
        _mqm_multicomponent_pool_core(pool, temperature, block)
    )
    np.testing.assert_allclose(equivalent, target_equivalent, atol=1.0e-15)

    def extensive_excess(amounts: np.ndarray) -> float:
        molar_excess = _mqm_multicomponent_pool_core(
            amounts, temperature, block
        )[0]
        return float(np.sum(amounts)) * molar_excess

    active = np.flatnonzero(target_equivalent > 0.0)
    finite_difference = np.zeros(active.size)
    for offset, index in enumerate(active):
        step = float(pool[index]) * 1.0e-5
        plus, minus = pool.copy(), pool.copy()
        plus[index] += step
        minus[index] -= step
        finite_difference[offset] = (
            extensive_excess(plus) - extensive_excess(minus)
        ) / (2.0 * step)

    np.testing.assert_allclose(
        finite_difference,
        chemical_potentials[active],
        rtol=2.0e-6,
        atol=2.0e-3,
    )


def test_v3_scope_uses_parent_oxide_shares_and_keeps_refusal_code() -> None:
    profile = load_profile("mqm-candidate-v3")
    block = profile.melt_pack.mqm_candidate
    assert block is not None
    assert block.parent_oxide_names == ("CaO", "MgO", "FeO", "Al2O3", "SiO2")
    names = (*block.parent_oxide_names, "Na2O", "K2O")
    assert _effectively_within_parent_set_moles(
        names,
        np.asarray((0.1964, 0.1964, 0.1964, 0.1964, 0.1964, 0.009, 0.009)),
        block.parent_oxide_names,
    )
    with pytest.raises(ImccMQMCandidateOutOfScopeError) as refusal:
        evaluate(
            {
                "CaO": 0.20, "MgO": 0.20, "FeO": 0.15,
                "Al2O3": 0.20, "SiO2": 0.23, "Na2O": 0.02,
            },
            1873.0,
            profile="mqm-candidate-v3",
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
    assert refusal.value.code == "imcc_mqm_candidate_binary_only"


def test_v3_matches_v2_on_cao_sio2_with_no_alumina() -> None:
    composition = {"CaO": 0.4, "SiO2": 0.6}
    v2 = evaluate(
        composition, 1873.0, profile="mqm-candidate-v2",
        allow_extrapolation=True, allow_out_of_envelope=True,
    )
    v3 = evaluate(
        composition, 1873.0, profile="mqm-candidate-v3",
        allow_extrapolation=True, allow_out_of_envelope=True,
    )
    np.testing.assert_allclose(v3.parent_activity, v2.parent_activity, rtol=1.0e-12, atol=0.0)
    np.testing.assert_allclose(v3.parent_gamma, v2.parent_gamma, rtol=1.0e-12, atol=0.0)
    np.testing.assert_allclose(v3.parent_x_star, v2.parent_x_star, rtol=1.0e-12, atol=0.0)
    assert v3.D == pytest.approx(v2.D, rel=1.0e-13, abs=0)


def test_mqm_profile_aliases_and_v2_reproduce_their_packs() -> None:
    alumina_feed = {"CaO": 0.2, "Al2O3": 0.2, "SiO2": 0.6}
    newest = evaluate(
        alumina_feed, 1873.15, profile="mqm-candidate",
        allow_extrapolation=True, allow_out_of_envelope=True,
    )
    alias = evaluate(
        alumina_feed, 1873.15, profile="mqm-candidate-v3",
        allow_extrapolation=True, allow_out_of_envelope=True,
    )
    v3_pack = load_datapack(
        Path(__file__).resolve().parents[1]
        / "src/openimcc/data/packs/imcc-sf04-d066-mqm-candidate-v3.json"
    )
    v3_pack_result = evaluate(
        alumina_feed, 1873.15, pack=v3_pack,
        allow_extrapolation=True, allow_out_of_envelope=True,
    )
    for attribute in ("parent_activity", "parent_gamma", "parent_x_star"):
        np.testing.assert_array_equal(
            getattr(newest, attribute), getattr(alias, attribute)
        )
        np.testing.assert_array_equal(
            getattr(alias, attribute), getattr(v3_pack_result, attribute)
        )
    assert newest.D == alias.D
    assert alias.D == v3_pack_result.D

    cao_mgo_silica_feed = {"CaO": 1.0, "MgO": 1.0, "SiO2": 2.0}
    options = {"allow_extrapolation": True, "allow_out_of_envelope": True}
    v2_profile = evaluate(
        cao_mgo_silica_feed, 1873.15, profile="mqm-candidate-v2", **options
    )
    old_v2_pack = load_datapack(
        Path(__file__).resolve().parents[1]
        / "src/openimcc/data/packs/imcc-sf04-d066-mqm-candidate-v2.json"
    )
    old_v2 = evaluate(cao_mgo_silica_feed, 1873.15, pack=old_v2_pack, **options)
    for attribute in ("parent_activity", "parent_gamma", "parent_x_star"):
        np.testing.assert_array_equal(
            getattr(v2_profile, attribute), getattr(old_v2, attribute)
        )
    assert v2_profile.D == old_v2.D


def test_v3_accepts_a_stable_cmas_liquid_at_1873_k() -> None:
    result = evaluate(
        {"CaO": 0.20, "MgO": 0.20, "Al2O3": 0.20, "SiO2": 0.40},
        1873.0,
        profile="mqm-candidate-v3",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    assert np.all(np.isfinite(result.parent_activity))


@pytest.mark.parametrize(
    ("basic_oxide", "x_al", "temperature", "expected_basic", "expected_al"),
    (
        ("CaO", 0.60, 1773.15, 0.03698, None),
        ("MgO", 0.50, 2473.15, 0.310, 0.405),
        ("FeO", 0.50, 2473.15, None, 0.608),
    ),
)
def test_v3_silica_free_binaries_use_pair_model_through_evaluate(
    basic_oxide: str,
    x_al: float,
    temperature: float,
    expected_basic: float | None,
    expected_al: float | None,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    pool_stability_checks = []
    if basic_oxide == "CaO":
        original_pool_check = (
            kernel_module._mqm_candidate_pool_tangent_plane_minimum
        )

        def record_pool_check(*args, **kwargs):
            pool_stability_checks.append(None)
            return original_pool_check(*args, **kwargs)

        monkeypatch.setattr(
            kernel_module,
            "_mqm_candidate_pool_tangent_plane_minimum",
            record_pool_check,
        )
    result = evaluate(
        {
            basic_oxide: 1.0 - x_al,
            "Al2O3": x_al / 2.0,
        },
        temperature,
        profile="mqm-candidate-v3",
    )
    activities = dict(zip(result.parent_oxides, result.parent_activity))
    if expected_basic is not None:
        if basic_oxide == "CaO":
            assert activities[basic_oxide] == pytest.approx(
                expected_basic, abs=1.0e-5
            )
        else:
            assert round(activities[basic_oxide], 3) == expected_basic
    if expected_al is not None:
        assert round(math.sqrt(activities["Al2O3"]), 3) == expected_al
    if basic_oxide == "CaO":
        # Activity postprocessing also runs without the solver gate. This
        # spy pins the distinct pool-stability check selected by that gate.
        assert pool_stability_checks


def test_v3_silica_free_ca_mg_aluminate_is_finite() -> None:
    result = evaluate(
        {"CaO": 0.3, "MgO": 0.3, "Al2O3": 0.2},
        1873.0,
        profile="mqm-candidate-v3",
    )
    assert np.all(np.isfinite(result.parent_activity))


def test_v2_silica_free_cao_mgo_does_not_use_the_new_v3_gate() -> None:
    composition = {"CaO": 0.5, "MgO": 0.5}
    v2 = evaluate(composition, 1873.0, profile="mqm-candidate-v2")
    block = load_profile("mqm-candidate-v2").melt_pack.mqm_candidate
    assert block is not None
    assert not _mqm_candidate_v3_or_later_pair_model_active(
        block, ("CaO", "MgO")
    )
    assert np.all(np.isfinite(v2.parent_activity))


def _paper_check_values() -> dict[str, float]:
    """Compute paper checks from the transcribed binary equations only."""
    cao_activity, _ = _binary_activity(
        "CaO", "AlO1.5", 0.4, 1773.15
    )
    mg_activity, al_activity_mg = _binary_activity(
        "MgO", "AlO1.5", 0.5, 2473.15
    )
    fe_activity, al_activity_fe = _binary_activity(
        "FeO", "AlO1.5", 0.5, 2473.15
    )
    temperature = 2163.15
    max_al_silica_excess = max(
        _binary_pair_excess(
            "AlO1.5", "SiO2", 1.0 - x_silica, x_silica, temperature
        )
        for x_silica in np.linspace(0.0, 1.0, 10001)[1:-1]
    )
    return {
        "cao_activity_at_x_al_0_6": cao_activity,
        "al_sio2_max_gex_J_mol": max_al_silica_excess,
        "mgo_activity_at_x_al_0_5": mg_activity,
        "alo_activity_mg_pair_at_x_al_0_5": al_activity_mg,
        "alo_activity_fe_pair_at_x_al_0_5": al_activity_fe,
        "feo_activity_at_x_al_0_5": fe_activity,
    }


def test_v3_reproduces_printed_binary_checks() -> None:
    values = _paper_check_values()
    # P1 Fig. 2, printed p. 810: CaO activity at 1500 °C, x_AlO1.5=0.60;
    # the plotted lower curve reads about 0.04 to the figure's 0.01 precision.
    assert round(values["cao_activity_at_x_al_0_6"], 2) == 0.04
    # P1 text at printed p. 811: max integral excess Gibbs energy is about
    # 5 kJ/mol for AlO1.5-SiO2 at 1890 °C.
    assert round(values["al_sio2_max_gex_J_mol"], -3) == 5000.0
    # P2 Table II, printed p. 198, 2200 °C and x_AlO1.5=0.5.
    assert round(values["mgo_activity_at_x_al_0_5"], 3) == 0.310
    assert round(values["alo_activity_mg_pair_at_x_al_0_5"], 3) == 0.405
    assert round(values["alo_activity_fe_pair_at_x_al_0_5"], 3) == 0.608
    assert values["feo_activity_at_x_al_0_5"] == pytest.approx(
        0.789, abs=0.001
    )


def test_v3_al_silica_consolute_pins_printed_coefficients() -> None:
    temperature_step = 0.002

    def liquid_gibbs(x_al: float, temperature: float) -> float:
        x_silica = 1.0 - x_al
        ideal = R_J_MOL_K * temperature * math.fsum((
            x_al * math.log(x_al),
            x_silica * math.log(x_silica),
        ))
        return ideal + _binary_pair_excess(
            "AlO1.5", "SiO2", x_al, x_silica, temperature
        )

    def critical_conditions(state: np.ndarray) -> np.ndarray:
        x_al, temperature = map(float, state)
        g = lambda x: liquid_gibbs(x, temperature)
        step = temperature_step
        second = (g(x_al + step) - 2.0 * g(x_al)
                  + g(x_al - step)) / step**2
        third = (
            g(x_al + 2.0 * step) - 2.0 * g(x_al + step)
            + 2.0 * g(x_al - step) - g(x_al - 2.0 * step)
        ) / (2.0 * step**3)
        return np.asarray((second, third)) / 1.0e5

    solution = least_squares(
        critical_conditions,
        np.asarray((0.39, 1581.47)),
        bounds=(np.asarray((0.1, 1450.0)), np.asarray((0.8, 1750.0))),
        xtol=1.0e-14,
        ftol=1.0e-14,
        gtol=1.0e-14,
    )
    assert solution.success
    assert np.linalg.norm(critical_conditions(solution.x)) < 1.0e-8
    temperature_c = float(solution.x[1] - 273.15)
    silica_mol_percent = 100.0 * (1.0 - float(solution.x[0]))

    # P1 p. 811 prints 1313 °C / 61 mol% SiO2; the printed Eq. 16 gives
    # 1308.32 °C / 61.39 mol% (4.7 K lower). The same method gives FeO–SiO2
    # 1998.86 °C vs 1999 °C. b, R, and ITS-90 sensitivities are each under
    # 0.4 K; P1 states ±25 °C diagram uncertainty for X_SiO2 < 0.8. A
    # hypothetical single-digit Y_SiO2^5 coefficient change, −142068 to
    # −142868, reproduces the rounded printed point, but the printed 0 was
    # image-checked and the coefficient here remains as printed.
    assert temperature_c == pytest.approx(1308.32, abs=0.5)
    assert silica_mol_percent == pytest.approx(61.39, abs=0.1)


if __name__ == "__main__":
    for label, value in _paper_check_values().items():
        print(f"{label}: computed={value:.8f}")
    print("printed: P1 Fig. 2 ≈0.04; P1 text ≈5000 J/mol; P2 Table II 0.310, 0.405, 0.608")
