"""Runtime gates for named activity and gas-pressure uncertainty records."""

from __future__ import annotations

import hashlib
import math

import pytest

import openimcc.gas as gas_module
from openimcc import evaluate
from openimcc.gas import (
    R_J_MOL_K,
    _gas_pressure_uncertainty,
    evaluate_gas,
    load_gas_datapack,
)
from openimcc.trace_components import (
    TraceActivityEstimate,
    trace_activity_bias_estimate,
)
from openimcc.trace_envelope_calibration import _iw_log10_fO2_bar
from openimcc.uncertainty import (
    UncertaintyRecord,
    scale_systematic_intervals,
    uncertainty_record,
)


@pytest.fixture(scope="module")
def gas_datapack():
    return load_gas_datapack()


def test_shared_random_source_contributions_are_combined_before_rss() -> None:
    record, _reason = _gas_pressure_uncertainty(
        {"A": 0.5, "B": -1.0},
        {
            "A": UncertaintyRecord(0.1, {"shared": 0.1}),
            "B": UncertaintyRecord(0.2, {"shared": 0.2}),
        },
        fO2_coefficient=0.0,
        log_k_coefficient=0.0,
        delta_h_J_mol=0.0,
        T_K=1800.0,
        sigma_log_fo2=None,
        sigma_T=None,
        activity_temperature_unquantified=False,
    )

    assert record is not None
    assert record.terms["shared"] == pytest.approx(-0.15)
    assert record.sigma_dex == pytest.approx(0.15)


def test_systematic_interval_endpoints_swap_for_negative_coefficient() -> None:
    scaled = scale_systematic_intervals(((0.02, 0.05, "trace"),), -2.0)

    assert scaled == ((-0.1, -0.04, "trace"),)


def test_trace_activity_bias_estimate_reproduces_lunar_exposures() -> None:
    weighted_exposures = {
        "NiO": 0.000690038603 / 2.0,
        "Cr2O3": 0.002866577261 / 2.0,
        "P2O5": 0.001753973865 / 4.0,
        "S": 0.000166380512 / 2.0,
    }

    assert trace_activity_bias_estimate(weighted_exposures) == pytest.approx(
        0.031666, abs=1.0e-6
    )


@pytest.mark.parametrize(
    ("species", "coefficient"),
    (("Na", 0.25), ("SiO", 0.5)),
)
def test_fo2_uncertainty_matches_centered_finite_difference(
    species: str, coefficient: float, gas_datapack
) -> None:
    activities = {"Na2O": 0.35, "SiO2": 0.52}
    temperature = 1800.0
    log_fO2 = -9.0
    sigma = 0.1
    step = 1.0e-5

    result = evaluate_gas(
        activities,
        temperature,
        10.0**log_fO2,
        gas_datapack,
        gas_species=("Na", "SiO"),
        sigma_log_fo2=sigma,
    )
    plus = evaluate_gas(
        activities,
        temperature,
        10.0 ** (log_fO2 + step),
        gas_datapack,
        gas_species=("Na", "SiO"),
    )
    minus = evaluate_gas(
        activities,
        temperature,
        10.0 ** (log_fO2 - step),
        gas_datapack,
        gas_species=("Na", "SiO"),
    )
    finite_difference = (
        math.log10(plus[species]) - math.log10(minus[species])
    ) / (2.0 * step)

    uncertainty = result.uncertainty[species]
    assert uncertainty is not None
    assert uncertainty.terms["caller_fo2"] / sigma == pytest.approx(
        coefficient, abs=1.0e-10
    )
    assert uncertainty.terms["caller_fo2"] / sigma == pytest.approx(
        abs(finite_difference), abs=1.0e-8
    )


@pytest.mark.parametrize("species", ("Na", "SiO"))
def test_temperature_uncertainty_matches_centered_finite_difference(
    species: str, gas_datapack
) -> None:
    activities = {"Na2O": 0.35, "SiO2": 0.52}
    temperature = 1800.0
    fO2 = 1.0e-9
    sigma = 10.0
    step = 0.05

    result = evaluate_gas(
        activities,
        temperature,
        fO2,
        gas_datapack,
        gas_species=("Na", "SiO"),
        sigma_T=sigma,
    )
    plus = evaluate_gas(
        activities,
        temperature + step,
        fO2,
        gas_datapack,
        gas_species=("Na", "SiO"),
    )
    minus = evaluate_gas(
        activities,
        temperature - step,
        fO2,
        gas_datapack,
        gas_species=("Na", "SiO"),
    )
    finite_difference = (
        math.log10(plus[species]) - math.log10(minus[species])
    ) / (2.0 * step)

    uncertainty = result.uncertainty[species]
    assert uncertainty is not None
    assert uncertainty.terms["caller_temperature"] / sigma == pytest.approx(
        abs(finite_difference), abs=1.0e-7
    )


def test_absent_sigma_inputs_are_recorded_without_random_terms(gas_datapack) -> None:
    result = evaluate_gas(
        {"Na2O": 0.35}, 1800.0, 1.0e-9, gas_datapack, gas_species="Na"
    )
    uncertainty = result.uncertainty["Na"]

    assert uncertainty is not None
    assert uncertainty.sigma_dex == 0.0
    assert not uncertainty.terms
    assert "caller_fo2" in uncertainty.unquantified
    assert "caller_temperature" in uncertainty.unquantified
    assert "thermo_data" in uncertainty.unquantified
    assert "parent_activity" in uncertainty.unquantified


def test_ngas_two_gas_gibbs_sigma_matches_centered_finite_difference(
    gas_datapack, monkeypatch
) -> None:
    source_id = "synthetic_gas_source"
    sigma_kJ_mol = 0.75
    temperature = 1800.0
    gas_name = "SiO"
    parent = "SiO2"
    original_reaction = gas_module._GAS_REACTIONS[gas_name]
    monkeypatch.setitem(
        gas_module._GAS_REACTIONS,
        gas_name,
        (original_reaction[0], 2.0, original_reaction[2]),
    )
    monkeypatch.setattr(
        gas_module,
        "_source_table_identifier",
        lambda _ref: source_id,
    )
    monkeypatch.setattr(
        gas_module,
        "_gas_formation_enthalpy_298_rows",
        lambda: {source_id: {"uncertainty_kJ_mol": sigma_kJ_mol}},
    )
    activities = {parent: 0.52}
    nominal = evaluate_gas(
        activities,
        temperature,
        1.0e-9,
        gas_datapack,
        gas_species=gas_name,
    )
    uncertainty = nominal.uncertainty[gas_name]
    assert uncertainty is not None
    assert source_id in uncertainty.terms
    assert uncertainty.terms[source_id] < 0.0
    assert "parent_activity" in uncertainty.unquantified

    original_gibbs = gas_module._janaf_gibbs
    step_J_mol = 100.0

    def log_pressure_with_gas_gibbs_shift(shift_J_mol: float) -> float:
        def shifted_gibbs(T, row):
            value = original_gibbs(T, row)
            if str(row.get("Ref")) == "O-012":
                return value + shift_J_mol
            return value

        monkeypatch.setattr(gas_module, "_janaf_gibbs", shifted_gibbs)
        shifted = evaluate_gas(
            activities,
            temperature,
            1.0e-9,
            gas_datapack,
            gas_species=gas_name,
        )
        return math.log10(shifted[gas_name])

    finite_difference = (
        log_pressure_with_gas_gibbs_shift(step_J_mol)
        - log_pressure_with_gas_gibbs_shift(-step_J_mol)
    ) / (2.0 * step_J_mol)
    sigma_J_mol = sigma_kJ_mol * 1000.0
    assert uncertainty.terms[source_id] / sigma_J_mol == pytest.approx(
        finite_difference, abs=1.0e-10
    )
    assert finite_difference == pytest.approx(
        -1.0 / (R_J_MOL_K * temperature * math.log(10.0)), abs=1.0e-10
    )


def test_sio_janaf_formation_enthalpy_band_stays_systematic(gas_datapack) -> None:
    result = evaluate_gas(
        {"Na2O": 0.35, "SiO2": 0.52},
        1800.0,
        1.0e-9,
        gas_datapack,
        gas_species=("Na", "SiO"),
    )

    na_uncertainty = result.uncertainty["Na"]
    sio_uncertainty = result.uncertainty["SiO"]
    assert na_uncertainty is not None
    assert sio_uncertainty is not None
    assert not any(
        source == "janaf_o012_sio_formation_enthalpy"
        for _lo, _hi, source in na_uncertainty.systematic
    )
    sio_band = next(
        (lo, hi)
        for lo, hi, source in sio_uncertainty.systematic
        if source == "janaf_o012_sio_formation_enthalpy"
    )
    half_width = 8400.0 / (
        R_J_MOL_K * 1800.0 * math.log(10.0)
    )
    assert sio_band == pytest.approx((-half_width, half_width))
    assert "thermo_data" in sio_uncertainty.unquantified


def test_lunar_feed_gas_records_combine_caller_and_trace_terms(gas_datapack) -> None:
    lunar_feed = {
        "SiO2": 45.8,
        "TiO2": 1.54,
        "Al2O3": 13.9,
        "MgO": 9.26,
        "CaO": 11.3,
        "Na2O": 0.41,
        "K2O": 0.103,
        "Cr2O3": 0.36,
        "MnO": 0.206,
        "P2O5": 0.103,
        "FeO": 17.0,
    }
    temperature = 2000.0
    melt = evaluate(
        lunar_feed,
        temperature,
        basis_type="wt",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    activities = {
        name: float(melt.parent_activity[index])
        for index, name in enumerate(melt.parent_oxides)
    }
    result = evaluate_gas(
        activities,
        temperature,
        10.0 ** (_iw_log10_fO2_bar(temperature) - 2.0),
        gas_datapack,
        gas_species=("Na", "SiO"),
        composition_wt_pct=lunar_feed,
        sigma_log_fo2=0.1,
        sigma_T=10.0,
        allow_extrapolation=True,
    )

    for species, fO2_term in (("Na", 0.025), ("SiO", 0.05)):
        uncertainty = result.uncertainty[species]
        assert uncertainty is not None
        assert uncertainty.terms["caller_fo2"] == pytest.approx(fO2_term)
        assert "caller_temperature" in uncertainty.terms
        assert "activity_temperature_dependence" in uncertainty.unquantified
        trace_band = next(
            (lo, hi)
            for lo, hi, source in uncertainty.systematic
            if source == "trace_bias_estimate"
        )
        assert trace_band[0] == pytest.approx(-trace_band[1])
        assert trace_band[1] > 0.0
    assert any(
        source == "janaf_o012_sio_formation_enthalpy"
        for _lo, _hi, source in result.uncertainty["SiO"].systematic
    )


def test_zero_activity_and_missing_input_keep_distinct_branches(gas_datapack) -> None:
    zero = evaluate_gas(
        {"Na2O": 0.0}, 1800.0, 1.0e-9, gas_datapack, gas_species="Na"
    )
    assert zero["Na"] == 0.0
    assert zero.uncertainty["Na"] is None
    assert "activity Na2O is zero" in zero.uncertainty_reasons["Na"]

    missing = evaluate_gas({}, 1800.0, 1.0e-9, gas_datapack, gas_species="Na")
    assert "Na" not in missing
    assert "Na" in missing.omitted_channels
    assert "Na" not in missing.uncertainty


def test_uncertainty_keywords_enter_receipt_only_when_not_none(gas_datapack) -> None:
    args = ({"Na2O": 0.35}, 1800.0, 1.0e-9)
    omitted = evaluate_gas(*args, datapack=gas_datapack, gas_species="Na")
    explicit_none = evaluate_gas(
        *args, datapack=gas_datapack, gas_species="Na", sigma_log_fo2=None, sigma_T=None
    )
    quantified = evaluate_gas(
        *args, datapack=gas_datapack, gas_species="Na", sigma_log_fo2=0.1
    )

    assert omitted.receipt == explicit_none.receipt
    assert omitted.receipt != quantified.receipt


def test_trace_activity_estimate_names_unquantified_evidence() -> None:
    estimate = TraceActivityEstimate(
        "NiO",
        0.001,
        0.001,
        "published_gamma_x_assumption",
        gamma=0.7,
    )

    assert estimate.uncertainty is not None
    assert "gamma_evidence" in estimate.uncertainty.unquantified
    assert estimate.uncertainty.sigma_dex == 0.0


def test_uncertainty_record_keeps_systematics_out_of_sigma() -> None:
    record = uncertainty_record(
        {"source": 0.03},
        systematic=((-0.2, 0.2, "trace_bias"),),
        unquantified=("thermo_data",),
    )

    assert record.sigma_dex == pytest.approx(0.03)
    assert record.systematic == ((-0.2, 0.2, "trace_bias"),)


@pytest.mark.bit_exact
def test_sf04_point_values_match_pre_uncertainty_binary_results() -> None:
    # Each digest covers parent activity float.hex values plus Na and SiO
    # pressure float.hex values for this SF04-type input matrix.
    expected_sha256 = {
        (False, 1700.0): "1ac336b59068b8f825be6889dc32e2fe501507ed63f7bb161e27a6a540e66e26",
        (False, 2000.0): "cc787325dd55e9a16a5e1d8ba96aca59b3938235f71c5124a15f8c8ef7b88904",
        (False, 2400.0): "b2761ce15eee4344740a71c9d3881e7d5d757cd5ad51cfd484670f3246ebdd95",
        (True, 1700.0): "71cdb127eb659f68a80949e5dfa3e3d193c9e6d3477762b8778d138c9529a5fa",
        (True, 2000.0): "a9995bfea1cb401a832cef635f7122eb547d3ce725def9dcddf68ef23b165cec",
        (True, 2400.0): "d3392011ea92ee0844b4b23cc777d95193aceaa39e267f4bbfe181f3fcaf6178",
    }
    lunar_feed = {
        "SiO2": 45.8,
        "TiO2": 1.54,
        "Al2O3": 13.9,
        "MgO": 9.26,
        "CaO": 11.3,
        "Na2O": 0.41,
        "K2O": 0.103,
        "Cr2O3": 0.36,
        "MnO": 0.206,
        "P2O5": 0.103,
        "FeO": 17.0,
    }
    datapack = load_gas_datapack()

    for has_traces in (False, True):
        composition = dict(lunar_feed)
        if not has_traces:
            for oxide in ("Cr2O3", "MnO", "P2O5"):
                composition.pop(oxide)
        for temperature in (1700.0, 2000.0, 2400.0):
            melt = evaluate(
                composition,
                temperature,
                basis_type="wt",
                allow_extrapolation=True,
                allow_out_of_envelope=True,
            )
            activities = {
                name: float(melt.parent_activity[index])
                for index, name in enumerate(melt.parent_oxides)
            }
            fO2 = 10.0 ** (_iw_log10_fO2_bar(temperature) - 2.0)
            gas = evaluate_gas(
                activities,
                temperature,
                fO2,
                datapack,
                gas_species=("Na", "SiO"),
                composition_wt_pct=composition,
                allow_extrapolation=True,
            )
            values = [float(value).hex() for value in melt.parent_activity]
            values.extend((float(gas["Na"]).hex(), float(gas["SiO"]).hex()))
            actual = hashlib.sha256("\n".join(values).encode()).hexdigest()
            assert actual == expected_sha256[(has_traces, temperature)]


def test_lunar_mn_evidence_extrapolation_has_its_own_uncertainty_token() -> None:
    lunar_feed = {
        "SiO2": 45.8,
        "TiO2": 1.54,
        "Al2O3": 13.9,
        "MgO": 9.26,
        "CaO": 11.3,
        "Na2O": 0.41,
        "K2O": 0.103,
        "Cr2O3": 0.36,
        "MnO": 0.206,
        "P2O5": 0.103,
        "FeO": 17.0,
    }
    result = evaluate(lunar_feed, 2400.0, basis_type="wt")

    assert result.extrapolated
    records = [record for record in result.uncertainty.values() if record is not None]
    assert records
    assert all("temperature_extrapolation" not in record.unquantified for record in records)
    assert all(
        "mn_evidence_window_extrapolation" in record.unquantified
        for record in records
    )
