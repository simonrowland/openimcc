from __future__ import annotations

import math
import csv
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from openimcc._constants import R_J_MOL_K
from openimcc import diagnostics
from openimcc.cli import main
from openimcc.diagnostics import (
    _association_enthalpy, _fusion_enthalpy, implied_heat_capacity,
    load_calorimetry_dataset, load_mixing_enthalpy_dataset, mixing_enthalpy, run_cp_implied,
    run_mixing_enthalpy, score_against_calorimetry,
)
from openimcc.model import load_datapack


def _write_excess_candidate(
    tmp_path,
    *,
    basis="analytical_parent",
    components=None,
    W_H_J_mol=-60000.0,
    valid_composition=None,
    T_range_K=(300.0, 5000.0),
):
    source = Path(__file__).parents[1] / "src/openimcc/data/packs/imcc-sf04-d066-v5.json"
    data = json.loads(source.read_text(encoding="utf-8"))
    data["model_id"] = "IMCC-SF04-D066-EXCESS-CANDIDATE"
    components = components or (
        ("Na2O", "CaO") if basis == "analytical_parent"
        else ("CaO", "CaSiO3")
    )
    data["excess_gibbs"] = {
        "terms": [{
            "basis": basis,
            "components": list(components),
            "W_H_J_mol": W_H_J_mol,
            "W_S_J_mol_K": 0.0,
            "provenance": "synthetic diagnostic test coefficient",
            "calibration_role": "diagnostic regression",
            "valid_composition": valid_composition or {
                name: [0.0, 1.0] for name in components
            },
            "T_range_K": list(T_range_K),
            "fit_status": "empirical-fit",
        }]
    }
    path = tmp_path / "excess-candidate.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    return path


def _score_fixture(curve):
    comps = []
    rows = []
    for i, x in enumerate((0.0, 0.3, 0.7, 1.0)):
        name = f"c{i}"
        comps.append({"id": name, "x_coordinate": x, "measured_cp_J_mol_K": 100.0,
                      "pure_end_member": x == 1.0})
        for temp in (900.0, 1200.0):
            excess = 2.0 + 3.0 * x + (curve * x * (1.0 - x))
            rows.append({"dataset_id": name, "temperature_K": temp,
                         "cp_conf_J_mol_K": excess,
                         "cp_total_J_mol_K": 100.0 + excess})
    dataset = {"compositions": comps, "envelope": {"relative": 0.005},
               "temperature_independent": True, "temperature_interval_K": [900, 1200]}
    return rows, dataset


def test_linear_excess_is_absorbed_and_quadratic_is_detected():
    rows, dataset = _score_fixture(0.0)
    linear = score_against_calorimetry(rows, dataset)
    assert max(abs(row["residual_J_mol_K"]) for row in linear["curvature"]) < 1e-12
    assert max(row["max_deviation_J_mol_K"] for row in linear["temperature_flatness"]) == 0
    assert all(row["verdict"].startswith("(d)") for row in linear["pure_end_member_controls"])

    rows, dataset = _score_fixture(8.0)
    quadratic = score_against_calorimetry(rows, dataset)
    assert max(abs(row["residual_J_mol_K"]) for row in quadratic["curvature"]) > 0.1


def test_calorimetry_join_tolerates_normalized_composition_drift():
    pack = load_datapack()
    dataset = load_calorimetry_dataset()
    composition = dict(dataset["compositions"][0]["composition_mol"])
    composition["Na2O"] += 3.0e-12
    row = implied_heat_capacity(pack, composition, [900.0])[0]

    scored = score_against_calorimetry([row], dataset)

    assert [item["composition"] for item in scored["absolute_total"]] == [
        "Na2SiO3"
    ]


def test_one_association_finite_difference_matches_closed_form(monkeypatch):
    a, b = 0.3, 1200.0
    pack = SimpleNamespace(kernel_datapack=SimpleNamespace(B=np.asarray([b]), reactions=("AB",)))

    def fake_evaluate(composition, temperature, pack, **kwargs):
        k = 10.0 ** (a + b / temperature)
        z = math.sqrt(1.0 + k) - 1.0
        extent = z / (1.0 + z)
        return SimpleNamespace(
            complex_x=np.asarray([extent / (2.0 - extent)]),
            D=2.0 / (2.0 - extent), extrapolated=False,
            labels=SimpleNamespace(flags=(), notices=()),
        )

    monkeypatch.setattr(diagnostics, "evaluate", fake_evaluate)
    temp = 1400.0
    row = implied_heat_capacity(pack, {"SiO2": 1.0, "Na2O": 1.0}, [temp])[0]
    k = 10.0 ** (a + b / temp)
    root = math.sqrt(1.0 + k)
    z = root - 1.0
    dy_dk = 1.0 / (2.0 * root * (1.0 + z) ** 2)
    dk_dt = k * math.log(10.0) * (-b / temp**2)
    expected = (-diagnostics.R * math.log(10.0) * b) * 0.5 * dy_dk * dk_dt
    assert row["cp_conf_J_mol_K"] == pytest.approx(expected, rel=2e-7)
    assert row["step_check_delta_J_mol_K"] == pytest.approx(0.0, abs=3e-7)


def test_no_association_has_zero_configurational_cp(monkeypatch):
    pack = SimpleNamespace(kernel_datapack=SimpleNamespace(B=np.asarray([]), reactions=()))
    monkeypatch.setattr(diagnostics, "evaluate", lambda *a, **kw: SimpleNamespace(
        complex_x=np.asarray([]), D=1.0, extrapolated=False,
        labels=SimpleNamespace(flags=(), notices=())))
    row = implied_heat_capacity(pack, {"SiO2": 1.0}, [1200.0])[0]
    assert row["cp_conf_J_mol_K"] == pytest.approx(0.0, rel=1.0e-13, abs=0.0)
    assert row["cp_total_J_mol_K"] == row["cp_parent_J_mol_K"]


def test_step_size_converges_and_default_pack_regression():
    pack, rows, scores = run_cp_implied()
    assert max(abs(row["step_check_delta_J_mol_K"]) for row in rows) < 1e-5
    expected = {
        "Na2Si2O5": (1.242, 0.979, 0.662),
        "Na2SiO3": (-1.090, -0.901, -0.638),
    }
    for composition, values in expected.items():
        actual = [next(item["residual_J_mol_K"] for item in scores["curvature"]
                       if item["composition"] == composition and item["temperature_K"] == temp)
                  for temp in (1323.0, 1500.0, 1700.0)]
        assert actual == pytest.approx(values, abs=0.001)
    assert pack.model_id == "IMCC-SF04-D066"


def test_calorimetry_citation_gaps_are_not_dois():
    path = (
        Path(__file__).parents[1]
        / "src/openimcc/data/diagnostics/liquid-cp-calorimetry.json"
    )
    datasets = json.loads(path.read_text(encoding="utf-8"))["datasets"]
    sources = {
        dataset["source"]["authors"]: dataset["source"]
        for dataset in datasets
    }
    assert sources["Stebbins, Carmichael & Moret"]["doi"] is None
    assert sources["Stebbins, Carmichael & Moret"]["citation_gap"] == (
        "exact DOI and composition-matched liquid Cp values not verified"
    )
    assert sources["Lange & Navrotsky"]["doi"] is None
    assert sources["Lange & Navrotsky"]["citation_gap"] == "exact DOI not verified"


def test_pure_end_member_has_zero_curvature():
    rows, dataset = _score_fixture(0.0)
    scores = score_against_calorimetry(rows, dataset)
    pure = [row for row in scores["curvature"] if row["composition"] == "c3"]
    assert all(abs(row["residual_J_mol_K"]) < 1e-12 for row in pure)


def test_cli_csv_contains_flatness_and_evaluation_metadata(tmp_path):
    assert main(["diagnose", "cp-implied", "--out", str(tmp_path)]) == 0
    with (tmp_path / "cp-implied.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))

    assert rows
    assert all(row["temperature_flatness_verdict"].startswith("(c)") for row in rows)
    assert all(row["temperature_flatness_max_deviation_J_mol_K"] for row in rows)
    assert all(row["extrapolated"] in {"True", "False"}
               and row["paper_demonstrated_window"] in {"True", "False"}
               for row in rows)
    silica = next(row for row in rows
                  if row["dataset_id"] == "SiO2" and row["temperature_K"] == "1500.0")
    assert silica["pure_control_verdict"] == "(d) STANDARD-STATE OFFSET"
    assert silica["curvature_verdict"].startswith("(b)")
    sodium_1323 = next(row for row in rows
                       if row["dataset_id"] == "Na2Si2O5" and row["temperature_K"] == "1323.0")
    assert sodium_1323["extrapolated"] == "True"
    notices = json.loads(sodium_1323["notices"])
    assert any(notice.startswith("temperature-domain-extension:") for notice in notices)
    assert any(notice.startswith("low-temperature-uncertain-unscored:") for notice in notices)
    sodium_1700 = next(row for row in rows
                       if row["dataset_id"] == "Na2Si2O5" and row["temperature_K"] == "1700.0")
    assert sodium_1700["extrapolated"] == "False"
    assert sodium_1700["paper_demonstrated_window"] == "True"


def test_crystal_closure_units_controls_and_default_regression():
    from openimcc.diagnostics import crystal_closure, load_crystal_dataset
    from openimcc.model import load_datapack

    pack = load_datapack()
    rows, details = crystal_closure(pack)
    by_phase = {row["phase"]: row for row in rows}
    for row in rows:
        tm = row["melting_point_K"]
        assert row["SI_at_melting_point"] == pytest.approx(
            row["residual_at_melting_point_kJ_mol"] * 1000
            / (R_J_MOL_K * tm * math.log(10)), abs=1e-12,
        )
        assert row["delta_log10_vapor_product_at_melting_point"] == pytest.approx(
            row["SI_at_melting_point"], abs=1e-12,
        )
        node = row["in_range_node"]
        assert node["SI"] == pytest.approx(
            node["residual_kJ_mol"] * 1000 / (R_J_MOL_K * node["temperature_K"] * math.log(10)),
            abs=1e-12,
        )
        assert node["delta_log10_vapor_product"] == pytest.approx(node["SI"], abs=1e-12)
    assert by_phase["forsterite"]["root_K"] == pytest.approx(1801.243032043029)
    for phase in ("forsterite", "anorthite", "diopside", "pseudowollastonite",
                   "spinel", "akermanite", "gehlenite"):
        assert "independent_deltaG_fusion_kJ_mol" in by_phase[phase]["in_range_node"]
        assert "closure_miss_kJ_mol" in by_phase[phase]["in_range_node"]
        assert by_phase[phase]["in_range_node"]["independent_fusion_method"] == "linear-enthalpy"
    assert by_phase["forsterite"]["SI_positive_below_root"] is True
    assert by_phase["anorthite"]["in_range_node"]["residual_kJ_mol"] == pytest.approx(-11.61040160743805, abs=0.001)
    assert all(control["activity"] == pytest.approx(1.0) for control in details["pure_oxide_controls"])
    assert all(control["SI"] == pytest.approx(0.0, abs=1e-12)
               for control in details["pure_oxide_controls"])
    eutectic = details["An42Di58_1547K"]
    assert eutectic["anorthite"]["SI"] == pytest.approx(-0.1771211806455506, abs=0.001)
    assert eutectic["diopside"]["SI"] == pytest.approx(-0.715367037357284, abs=0.001)
    assert details["condensate_table_digest"]
    data = load_crystal_dataset()
    parameters = {phase["id"]: phase["berman_parameters"]
                  for phase in data["phases"] if phase.get("berman_parameters") is not None}
    for phase_parameters in parameters.values():
        assert phase_parameters["HfPrTr_J_mol"] != 0
        assert phase_parameters["SPrTr_J_mol_K"] != 0
        assert phase_parameters["k0"] != 0
    assert parameters["pseudowollastonite"]["HfPrTr_J_mol"] == -1627427.0
    assert parameters["pseudowollastonite"]["k0"] == 141.16
    differences = [p["rh_crosscheck"]["crystal_to_oxide_leg_difference_kJ_mol"]
                   for p in data["phases"] if p["rh_crosscheck"].get("crystal_to_oxide_leg_difference_kJ_mol") is not None]
    assert differences == pytest.approx([0.621, -0.675, -0.45], abs=0.01)


def test_crystal_closure_labels_pack_cited_fusion_anchors():
    from openimcc.diagnostics import crystal_closure
    from openimcc.model import load_datapack

    pack_path = Path(__file__).resolve().parents[1] / (
        "src/openimcc/data/packs/imcc-sf04-d066-v5.json"
    )
    pack = load_datapack(pack_path)
    rows, _details = crystal_closure(pack)
    in_sample_phases = {
        row["phase"] for row in rows if row["fusion_anchor_used_in_fit"]
    }
    assert in_sample_phases == {
        "forsterite",
        "spinel",
        "pseudowollastonite",
        "anorthite",
        "akermanite",
    }


def test_closure_miss_uses_independent_fusion_target():
    phase = {"independent_fusion": {"enthalpy_kJ_mol": 142.0,
                                    "melting_temperature_K": 2174.0,
                                    "method": "linear-enthalpy",
                                    "flag": "linear ΔCp approximation"}}
    tm = diagnostics._closure_miss(4.2, 2174.0, phase)
    assert tm["independent_deltaG_fusion_kJ_mol"] == pytest.approx(0.0, rel=1e-6, abs=0)
    assert tm["closure_miss_kJ_mol"] == pytest.approx(4.2)
    t = 1800.0
    fusion = 142.0 * (1.0 - t / 2174.0)
    below = diagnostics._closure_miss(fusion, t, phase)
    assert below["independent_deltaG_fusion_kJ_mol"] == pytest.approx(fusion)
    assert below["closure_miss_kJ_mol"] == pytest.approx(0.0, abs=1e-12)
    assert below["closure_miss_vapor_product"] == pytest.approx(0.0, abs=1e-12)
    assert fusion > 0.0


def test_crystal_fusion_function_refuses_out_of_source_range():
    from openimcc.diagnostics import _interpolate_crystal_fusion_nodes, load_crystal_dataset

    phase = {"id": "test", "fusion_gibbs_nodes_kJ_mol": {"1500": 10, "1800": 4}}
    assert _interpolate_crystal_fusion_nodes(phase, 1650) == pytest.approx(7)
    with pytest.raises(ValueError, match="no source node"):
        _interpolate_crystal_fusion_nodes(phase, 1800.1)
    for sourced_phase in load_crystal_dataset()["phases"]:
        upper = max(map(float, sourced_phase["fusion_gibbs_nodes_kJ_mol"]))
        _interpolate_crystal_fusion_nodes(sourced_phase, upper)
        with pytest.raises(ValueError, match="no source node"):
            _interpolate_crystal_fusion_nodes(sourced_phase, upper + 0.01)


def test_public_saturation_and_liquidus_api():
    from openimcc import (
        CrystalNotice, CrystalStatus, liquid_only_notice, liquidus_bracket,
        saturation_indices,
    )
    from openimcc.model import load_datapack

    pack = load_datapack()
    rows = saturation_indices({"SiO2": 100.0}, 1500.0, pack)
    silica = next(row for row in rows if row.phase == "quartz_beta")
    assert silica.status is CrystalStatus.AVAILABLE
    assert silica.parent_stoichiometry == {"SiO2": 1}
    assert silica.source
    assert silica.notices == ()
    assert isinstance(CrystalNotice("test", {}, pack.model_id), CrystalNotice)
    unavailable = next(row for row in saturation_indices(
        {"SiO2": 100.0}, 1200.0, pack
    ) if row.phase == "anorthite")
    assert unavailable.status is CrystalStatus.OUT_OF_RANGE
    assert unavailable.SI is None
    result = liquidus_bracket({"SiO2": 100.0}, 1323.0, 2000.0, pack)
    assert result.status is CrystalStatus.AVAILABLE
    assert result.controlling_phase == "cristobalite_beta"
    assert result.notices == ()
    assert liquid_only_notice(result.liquidus_K - 1.0, result) is not None
    assert liquid_only_notice(result.liquidus_K + 1.0, result) is None


def test_anorthite_and_forsterite_liquidus_misses_are_reported():
    from openimcc import CrystalStatus, liquidus_bracket
    from openimcc.model import load_datapack

    pack = load_datapack()
    anorthite = liquidus_bracket(
        {"CaO": 20.15, "Al2O3": 36.65, "SiO2": 43.20}, 1323.0, 1900.0, pack
    )
    forsterite = liquidus_bracket(
        {"MgO": 57.30, "SiO2": 42.70}, 1323.0, 2100.0, pack
    )
    assert anorthite.liquidus_K == pytest.approx(1697.861828768401, abs=1e-6)
    assert anorthite.controlling_phase == "anorthite"
    assert forsterite.status is CrystalStatus.AVAILABLE
    assert forsterite.liquidus_K == pytest.approx(1801.2429445947428, abs=1e-6)


def test_cleaned_feed_liquidus_regression_and_dropped_parent_notices():
    from openimcc import CrystalStatus, liquidus_bracket

    feeds = {
        "lunar_low_ti": {
            "SiO2": 45.76, "TiO2": 1.54, "Al2O3": 13.88, "FeO": 16.97,
            "MgO": 9.26, "CaO": 11.31, "Na2O": 0.41, "K2O": 0.10,
            "Cr2O3": 0.36, "MnO": 0.21, "P2O5": 0.10,
        },
        "mars_basalt": {
            "SiO2": 47.16, "TiO2": 1.04, "Al2O3": 10.88, "FeO": 18.66,
            "MgO": 9.24, "CaO": 7.85, "Na2O": 3.77, "K2O": 0.52,
            "P2O5": 0.88,
        },
        "ci": {
            "SiO2": 41.70, "Al2O3": 2.90, "FeO": 20.65, "MgO": 28.32,
            "CaO": 3.33, "Na2O": 0.80, "NiO": 2.32,
        },
    }
    results = {name: liquidus_bracket(values, 1323.0, 2100.0)
               for name, values in feeds.items()}
    assert results["lunar_low_ti"].status is CrystalStatus.NO_SUPPORTED_CROSSING
    assert results["lunar_low_ti"].liquidus_K is None
    assert results["mars_basalt"].status is CrystalStatus.NO_SUPPORTED_CROSSING
    assert results["mars_basalt"].liquidus_K is None
    # Recomputed after the Fe/Ti nodes were rebuilt on the JANAF elemental
    # reference chain; the CI feed remains supported.
    assert results["ci"].status is CrystalStatus.AVAILABLE
    assert results["ci"].liquidus_K == pytest.approx(1542.9466545748278, abs=1e-6)
    assert results["ci"].controlling_phase == "forsterite"
    dropped = results["lunar_low_ti"].notices[0]
    assert dropped.code == "crystal_si_dropped_parents"
    assert dropped.dropped_oxides_wt_percent == pytest.approx(
        {"Cr2O3": 0.36036036, "MnO": 0.21021021, "P2O5": 0.10010010})
    assert results["mars_basalt"].notices[0].dropped_oxides_wt_percent == {
        "P2O5": 0.88,
    }
    ci_dropped = results["ci"].notices[0]
    assert ci_dropped.dropped_oxides_wt_percent == pytest.approx({"NiO": 2.31953609})
    assert ci_dropped.pack_used.startswith("IMCC-SF04-D066@")


def test_p2o5_crystal_results_require_an_explicit_extension_pack():
    from openimcc import CrystalStatus, liquidus_bracket, saturation_indices
    from openimcc.model import load_datapack

    basalt = {
        "SiO2": 51.85068, "MgO": 4.78527, "FeO": 13.77307,
        "CaO": 9.02862, "Al2O3": 14.80572, "TiO2": 1.73824,
        "Na2O": 3.23108, "K2O": 0.78732, "P2O5": 0.3,
    }
    extension = load_datapack(
        "src/openimcc/data/packs/imcc-sf04-d066-ext-v1.json"
    )

    default_liquidus = liquidus_bracket(basalt, 1323.0, 2100.0)
    assert default_liquidus.status is CrystalStatus.NO_SUPPORTED_CROSSING
    assert default_liquidus.controlling_phase is None
    assert default_liquidus.liquidus_K is None
    # The dropped-parent notice normalizes 0.3 wt% against the full 100.3 wt% feed.
    assert default_liquidus.notices[0].dropped_oxides_wt_percent == pytest.approx(
        {"P2O5": 100.0 * 0.3 / 100.3}
    )

    default_saturation = saturation_indices(basalt, 1800.0)
    default_anorthite = next(
        row for row in default_saturation if row.phase == "anorthite"
    )
    assert default_anorthite.SI == pytest.approx(-1.2909159276984754)
    assert default_anorthite.notices[0].dropped_oxides_wt_percent == pytest.approx(
        {"P2O5": 100.0 * 0.3 / 100.3}
    )

    explicit_liquidus = liquidus_bracket(basalt, 1323.0, 2100.0, extension)
    assert explicit_liquidus.status is CrystalStatus.NO_SUPPORTED_CROSSING
    assert explicit_liquidus.notices == ()
    explicit_saturation = saturation_indices(basalt, 1800.0, extension)
    explicit_anorthite = next(
        row for row in explicit_saturation if row.phase == "anorthite"
    )
    assert explicit_anorthite.SI == pytest.approx(-1.2404346626561722)
    assert explicit_anorthite.notices == ()


def test_fe_ti_fusion_nodes_use_an_absolute_g_hess_cycle(packaged_gas_pack):
    from openimcc.diagnostics import load_crystal_dataset
    from openimcc.gas import species_thermo

    dataset = load_crystal_dataset()
    gas_pack = packaged_gas_pack
    elements = dataset["element_reference_g_app_nodes_kJ_mol"]
    printed_crystal_nodes = {
        "fayalite": {"1300": -1056.8, "1400": -1025.2},
        "hercynite": {"1300": -1460.1, "1400": -1421.6},
        "ilmenite": {"1300": -908.5, "1400": -884.2,
                     "1500": -860.2, "1600": -836.3},
        "ulvospinel": {"1300": -1096.9, "1400": -1067.2,
                       "1500": -1037.9, "1600": -1009.0,
                       "1700": -980.6, "1800": -952.5},
        "perovskite": {"1500": -1239.4, "1600": -1211.8,
                       "1700": -1184.1, "1800": -1154.3},
    }
    phases = {row["id"]: row for row in dataset["phases"]}
    for phase_id, crystal_nodes in printed_crystal_nodes.items():
        phase = phases[phase_id]
        assert phase["source_crystal_gibbs_nodes_kJ_mol"] == crystal_nodes
        assert phase["solid_solution_bound"] is (phase_id != "perovskite")
        assert phase["source"]["table_page"]
        assert set(phase["source_crystal_enthalpy_increment_nodes_kJ_mol"]) == set(
            phase["source_crystal_entropy_nodes_J_mol_K"]
        ) == set(crystal_nodes)
        for t_text in crystal_nodes:
            temp = float(t_text)
            crystal_absolute_g = (
                phase["formation_enthalpy_298_kJ_mol"]
                + phase["source_crystal_enthalpy_increment_nodes_kJ_mol"][t_text]
                - temp * phase["source_crystal_entropy_nodes_J_mol_K"][t_text] / 1000
            )
            parent_absolute_g = math.fsum(
                amount * species_thermo(oxide, "l", temp, gas_pack).G_J_mol / 1000
                for oxide, amount in phase["oxide_stoichiometry"].items()
            )
            fusion_g = parent_absolute_g - crystal_absolute_g
            assert phase["fusion_gibbs_nodes_kJ_mol"][t_text] == pytest.approx(
                fusion_g, abs=1e-9
            )

    # The same conversion on SiO2(l) agrees with the printed JANAF liquid
    # formation value at 1400 K (p. 1754) within the packaged fit residual.
    temp = 1400.0
    silica = species_thermo("SiO2", "l", temp, gas_pack).G_J_mol / 1000
    silica_formation_g = silica - elements["Si"]["1400"] - elements["O2"]["1400"]
    silica_janaf_printed_g = -659.670
    assert silica_formation_g == pytest.approx(-659.378, abs=0.001)
    assert silica_formation_g - silica_janaf_printed_g == pytest.approx(0.292, abs=0.001)

    # Just below congruent SiO2 melting (JANAF, 1996 K), the liquid-minus-
    # crystal Gibbs difference is small and positive on the packaged standard.
    near_melt = 1995.9
    silica_crystal = species_thermo("SiO2", "cr", near_melt, gas_pack).G_J_mol
    silica_liquid = species_thermo("SiO2", "l", near_melt, gas_pack).G_J_mol
    fusion_near_melt = silica_liquid - silica_crystal
    assert 0 < fusion_near_melt < 5000


def test_unsupported_only_composition_returns_typed_notice_instead_of_refusal():
    from openimcc import CrystalStatus, liquidus_bracket, saturation_indices

    result = liquidus_bracket({"NiO": 2.32}, 1323.0, 2100.0)
    assert result.status is CrystalStatus.NO_SUPPORTED_CROSSING
    assert result.notices[0].dropped_oxides_wt_percent == pytest.approx(
        {"NiO": 100.0}, rel=1.0e-13, abs=0.0
    )
    rows = saturation_indices({"NiO": 2.32}, 1500.0)
    assert all(row.status is CrystalStatus.NO_SUPPORTED_COMPOSITION for row in rows)
    assert all(row.notices == result.notices for row in rows)


def test_crystal_closure_cli_writes_pack_and_condensate_identities(tmp_path):
    from openimcc.model import load_datapack

    assert main(["diagnose", "crystal-closure", "--out", str(tmp_path)]) == 0
    with (tmp_path / "crystal-closure.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 14
    assert "delta_log10_vapor_product_at_melting_point" in rows[0]
    assert "fusion_anchor_used_in_fit" in rows[0]
    assert "closure_miss_kJ_mol" in rows[0]
    assert "closure_miss_vapor_product" in rows[0]
    forsterite = next(row for row in rows if row["phase"] == "forsterite")
    assert forsterite["independent_fusion_method"] == "linear-enthalpy"
    gehlenite = next(row for row in rows if row["phase"] == "gehlenite")
    assert float(gehlenite["melting_point_K"]) == 1823.0
    assert float(gehlenite["independent_deltaG_fusion_kJ_mol"]) == pytest.approx(
        3.6951, abs=0.0001
    )
    assert float(gehlenite["closure_miss_kJ_mol"]) == pytest.approx(
        float(gehlenite["residual_at_melting_point_kJ_mol"]) - 3.6951
    )
    receipt = (tmp_path / "crystal-closure.md").read_text(encoding="utf-8")
    pack = load_datapack()
    assert pack.model_id in receipt
    assert pack.binding_digest in receipt
    assert "Condensate table digest:" in receipt


def test_crystal_outputs_carry_candidate_and_calibration_notices(tmp_path):
    from openimcc.diagnostics import crystal_closure, liquidus_bracket, saturation_indices
    from openimcc.model import load_datapack

    candidate_path = _write_excess_candidate(
        tmp_path,
        valid_composition={"Na2O": [0.0, 0.01], "CaO": [0.0, 0.01]},
        T_range_K=(2000.0, 2100.0),
    )
    candidate = load_datapack(candidate_path)
    composition = {"Na2O": 20.0, "CaO": 20.0, "MgO": 20.0, "SiO2": 40.0}

    saturation = saturation_indices(composition, 1800.0, candidate)
    forsterite = next(row for row in saturation if row.phase == "forsterite")
    assert any("Na2O–CaO" in notice and "empirical-fit" in notice
               for notice in forsterite.evaluation_notices)
    assert any(notice.startswith("excess-gibbs-calibration-range:")
               for notice in forsterite.evaluation_notices)

    bracket = liquidus_bracket(composition, 1323.0, 1800.0, candidate)
    assert any("Na2O–CaO" in notice for notice in bracket.evaluation_notices)
    assert any(notice.startswith("excess-gibbs-calibration-range:")
               for notice in bracket.evaluation_notices)

    closure_rows, details = crystal_closure(candidate)
    assert any(row["evaluation_notices"] for row in closure_rows)
    assert any(control["evaluation_notices"] for control in details["pure_oxide_controls"])

    output = tmp_path / "crystal-candidate"
    assert main([
        "diagnose", "crystal-closure", "--pack", str(candidate_path),
        "--out", str(output),
    ]) == 0
    with (output / "crystal-closure.csv").open(encoding="utf-8", newline="") as stream:
        csv_rows = list(csv.DictReader(stream))
    assert "evaluation_notices" in csv_rows[0]
    exported = json.loads(next(row for row in csv_rows if row["phase"] == "forsterite")["evaluation_notices"])
    assert any(notice.startswith("excess-gibbs-calibration-range:") for notice in exported)


def test_species_pair_notices_reach_crystal_dissolution_and_cli_outputs(
    tmp_path, monkeypatch
):
    from openimcc.diagnostics import (
        crystal_closure, liquidus_bracket, run_mixing_enthalpy, saturation_indices,
    )
    from openimcc.model import load_datapack

    candidate_path = _write_excess_candidate(
        tmp_path,
        basis="species_pair",
        components=("CaO", "CaSiO3"),
        W_H_J_mol=1_000.0,
        T_range_K=(2000.0, 2100.0),
    )
    candidate = load_datapack(candidate_path)
    composition = {"CaO": 1.0, "MgO": 1.0, "SiO2": 2.0}
    pair_notice = "CaO–CaSiO3 (species_pair; empirical-fit)"

    saturation = saturation_indices(composition, 1800.0, candidate)
    forsterite = next(row for row in saturation if row.phase == "forsterite")
    assert any(pair_notice in notice for notice in forsterite.evaluation_notices)
    bracket = liquidus_bracket(composition, 1323.0, 1800.0, candidate)
    assert any(pair_notice in notice for notice in bracket.evaluation_notices)
    closure_rows, _details = crystal_closure(candidate)
    assert any(
        any(pair_notice in notice for notice in row["evaluation_notices"])
        for row in closure_rows
    )

    crystal_output = tmp_path / "species-pair-crystal"
    assert main([
        "diagnose", "crystal-closure", "--pack", str(candidate_path),
        "--out", str(crystal_output),
    ]) == 0
    with (crystal_output / "crystal-closure.csv").open(
        encoding="utf-8", newline=""
    ) as stream:
        crystal_rows = list(csv.DictReader(stream))
    crystal_notices = json.loads(
        next(row for row in crystal_rows if row["phase"] == "forsterite")[
            "evaluation_notices"
        ]
    )
    assert any(pair_notice in notice for notice in crystal_notices)

    dataset = {
        "id": "species-pair-dissolution",
        "type": "oxide-dissolution-partial-enthalpy",
        "composition_mol_fraction": composition,
        "temperature_K": 1800.0,
        "fusion_nodes_kJ_mol": {
            oxide: [[1700.0, 0.0], [1900.0, 0.0]] for oxide in composition
        },
        "observations": [{
            "id": "CaO",
            "measured_solution_kJ_mol_oxide": 0.0,
            "uncertainty_kJ_mol_oxide": 1.0,
        }],
    }
    monkeypatch.setattr(
        diagnostics, "load_mixing_enthalpy_dataset", lambda: {"datasets": [dataset]}
    )
    _pack, rows = run_mixing_enthalpy(candidate_path)
    assert any(pair_notice in notice for notice in rows[0]["notices"])
    assert any(
        notice.startswith("excess-gibbs-calibration-range:")
        for notice in rows[0]["notices"]
    )
    dissolution_output = tmp_path / "species-pair-dissolution"
    assert main([
        "diagnose", "mixing-enthalpy", "--pack", str(candidate_path),
        "--out", str(dissolution_output),
    ]) == 0
    with (dissolution_output / "mixing-enthalpy.csv").open(
        encoding="utf-8", newline=""
    ) as stream:
        dissolution_rows = list(csv.DictReader(stream))
    dissolution_notices = json.loads(dissolution_rows[0]["notices"])
    assert any(pair_notice in notice for notice in dissolution_notices)


def test_mixing_enthalpy_reaction_enthalpy_basis_and_scaling():
    from openimcc.model import load_datapack

    pack = load_datapack()
    composition = {"CaO": 1.0, "MgO": 1.0, "SiO2": 2.0}
    row = _association_enthalpy(pack, composition, 1800.0)
    expected = -diagnostics.R * math.log(10.0) * pack.kernel_datapack.B / 1000.0
    assert [item["delta_rH_kJ_per_mol_complex"] for item in row["breakdown"]] == pytest.approx(expected)
    assert row["breakdown"][0]["extent_mol_per_mol_parent"] == pytest.approx(
        row["evaluation"].complex_x[0] / row["evaluation"].D
    )
    scaled = _association_enthalpy(pack, {key: 7.0 * value for key, value in composition.items()}, 1800.0)
    assert scaled["total_kJ"] == pytest.approx(7.0 * row["total_kJ"], rel=2e-10)
    assert scaled["per_parent_mol_kJ"] == pytest.approx(row["per_parent_mol_kJ"], rel=2e-10)


def test_mixing_enthalpy_pure_endpoint_and_additive_standard_cancellation():
    from openimcc.model import load_datapack

    pack = load_datapack()
    composition = {"CaO": 1.0, "MgO": 1.0, "SiO2": 2.0}
    endmembers = {"Di": composition}
    kwargs = {"endmembers": endmembers, "endmember_fractions": {"Di": 1.0}}
    pure = mixing_enthalpy(pack, composition, 1800.0, **kwargs)
    assert pure["excess_enthalpy_kJ"] == pytest.approx(0.0, abs=1e-12)
    mixed_composition = {"CaO": 1.0, "MgO": 0.6, "Al2O3": 0.4, "SiO2": 2.0}
    baseline = mixing_enthalpy(pack, mixed_composition, 1800.0, endmembers={
        "An": {"CaO": 1, "Al2O3": 1, "SiO2": 2},
        "Di": {"CaO": 1, "MgO": 1, "SiO2": 2},
    }, endmember_fractions={"An": 0.4, "Di": 0.6})
    shifted = mixing_enthalpy(pack, mixed_composition, 1800.0, endmembers={
        "An": {"CaO": 1, "Al2O3": 1, "SiO2": 2},
        "Di": {"CaO": 1, "MgO": 1, "SiO2": 2},
    }, endmember_fractions={"An": 0.4, "Di": 0.6},
        oxide_standard_enthalpies_kJ_mol={"CaO": 12, "MgO": -3, "Al2O3": 8, "SiO2": 1.5})
    assert shifted["excess_enthalpy_kJ"] == pytest.approx(baseline["excess_enthalpy_kJ"], abs=1e-12)
    scaled = mixing_enthalpy(pack, {key: 5.0 * value for key, value in mixed_composition.items()},
                             1800.0, endmembers={
                                 "An": {"CaO": 1, "Al2O3": 1, "SiO2": 2},
                                 "Di": {"CaO": 1, "MgO": 1, "SiO2": 2},
                             }, endmember_fractions={"An": 0.4, "Di": 0.6})
    assert scaled["excess_enthalpy_kJ"] == pytest.approx(5.0 * baseline["excess_enthalpy_kJ"], rel=2e-10)


def test_excess_interaction_enthalpy_in_mixing_endpoints_and_dissolution(
    tmp_path, monkeypatch
):
    from openimcc.model import load_datapack

    candidate_path = _write_excess_candidate(
        tmp_path,
        valid_composition={"Na2O": [0.0, 0.1], "CaO": [0.0, 0.1]},
        T_range_K=(300.0, 1000.0),
    )
    candidate = load_datapack(candidate_path)
    ideal = load_datapack(
        Path(__file__).parents[1] / "src/openimcc/data/packs/imcc-sf04-d066-v5.json"
    )

    composition = {"Na2O": 1.0, "CaO": 1.0, "SiO2": 2.0}
    endmembers = {
        "Na2SiO3": {"Na2O": 1.0, "SiO2": 1.0},
        "CaSiO3": {"CaO": 1.0, "SiO2": 1.0},
    }
    fractions = {"Na2SiO3": 0.5, "CaSiO3": 0.5}
    ideal_mix = mixing_enthalpy(
        ideal, composition, 1800.0,
        endmembers=endmembers, endmember_fractions=fractions,
    )
    candidate_mix = mixing_enthalpy(
        candidate, composition, 1800.0,
        endmembers=endmembers, endmember_fractions=fractions,
    )
    assert candidate_mix["excess_enthalpy_kJ"] - ideal_mix["excess_enthalpy_kJ"] == pytest.approx(-15.0)
    assert candidate_mix["total_enthalpy_kJ"] - candidate_mix["association_enthalpy_kJ"] == pytest.approx(-15.0)
    for endpoint in candidate_mix["endmember_endpoints"].values():
        assert endpoint["excess_interaction_enthalpy_kJ_per_formula"] == pytest.approx(
            0.0, rel=1.0e-13, abs=0.0
        )
        assert endpoint["total_enthalpy_kJ_per_formula"] == pytest.approx(
            endpoint["association_enthalpy_kJ_per_formula"]
        )

    scaled = mixing_enthalpy(
        candidate,
        {oxide: 2.0 * amount for oxide, amount in composition.items()},
        1800.0,
        endmembers=endmembers,
        endmember_fractions=fractions,
    )
    assert scaled["excess_enthalpy_kJ"] == pytest.approx(
        2.0 * candidate_mix["excess_enthalpy_kJ"]
    )
    assert scaled["excess_interaction_enthalpy_kJ"] == pytest.approx(
        2.0 * candidate_mix["excess_interaction_enthalpy_kJ"]
    )

    dataset = {
        "id": "synthetic-dissolution",
        "type": "oxide-dissolution-partial-enthalpy",
        "composition_mol_fraction": composition,
        "temperature_K": 1800.0,
        "fusion_nodes_kJ_mol": {
            oxide: [[1700.0, 0.0], [1900.0, 0.0]] for oxide in composition
        },
        "observations": [{
            "id": "CaO",
            "measured_solution_kJ_mol_oxide": 0.0,
            "uncertainty_kJ_mol_oxide": 1.0,
        }],
    }
    monkeypatch.setattr(
        diagnostics, "load_mixing_enthalpy_dataset", lambda: {"datasets": [dataset]}
    )
    _pack, dissolution_rows = run_mixing_enthalpy(candidate_path)
    dissolution = dissolution_rows[0]
    assert dissolution["model_mixing_partial_kJ_mol"] == pytest.approx(
        dissolution["association_mixing_partial_kJ_mol"]
        + dissolution["excess_interaction_mixing_partial_kJ_mol"]
    )
    assert dissolution["excess_interaction_mixing_partial_kJ_mol"] != 0.0
    assert any("Na2O–CaO" in notice and "empirical-fit" in notice
               for notice in dissolution["notices"])
    assert any(notice.startswith("excess-gibbs-calibration-range:")
               for notice in dissolution["notices"])

    output = tmp_path / "mixing-candidate"
    assert main([
        "diagnose", "mixing-enthalpy", "--pack", str(candidate_path),
        "--out", str(output),
    ]) == 0
    with (output / "mixing-enthalpy.csv").open(encoding="utf-8", newline="") as stream:
        csv_rows = list(csv.DictReader(stream))
    assert "notices" in csv_rows[0]
    exported_notices = json.loads(csv_rows[0]["notices"])
    assert any("Na2O–CaO" in notice for notice in exported_notices)
    assert any(notice.startswith("excess-gibbs-calibration-range:")
               for notice in exported_notices)
    receipt = (output / "mixing-enthalpy.md").read_text(encoding="utf-8")
    assert "Total enthalpies" in receipt
    assert "excess-interaction contributions" in receipt


def test_mixing_enthalpy_dissolution_conversion_and_pinned_residuals():
    dataset = load_mixing_enthalpy_dataset()["datasets"][1]
    assert _fusion_enthalpy(dataset, "CaO", 1723.15) == pytest.approx(77.754)
    pack, rows = run_mixing_enthalpy()
    cmas = next(row for row in rows if row["observation_id"] == "CaO")
    assert cmas["measured_mixing_partial_kJ_mol"] == pytest.approx(-4.3 - 77.754, abs=1e-9)
    assert cmas["residual_kJ_mol"] == pytest.approx(11.37462573569141, abs=0.002)
    expected = {
        "An43.5Di49Fo7.5": -1.0276330191214926,
        "An42Di58": 0.8704373418595877,
        "Di58Ak42-Ak133.1": -2.664966747367822,
        "Di58Ak42-Ak139.8": -0.16496674736782202,
        "An46Ak54-Ak133.1": -1.0698849929156777,
        "An46Ak54-Ak139.8": 2.530115007084323,
        "Di84Qt16": -2.7955092781310498,
        "CaO": 11.37462573569141,
        "SiO2": -3.168378061873991,
        "Al2O3": -40.138550961299906,
        "MgO": -59.41107444573093,
    }
    actual = {row["observation_id"]: row["residual_kJ_mol"] for row in rows}
    assert actual == pytest.approx(expected, abs=0.002)
    assert pack.model_id == "IMCC-SF04-D066"


def test_mixing_enthalpy_cli_receipt_and_csv(tmp_path):
    assert main(["diagnose", "mixing-enthalpy", "--out", str(tmp_path)]) == 0
    with (tmp_path / "mixing-enthalpy.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 11
    _, expected_rows = run_mixing_enthalpy()
    expected_standardized = {
        row["observation_id"]: row["standardized_residual"]
        for row in expected_rows
    }
    actual_standardized = {
        row["observation_id"]: float(row["standardized_residual"])
        for row in rows
    }
    assert actual_standardized == pytest.approx(expected_standardized)
    receipt = (tmp_path / "mixing-enthalpy.md").read_text(encoding="utf-8")
    assert "IMCC-SF04-D066" in receipt
    assert "Binding digest:" in receipt
