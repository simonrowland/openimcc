"""Tests for generator-side liquid Gibbs constructions from crystal tables."""

from __future__ import annotations

import json
import math
import re
from functools import lru_cache
from pathlib import Path

import pytest

from openimcc._constants import R_PUBLISHED_GAS_J_MOL_K as R_J_MOL_K
from openimcc.gas import _lamor_gibbs
from tools.build_gas_tables import (
    _janaf_text_source_rows,
    _load_record,
    _recover_thermal_transition_rows,
)
from tools.liquid_from_solid import _crystal_rows, _crystal_state, liquid_from_solid


ROOT = Path(__file__).resolve().parents[1]
JANAF = ROOT / "data-src" / "janaf"
INPUTS_PATH = ROOT / "data-src" / "liquid-from-solid-inputs.json"
INPUTS = json.loads(INPUTS_PATH.read_text(encoding="utf-8"))
CRYSTALS_PATH = ROOT / "data-src" / "crystal-thermochemistry.json"
CRYSTALS = json.loads(CRYSTALS_PATH.read_text(encoding="utf-8"))["tables"]
@lru_cache(maxsize=None)
def _source_rows(table_id: str) -> dict[float, dict[str, float]]:
    record_path = JANAF / f"{table_id}.yaml"
    if not record_path.exists():
        return _janaf_text_source_rows(JANAF, table_id)
    record = _load_record(record_path)
    fields = (
        "temperature",
        "heat_capacity",
        "entropy",
        "enthalpy_increment",
        "formation_enthalpy",
    )
    rows = {}
    for source in record["table"]["values"]:
        row = {}
        for field in fields:
            cell = source.get(field)
            value = cell.get("value") if isinstance(cell, dict) else cell
            if value is not None:
                row[field] = float(value)
        if "temperature" in row:
            rows[row["temperature"]] = row
    for ambiguity in record["table"].get("parse_ambiguities", []):
        raw_line = ambiguity.get("raw_line", "")
        if "<-->" not in raw_line:
            continue
        cells = raw_line.split("\t")
        try:
            temperature, cp, entropy, _, enthalpy = map(float, cells[:5])
        except ValueError:
            continue
        rows[temperature] = {
            "temperature": temperature,
            "heat_capacity": cp,
            "entropy": entropy,
            "enthalpy_increment": enthalpy,
        }
    return rows


def _crystal_table(row: dict):
    table_id = row["crystal_table_id"]
    if table_id in CRYSTALS:
        return CRYSTALS[table_id]
    return _load_record(JANAF / f"{table_id}.yaml")


def _validation_construction(
    species: str, fusion_entropy: float, liquid_cp: float
):
    row = INPUTS["rows"][species]
    crystal = _crystal_table(row)
    inputs = {
        "fusion_temperature": {
            "value": row["inputs"]["fusion_temperature"]["value"]
        },
        "fusion_entropy": {"value": fusion_entropy},
        "liquid_heat_capacity": {"value": liquid_cp},
    }
    return liquid_from_solid(species, crystal, inputs)


def _reference_gibbs_kj_mol(
    rows: dict[float, dict[str, float]], temperature_k: float
) -> float:
    temperatures = sorted(rows)
    lower = max(t for t in temperatures if t <= temperature_k)
    upper = min(t for t in temperatures if t >= temperature_k)
    if lower == upper:
        enthalpy = rows[lower]["enthalpy_increment"]
        entropy = rows[lower]["entropy"]
    else:
        fraction = (temperature_k - lower) / (upper - lower)
        enthalpy = rows[lower]["enthalpy_increment"] + fraction * (
            rows[upper]["enthalpy_increment"]
            - rows[lower]["enthalpy_increment"]
        )
        entropy = rows[lower]["entropy"] + fraction * (
            rows[upper]["entropy"] - rows[lower]["entropy"]
        )
    dfh298 = rows[298.15]["formation_enthalpy"]
    return dfh298 + enthalpy - temperature_k * entropy / 1000.0


def _tier_estimate(row: dict, key: str, tier: int, training: list[dict]):
    if key == "fusion_entropy":
        if tier == 1:
            return next(
                entry["value"]
                for entry in row["inputs"]["fusion_entropy"]["ladder"]
                if entry["tier"] == 1
            )
        if tier == 2:
            family = row.get("family")
            if family is None:
                return None
            family_rows = [
                other
                for other in training
                if other.get("family") == family and other is not row
            ]
            values = [
                other["inputs"]["fusion_entropy"]["value"]
                for other in family_rows
                if other["inputs"]["fusion_entropy"]["tier"] == 1
            ]
            values.extend(
                member["value"]
                for member in INPUTS.get(
                    "fusion_entropy_family_reference_values", {}
                ).get(row["family"], [])
                if member["formula"] != row["formula"]
            )
            if not values:
                return None
            return sum(values) / len(values)
        measured_census = [
            other
            for other in training
            if other.get("tier3_census", {}).get("membership")
            == "included: measured"
        ]
        per_atom = [
            other["inputs"]["fusion_entropy"]["value"] / other["total_atoms"]
            for other in measured_census
            if other is not row
        ]
        return sum(per_atom) / len(per_atom) * row["total_atoms"]

    if tier == 1:
        return row["inputs"]["liquid_heat_capacity"]["value"]
    if tier == 2:
        components = INPUTS["partial_molar_cp_j_mol_k"]
        tier2 = next(
            entry
            for entry in row["inputs"]["liquid_heat_capacity"]["ladder"]
            if entry["tier"] == 2
        )
        if not tier2.get("components"):
            return None
        return sum(components[name]["value"] for name in tier2["components"])
    crystal = _crystal_table(row)
    crystal_rows = _crystal_rows(crystal)
    return _crystal_state(
        crystal_rows, row["inputs"]["fusion_temperature"]["value"]
    )[2]


def _measured_error_band(input_key: str, tier: int) -> dict[str, object]:
    rows = [
        row
        for row in INPUTS["rows"].values()
        if "liquid_table_id" in row
    ]
    if input_key == "fusion_entropy" and tier == 3:
        rows = [
            row
            for row in rows
            if row.get("tier3_census", {}).get("membership")
            == "included: measured"
        ]
    errors_by_offset = {offset: [] for offset in (0, 300, 800)}
    dex_by_offset = {offset: [] for offset in (0, 300, 800)}
    for row in rows:
        ds = _tier_estimate(row, "fusion_entropy", tier, rows)
        cp = _tier_estimate(row, "liquid_heat_capacity", 1, rows)
        if input_key == "fusion_entropy":
            if ds is None:
                continue
        else:
            ds = row["inputs"]["fusion_entropy"]["value"]
            cp = _tier_estimate(row, "liquid_heat_capacity", tier, rows)
            if cp is None:
                continue
        construction = _validation_construction(row["formula"], ds, cp)
        liquid_rows = _source_rows(row["liquid_table_id"])
        for offset in (0, 300, 800):
            temperature = row["inputs"]["fusion_temperature"]["value"] + offset
            if temperature > max(liquid_rows):
                continue
            error = construction.at(temperature).gibbs_kj_mol - _reference_gibbs_kj_mol(
                liquid_rows, temperature
            )
            errors_by_offset[offset].append(error)
            dex_by_offset[offset].append(
                abs(error)
                * 1000.0
                / (
                    R_J_MOL_K
                    * temperature
                    * math.log(10.0)
                    * row["metal_atoms"]
                )
            )
    return {
        "sample_size_by_offset": [
            len(errors_by_offset[offset]) for offset in (0, 300, 800)
        ],
        "max": [
            max(map(abs, errors_by_offset[offset]))
            if errors_by_offset[offset]
            else None
            for offset in (0, 300, 800)
        ],
        "rms": [
            math.sqrt(
                sum(error**2 for error in errors_by_offset[offset])
                / len(errors_by_offset[offset])
            )
            if errors_by_offset[offset]
            else None
            for offset in (0, 300, 800)
        ],
        "dex_max_per_metal_atom": [
            max(dex_by_offset[offset]) if dex_by_offset[offset] else None
            for offset in (0, 300, 800)
        ],
        "dex_rms_per_metal_atom": [
            math.sqrt(
                sum(error**2 for error in dex_by_offset[offset])
                / len(dex_by_offset[offset])
            )
            if dex_by_offset[offset]
            else None
            for offset in (0, 300, 800)
        ],
    }


def test_pair_records_have_canonical_source_provenance():
    table_ids = sorted(
        {
            table_id
            for row in INPUTS["rows"].values()
            if "liquid_table_id" in row
            for table_id in (row["crystal_table_id"], row["liquid_table_id"])
        }
    )
    assert len(table_ids) == 96
    for table_id in table_ids:
        text = (JANAF / f"{table_id}.yaml").read_text(encoding="utf-8")
        assert re.search(
            rf'(?m)^\s*["\']?table_id["\']?\s*:\s*["\']?{re.escape(table_id)}',
            text,
        )
        assert re.search(
            r'(?m)^\s*["\']?user_agent["\']?\s*:\s*["\']?openimcc-janaf-vendor/1\.0',
            text,
        )
        assert re.search(
            r'(?m)^\s*["\']?source_sha256["\']?\s*:\s*["\']?[0-9a-f]{64}',
            text,
        )
        assert not re.search(r'(?m)^\s*["\']?source_cache_path["\']?\s*:', text)


def test_tier3_census_records_measured_membership_and_mean():
    pairs = [
        row for row in INPUTS["rows"].values() if "liquid_table_id" in row
    ]
    assert len(pairs) == 48
    for row in pairs:
        census = row["tier3_census"]
        assert census["class"] in {"A", "B", "C"}
        assert census["reason"]
        assert census["audit_locator"]
        assert census["membership"] == (
            "included: measured"
            if census["class"] == "C"
            else "excluded: estimated"
        )

    measured = [
        row
        for row in pairs
        if row["tier3_census"]["membership"] == "included: measured"
    ]
    assert {row["formula"] for row in measured} == {
        "Al2O3", "B2O3", "Cu2O", "K2B4O7", "Li2B4O7", "Li2TiO3",
        "LiBO2", "MoO3", "Na2B4O7", "Na2Si2O5", "Na2SiO3", "Nb2O5",
        "PbO", "SiO2", "V2O4", "V2O5", "WO3",
    }
    mean = sum(
        row["inputs"]["fusion_entropy"]["value"] / row["total_atoms"]
        for row in measured
    ) / len(measured)
    summary = INPUTS["tier_error_bands"]["fusion_entropy_tier3"][
        "census_summary"
    ]
    assert len(measured) == summary["training_count"] == 17
    assert mean == pytest.approx(8.297530569005671, abs=1e-12)
    assert summary["mean_per_atom_j_mol_k"] == pytest.approx(mean, abs=1e-12)
    residuals = [
        row["inputs"]["fusion_entropy"]["value"]
        - _tier_estimate(row, "fusion_entropy", 3, measured)
        for row in measured
    ]
    assert max(map(abs, residuals)) == pytest.approx(46.40126014755481)
    assert math.sqrt(sum(value**2 for value in residuals) / len(residuals)) == pytest.approx(
        17.84520529327536
    )


def test_k2o_per_atom_entropy_rung_uses_the_measured_census():
    row = INPUTS["rows"]["K2O"]
    rung = next(
        entry
        for entry in row["inputs"]["fusion_entropy"]["ladder"]
        if entry["tier"] == 3
    )
    training = [
        candidate
        for candidate in INPUTS["rows"].values()
        if candidate.get("tier3_census", {}).get("membership")
        == "included: measured"
    ]
    assert len(training) == 17
    assert all(candidate["formula"] != "K2O" for candidate in training)
    provenance = rung["training_provenance"]
    assert provenance["training_count"] == 17
    assert "excluded_formula" not in provenance
    expected = 3 * sum(
        candidate["inputs"]["fusion_entropy"]["value"]
        / candidate["total_atoms"]
        for candidate in training
    ) / len(training)
    assert rung["value"] == pytest.approx(24.89259170701701, abs=1e-9)
    assert rung["value"] == pytest.approx(expected, abs=1e-9)


def test_constructed_tier3_fusion_entropies_use_the_per_atom_mean_once():
    training = [
        row
        for row in INPUTS["rows"].values()
        if row.get("tier3_census", {}).get("membership")
        == "included: measured"
    ]
    per_atom_mean = sum(
        row["inputs"]["fusion_entropy"]["value"] / row["total_atoms"]
        for row in training
    ) / len(training)
    constructed = [
        (species, row)
        for species, row in INPUTS["rows"].items()
        if row["inputs"]["fusion_entropy"].get("tier") == 3
    ]
    assert constructed
    for species, row in constructed:
        estimate = row["inputs"]["fusion_entropy"]["value"]
        assert estimate == pytest.approx(
            per_atom_mean * row["total_atoms"], abs=1e-9
        ), species


def test_tier3_constructed_liquid_bands_follow_each_transition_offset():
    anchor_offsets = (0.0, 300.0, 800.0)
    anchor_errors = INPUTS["tier_error_bands"]["fusion_entropy_tier3"]["max"]
    slope = (anchor_errors[2] - anchor_errors[1]) / (
        anchor_offsets[2] - anchor_offsets[1]
    )

    def band_at_offset(offset_k: float) -> float:
        if offset_k <= anchor_offsets[1]:
            lower, upper = 0, 1
        elif offset_k <= anchor_offsets[2]:
            lower, upper = 1, 2
        else:
            return (anchor_errors[2] + slope * (offset_k - 800.0)) * 1000.0
        fraction = (offset_k - anchor_offsets[lower]) / (
            anchor_offsets[upper] - anchor_offsets[lower]
        )
        return (
            anchor_errors[lower]
            + fraction * (anchor_errors[upper] - anchor_errors[lower])
        ) * 1000.0

    constructed = [
        (species, row)
        for species, row in INPUTS["rows"].items()
        if (row.get("accuracy_band") or {}).get("value", {}).get("kind", "").startswith(
            "tier-3 liquid_from_solid"
        )
    ]
    assert constructed
    for species, row in constructed:
        transition = row["inputs"]["fusion_temperature"]["value"]
        for temperature, recorded in row["accuracy_band"]["value"][
            "values_J_per_mol"
        ].items():
            assert recorded == pytest.approx(
                band_at_offset(float(temperature) - transition), abs=0.002
            ), f"{species} at {temperature} K"


def test_documented_error_tables_match_json():
    docs = (ROOT / "docs" / "model" / "liquid-from-solid.md").read_text(encoding="utf-8")
    labels = {
        "fusion_temperature_tier1": "Fusion temperature, entropy, and Cp, tier 1 control",
        "fusion_entropy_tier2": "Fusion entropy, tier 2 family",
        "fusion_entropy_tier3": "Fusion entropy, tier 3 per formula atom",
        "liquid_heat_capacity_tier2": "Liquid Cp, tier 2 additive",
        "liquid_heat_capacity_tier3": "Liquid Cp, tier 3 crystal carry-over",
    }
    for key, label in labels.items():
        metrics = INPUTS["tier_error_bands"][key]
        counts = " / ".join(map(str, metrics["sample_size_by_offset"]))
        error_pairs = [
            " / ".join(f"{metrics[name][i]:.3f}" for name in ("max", "rms"))
            for i in range(3)
        ]
        dex_pairs = [
            " / ".join(
                f"{metrics[name][i]:.6f}"
                for name in ("dex_max_per_metal_atom", "dex_rms_per_metal_atom")
            )
            for i in range(3)
        ]
        assert "| " + " | ".join((label, counts, *error_pairs)) + " |" in docs
        assert "| " + " | ".join((label, *dex_pairs)) + " |" in docs
    entropy_tier3 = INPUTS["tier_error_bands"]["fusion_entropy_tier3"]
    assert (
        f"({entropy_tier3['max'][1]:.3f} /\n"
        f"{entropy_tier3['max'][2]:.3f})"
    ) in docs


def test_validation_rows_record_each_input_tier_and_source():
    rows = [
        row
        for row in INPUTS["rows"].values()
        if "liquid_table_id" in row
    ]
    for row in rows:
        for key in ("fusion_temperature", "fusion_entropy", "liquid_heat_capacity"):
            value = row["inputs"][key]
            assert value["source"]
            assert value["tier"] == 1
            if key == "fusion_temperature":
                tiers = [entry["tier"] for entry in value["ladder"]]
                assert tiers[-1] == 3
                assert tiers == sorted(set(tiers))
            else:
                assert [entry["tier"] for entry in value["ladder"]] == [1, 2, 3]
            assert all(entry["source"] for entry in value["ladder"])
        for key, tier in (
            ("fusion_entropy", 2),
            ("fusion_entropy", 3),
            ("liquid_heat_capacity", 2),
            ("liquid_heat_capacity", 3),
        ):
            entry = next(
                candidate
                for candidate in row["inputs"][key]["ladder"]
                if candidate["tier"] == tier
            )
            estimated = _tier_estimate(row, key, tier, rows)
            if estimated is None:
                assert entry["value"] is None
            else:
                assert entry["value"] == pytest.approx(estimated)
            if tier == 3:
                assert entry["flag"] == "red"
            elif key == "fusion_entropy":
                assert all(member["source"] and member["references"] for member in entry["training_members"])
            elif entry["value"] is not None:
                assert entry["components"]
                assert entry["provenance_class"] == "secondary_transcription_unverified_primary"


def test_mgal2o4_selected_fusion_entropy_pins_shornikov_enthalpy():
    row = INPUTS["rows"]["MgAl2O4"]
    temperature = row["inputs"]["fusion_temperature"]["value"]
    entropy = row["inputs"]["fusion_entropy"]

    assert temperature == 2408.0
    assert entropy["value"] * temperature / 1000.0 == pytest.approx(55.81)
    assert entropy["spread"] * temperature / 1000.0 == pytest.approx(4.62)
    assert "Shornikov" in entropy["source"]
    assert "analogy estimate" in entropy["source"]


@pytest.mark.parametrize(
    ("table_id", "recovered_temperature", "transition_temperature"),
    [
        ("B-118", 1200.0, 1190.0),
        ("Mg-028", 2200.0, 2171.0),
        ("Na-013", 1500.0, 1405.2),
    ],
)
def test_thermal_cells_recover_only_when_formation_columns_are_malformed(
    table_id, recovered_temperature, transition_temperature
):
    record = _load_record(JANAF / f"{table_id}.yaml")
    recovered = _recover_thermal_transition_rows(record["table"])
    temperatures = {row["temperature"] for row in recovered}
    assert recovered_temperature in temperatures
    assert transition_temperature not in temperatures
    crystal_temperatures = {
        row["temperature"] for row in _crystal_rows(record)
    }
    assert recovered_temperature in crystal_temperatures


def test_extrapolated_liquidus_band_propagates_synthetic_temperature_bounds():
    table = {
        "values": [
            {
                "temperature": temperature,
                "heat_capacity": 80.0,
                "entropy": entropy,
                "enthalpy_increment": enthalpy,
                **({"formation_enthalpy": -825.0} if temperature == 298.15 else {}),
            }
            for temperature, entropy, enthalpy in (
                (298.15, 55.0, 0.0),
                (1800.0, 105.0, 120.0),
                (2000.0, 115.0, 136.0),
            )
        ]
    }
    temperature = {"value": 1895.0, "bounds_k": [1850.0, 1940.0]}
    inputs = {
        "fusion_temperature": temperature,
        "fusion_entropy": {"value": 30.0, "spread": 0.0},
        "liquid_heat_capacity": {"value": 60.0, "spread": 0.0},
    }
    construction = liquid_from_solid("Fe2O3", table, inputs)
    target = 2200.0
    central = construction.at(target).gibbs_kj_mol
    endpoint_gibbs = []
    for endpoint in temperature["bounds_k"]:
        endpoint_inputs = {
            **inputs,
            "fusion_temperature": {"value": endpoint},
        }
        endpoint_gibbs.append(
            liquid_from_solid("Fe2O3", table, endpoint_inputs)
            .at(target)
            .gibbs_kj_mol
        )
    assert construction.input_spread_kj_mol(target) == pytest.approx(
        max(abs(value - central) for value in endpoint_gibbs)
    )
    fallback = INPUTS["fusion_temperature_fallback"]
    assert fallback["tier"] == 3
    assert fallback["hematite_reference_example"]["first_hand_verified"] is False


def test_liquid_from_solid_rejects_incomplete_fusion_thermal_node():
    table = {
        "values": [
            {
                "temperature": temperature,
                "heat_capacity": cp,
                "entropy": entropy,
                "enthalpy_increment": enthalpy,
                **({"formation_enthalpy": -825.0} if temperature == 298.15 else {}),
            }
            for temperature, cp, entropy, enthalpy in (
                (298.15, 50.0, 55.0, 0.0),
                (3900.0, 80.0, 105.0, 120.0),
                (4000.0, None, 110.0, 128.0),
                (4100.0, 80.0, 115.0, 136.0),
            )
        ]
    }
    inputs = {
        "fusion_temperature": {"value": 4000.0},
        "fusion_entropy": {"value": 30.0},
        "liquid_heat_capacity": {"value": 60.0},
    }

    with pytest.raises(ValueError, match="incomplete thermal row at 4000 K"):
        liquid_from_solid("Fe2O3", table, inputs)


def test_k2o_fusion_temperature_provenance_and_asymmetric_bounds():
    temperature = INPUTS["rows"]["K2O"]["inputs"]["fusion_temperature"]
    assert temperature["value"] == 1013.0
    assert temperature["bounds_k"] == [919.0, 1190.0]
    assert temperature["ladder"][0]["alternative_assessments"][0][
        "uncertainty_k"
    ] == 50.0
    assert temperature["ladder"][0]["alternative_assessments"][1][
        "value_k"
    ] == 919.0


@pytest.mark.parametrize(
    ("temperature_k", "expected_kj_mol"),
    [
        (1200, -555.309542381300),
        (1300, -582.045759429439),
        (1500, -637.722335504321),
        (2000, -787.694271591751),
        (2500, -950.015529158349),
        (3000, -1122.178018972846),
    ],
)
def test_k2o_tier2_central_values_are_pinned(temperature_k, expected_kj_mol):
    row = INPUTS["rows"]["K2O"]
    crystal = json.loads((JANAF / "K-012.yaml").read_text(encoding="utf-8"))
    construction = liquid_from_solid("K2O", crystal, row["inputs"])
    assert construction.at(temperature_k).gibbs_kj_mol == pytest.approx(
        expected_kj_mol, abs=1e-9
    )


def test_k2o_tier2_cp_is_the_cited_mean_of_both_partial_molar_values():
    row = INPUTS["rows"]["K2O"]["inputs"]["liquid_heat_capacity"]["ladder"][1]
    component = INPUTS["partial_molar_cp_j_mol_k"]["K2O"]
    assert component["source_values"] == [98.5, 97.0]
    assert component["value"] == pytest.approx(97.75)
    assert row["value"] == pytest.approx(97.75)
    assert row["provenance_class"] == "secondary_transcription_unverified_primary"
    assert "Navrotsky (1995), Table 3, p. 130" in row["source"]
    assert row["references"] == [
        "https://doi.org/10.2138/rmg.1995.32.5",
        "https://doi.org/10.1007/BF00381840",
        "https://doi.org/10.1007/BF00310746",
    ]
    crystal = _load_record(JANAF / "K-012.yaml")
    crystal_cp = _crystal_state(_crystal_rows(crystal), 1013.0)[2]
    tier3 = INPUTS["rows"]["K2O"]["inputs"]["liquid_heat_capacity"]["ladder"][2]
    assert tier3["value"] == pytest.approx(crystal_cp)
    assert tier3["flag"] == "red"


@pytest.mark.parametrize(
    ("temperature_k", "expected_kj_mol"),
    [(1300, -582.301144218524), (2000, -790.252485679271)],
)
def test_k2o_tier3_cp_mechanism_check_keeps_original_values(
    temperature_k, expected_kj_mol
):
    row = INPUTS["rows"]["K2O"]
    crystal = json.loads((JANAF / "K-012.yaml").read_text(encoding="utf-8"))
    inputs = {**row["inputs"]}
    inputs["liquid_heat_capacity"] = {
        **row["inputs"]["liquid_heat_capacity"],
        "value": 104.6,
        "tier": 3,
        "spread": 0.0,
    }
    construction = liquid_from_solid("K2O", crystal, inputs)
    assert construction.at(temperature_k).gibbs_kj_mol == pytest.approx(
        expected_kj_mol, abs=0.01
    )
    assert construction.diagnostics["negative_fusion_delta_cp"] is True
    assert "crystal high-temperature Cp" in construction.diagnostics[
        "negative_fusion_delta_cp_note"
    ]


def test_negative_fusion_delta_cp_is_in_diagnostics_for_tier2_central():
    row = INPUTS["rows"]["K2O"]
    crystal = json.loads((JANAF / "K-012.yaml").read_text(encoding="utf-8"))
    construction = liquid_from_solid("K2O", crystal, row["inputs"])
    assert construction.diagnostics["fusion_delta_cp_j_mol_k"] == pytest.approx(
        -16.28681
    )
    assert construction.diagnostics["negative_fusion_delta_cp"] is True


def test_na2sio3_compound_example_matches_its_janaf_liquid_at_fusion():
    row = INPUTS["rows"]["Na2SiO3"]
    crystal = _load_record(JANAF / f"{row['crystal_table_id']}.yaml")
    liquid_rows = _source_rows(row["liquid_table_id"])
    temperature = row["inputs"]["fusion_temperature"]["value"]
    inputs = {
        "fusion_temperature": {"value": temperature, "tier": 1, "spread": 0.0},
        "fusion_entropy": {
            "value": row["inputs"]["fusion_entropy"]["value"],
            "tier": 1,
            "spread": 0.001,
        },
        "liquid_heat_capacity": {
            "value": row["inputs"]["liquid_heat_capacity"]["value"],
            "tier": 1,
            "spread": 0.001,
        },
        "condensate_fit": row["inputs"]["condensate_fit"],
    }
    construction = liquid_from_solid("Na2SiO3", crystal, inputs)
    liquid_at_fusion = liquid_rows[temperature]
    reference_g = (
        liquid_rows[298.15]["formation_enthalpy"]
        + liquid_at_fusion["enthalpy_increment"]
        - temperature * liquid_at_fusion["entropy"] / 1000.0
    )
    assert construction.at(temperature).gibbs_kj_mol == pytest.approx(
        reference_g, abs=0.003
    )
    assert construction.diagnostics["negative_fusion_delta_cp"] is True


def test_fitted_condensate_row_uses_the_existing_runtime_evaluator():
    row = INPUTS["rows"]["Na2SiO3"]
    crystal = _load_record(JANAF / f"{row['crystal_table_id']}.yaml")
    inputs = {
        "fusion_temperature": {
            "value": row["inputs"]["fusion_temperature"]["value"]
        },
        "fusion_entropy": {
            "value": row["inputs"]["fusion_entropy"]["value"]
        },
        "liquid_heat_capacity": {
            "value": row["inputs"]["liquid_heat_capacity"]["value"]
        },
        "condensate_fit": row["inputs"]["condensate_fit"],
    }
    construction = liquid_from_solid("Na2SiO3", crystal, inputs)
    fitted = construction.fit_condensate_row()
    runtime_row = {
        key: float(fitted[key])
        for key in ("dG_A", "dG_B", "dG_C", "dG_D", "dG_E", "dH298_R")
    }
    for temperature in (1200, 1362, 1500, 1800, 2000):
        assert _lamor_gibbs(temperature, runtime_row) / 1000.0 == pytest.approx(
            construction.at(temperature).gibbs_kj_mol, abs=0.005
        )


def test_below_fusion_is_labeled_as_supercooled_extrapolation():
    row = INPUTS["rows"]["K2O"]
    crystal = json.loads((JANAF / "K-012.yaml").read_text(encoding="utf-8"))
    construction = liquid_from_solid("K2O", crystal, row["inputs"])
    assert construction.at(900).branch == "supercooled_extrapolation"
    assert construction.at(1200).branch == "liquid"


@pytest.mark.parametrize(
    ("input_key", "tier", "expected"),
    [
        (
            "fusion_temperature",
            1,
            {
                "sample_size_by_offset": [48, 48, 45],
                "max": [1.154923273, 16.995707831, 45.375204939],
                "rms": [0.166756612, 2.460793149, 6.799128480],
                "dex_max_per_metal_atom": [0.035569471, 0.109274661, 0.246270908],
                "dex_rms_per_metal_atom": [0.005134217, 0.016425699, 0.037023175],
            },
        ),
        (
            "fusion_entropy",
            1,
            {
                "sample_size_by_offset": [48, 48, 45],
                "max": [1.154923273, 16.995707831, 45.375204939],
                "rms": [0.166756612, 2.460793149, 6.799128480],
                "dex_max_per_metal_atom": [0.035569471, 0.109274661, 0.246270908],
                "dex_rms_per_metal_atom": [0.005134217, 0.016425699, 0.037023175],
            },
        ),
        (
            "fusion_entropy",
            2,
            {
                "sample_size_by_offset": [32, 32, 31],
                "max": [0.001821331, 7.357350966, 19.756923340],
                "rms": [0.000707312, 2.947400086, 8.141331016],
                "dex_max_per_metal_atom": [0.000034539, 0.133451600, 0.293746239],
                "dex_rms_per_metal_atom": [0.000014018, 0.040429377, 0.087498699],
            },
        ),
        (
            "fusion_entropy",
            3,
            {
                "sample_size_by_offset": [17, 17, 16],
                "max": [1.154923273, 14.143677815, 37.286496615],
                "rms": [0.280205242, 5.485899744, 14.178216804],
                "dex_max_per_metal_atom": [0.035569471, 0.214220408, 0.416132822],
                "dex_rms_per_metal_atom": [0.008627193, 0.083027778, 0.163397143],
            },
        ),
        (
            "liquid_heat_capacity",
            1,
            {
                "sample_size_by_offset": [48, 48, 45],
                "max": [1.154923273, 16.995707831, 45.375204939],
                "rms": [0.166756612, 2.460793149, 6.799128480],
                "dex_max_per_metal_atom": [0.035569471, 0.109274661, 0.246270908],
                "dex_rms_per_metal_atom": [0.005134217, 0.016425699, 0.037023175],
            },
        ),
        (
            "liquid_heat_capacity",
            2,
            {
                "sample_size_by_offset": [15, 15, 15],
                "max": [1.154923273, 16.255175785, 40.417392783],
                "rms": [0.298201071, 4.280513081, 11.563562947],
                "dex_max_per_metal_atom": [0.035569471, 0.104513377, 0.219362712],
                "dex_rms_per_metal_atom": [0.009184008, 0.028828230, 0.067896525],
            },
        ),
        (
            "liquid_heat_capacity",
            3,
            {
                "sample_size_by_offset": [48, 48, 45],
                "max": [1.154923273, 16.778135063, 45.198184561],
                "rms": [0.166756612, 2.909687954, 12.798662173],
                "dex_max_per_metal_atom": [0.035569471, 0.107875767, 0.238365118],
                "dex_rms_per_metal_atom": [0.005134217, 0.020488235, 0.073963300],
            },
        ),
    ],
)
def test_tier_error_bands_are_recomputed_and_pinned(input_key, tier, expected):
    key = f"{input_key}_tier{tier}"
    recorded = INPUTS["tier_error_bands"][key]
    recomputed = _measured_error_band(input_key, tier)
    assert recorded["sample_size_by_offset"] == expected["sample_size_by_offset"]
    assert recomputed["sample_size_by_offset"] == expected["sample_size_by_offset"]
    for metric in (
        "max",
        "rms",
        "dex_max_per_metal_atom",
        "dex_rms_per_metal_atom",
    ):
        assert recorded[metric] == pytest.approx(expected[metric], abs=1e-9)
        assert recomputed[metric] == pytest.approx(expected[metric], abs=1e-9)


def test_mno_entropy_spread_uses_measured_census_and_cp_spread_stays_separate():
    names = ("BaO", "CaO", "FeO", "MgO", "SrO", "TiO", "VO")
    training = [
        row for row in INPUTS["rows"].values() if "liquid_table_id" in row
    ]
    homologues = [INPUTS["rows"][name] for name in names]
    cp_residuals = []
    for row in homologues:
        cp_estimate = _tier_estimate(
            row, "liquid_heat_capacity", 3, training
        )
        cp_residuals.append(
            abs(cp_estimate - row["inputs"]["liquid_heat_capacity"]["value"])
        )

    manganese = INPUTS["rows"]["MnO"]["inputs"]
    assert len(homologues) == 7
    assert {row["tier3_census"]["class"] for row in homologues} <= {"A", "B"}
    assert manganese["fusion_entropy"]["spread"] == pytest.approx(
        INPUTS["tier_error_bands"]["fusion_entropy_tier3"]["census_summary"][
            "leave_one_out_entropy_residual_max_j_mol_k"
        ],
        abs=1e-12,
    )
    assert manganese["liquid_heat_capacity"]["spread"] == pytest.approx(
        max(cp_residuals), abs=1e-12
    )


def test_k2o_band_adds_the_selected_tier_bands_and_input_spread():
    row = INPUTS["rows"]["K2O"]
    crystal = json.loads((JANAF / "K-012.yaml").read_text(encoding="utf-8"))
    construction = liquid_from_solid("K2O", crystal, row["inputs"])
    entropy_band = INPUTS["tier_error_bands"]["fusion_entropy_tier2"]["max"]
    cp_band = INPUTS["tier_error_bands"]["liquid_heat_capacity_tier2"]["max"]
    assert row["band_validation_sample_by_tier"] == {
        "fusion_entropy_tier2": [32, 32, 31],
        "liquid_heat_capacity_tier2": [15, 15, 15],
    }
    for i, offset in enumerate((0, 300, 800)):
        measured_band = entropy_band[i] + cp_band[i]
        expected_band = measured_band + construction.input_spread_kj_mol(
            construction.fusion_temperature_k + offset
        )
        assert construction.band_kj_mol(
            construction.fusion_temperature_k + offset, measured_band
        ) == pytest.approx(expected_band)


def test_below_fusion_band_is_anchored_to_the_measured_loo_term():
    row = INPUTS["rows"]["MnO"]
    construction = liquid_from_solid(
        "MnO", CRYSTALS[row["crystal_table_id"]], row["inputs"]
    )
    temperature = construction.fusion_temperature_k
    measured_loo_band = INPUTS["tier_error_bands"]["fusion_entropy_tier3"][
        "max"
    ][0]

    assert construction.fusion_gibbs_kj_mol(temperature) == pytest.approx(
        0.0, rel=1.0e-13, abs=0.0
    )
    assert construction.below_fusion_band_kj_mol(
        temperature, measured_loo_band
    ) == pytest.approx(measured_loo_band)


@pytest.mark.parametrize(
    ("temperature", "expected_fusion_kj", "expected_band_kj"),
    [
        (1673.0, 7.417992328691072, 22.939970279619978),
        (2000.0, 1.9914073365613607, 7.103450198747776),
    ],
)
def test_below_fusion_band_matches_the_constant_delta_cp_identity(
    temperature, expected_fusion_kj, expected_band_kj
):
    row = INPUTS["rows"]["MnO"]
    construction = liquid_from_solid(
        "MnO", CRYSTALS[row["crystal_table_id"]], row["inputs"]
    )
    tfus = construction.fusion_temperature_k
    delta_s = construction.fusion_entropy_j_mol_k
    delta_cp = (
        construction.liquid_cp_j_mol_k
        - construction.crystal_cp_at_fusion_j_mol_k
    )
    entropy_spread = row["inputs"]["fusion_entropy"]["spread"]
    cp_spread = row["inputs"]["liquid_heat_capacity"]["spread"]
    tm_spread = row["inputs"]["fusion_temperature"]["spread"]
    loo_band = INPUTS["tier_error_bands"]["fusion_entropy_tier3"]["max"][0]
    shape = (tfus - temperature) - temperature * math.log(tfus / temperature)

    # Premise: constant ΔCp gives ΔG_fus = ΔH_fus(1-T/Tm)
    # - ΔCp[(Tm-T)-T ln(Tm/T)], with ΔH_fus=Tm ΔS_fus.
    # The three sensitivities propagate ΔS_fus, ΔCp, and Tm; J/mol is divided
    # by 1000 once. At Tm the propagated terms vanish except for the LOO anchor.
    expected_fusion = (
        tfus * delta_s * (1.0 - temperature / tfus) - delta_cp * shape
    ) / 1000.0
    expected_band = loo_band + (
        abs(entropy_spread * (tfus - temperature))
        + abs(cp_spread * shape)
        + abs(
            (
                delta_s
                - delta_cp * (1.0 - temperature / tfus)
            )
            * tm_spread
        )
    ) / 1000.0
    assert expected_fusion == pytest.approx(expected_fusion_kj, abs=1e-12)
    assert expected_band == pytest.approx(expected_band_kj, abs=1e-12)
    assert construction.fusion_gibbs_kj_mol(
        temperature
    ) == pytest.approx(expected_fusion_kj, abs=1e-12)
    assert construction.below_fusion_band_kj_mol(
        temperature, loo_band
    ) == pytest.approx(expected_band_kj, abs=1e-12)


def test_positive_subnormal_temperature_is_valid_in_liquid_construction():
    row = INPUTS["rows"]["SiO2"]
    crystal = _load_record(JANAF / f"{row['crystal_table_id']}.yaml")
    construction = liquid_from_solid("SiO2", crystal, row["inputs"])
    point = construction.at(5.0e-324)
    assert point.temperature_k == 5.0e-324
    assert math.isfinite(point.gibbs_kj_mol)
