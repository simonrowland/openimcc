"""Source closure, screening, and status checks for each supported element."""

from __future__ import annotations

import hashlib
import json
import math
import re
import subprocess
import sys
from functools import cache
from pathlib import Path

import pytest
import yaml
import openimcc.gas as gas_module

from openimcc import evaluate as evaluate_imcc, load_datapack
from openimcc.gas import (
    ELEMENT_STATUS,
    IMCC_GAS_CHANNEL_SPECIES,
    IMCC_PARENT_OXIDES,
    R_J_MOL_K,
    ImccGasSpeciesNotFoundError,
    evaluate_gas,
    load_gas_datapack,
)
from tools import build_gas_tables


GAS_PACK_V2_TEXT_TABLE_IDS = frozenset(
    table_id for _formula, table_id in build_gas_tables.GAS_PACK_V2_JANAF_TEXT_SOURCES
)
GAS_PACK_V2_SPECIES = frozenset(
    f"{formula}(g)"
    for formula, _table_id in build_gas_tables.GAS_PACK_V2_JANAF_TEXT_SOURCES
) | frozenset(
    f"{formula}(g)"
    for formula, *_rest in build_gas_tables.GAS_PACK_V2_JANAF_YAML_SOURCES
)


ROOT = Path(__file__).resolve().parents[1]
JANAF_DATA = ROOT / "data-src" / "janaf"
NASA_DATA = ROOT / "data-src" / "nasa-glenn"
GAS_PROVENANCE = ROOT / "src" / "openimcc" / "data" / "gas" / "PROVENANCE.yaml"
README_BASALT = {
    "SiO2": 51.85068,
    "MgO": 4.78527,
    "FeO": 13.77307,
    "CaO": 9.02862,
    "Al2O3": 14.80572,
    "TiO2": 1.73824,
    "Na2O": 3.23108,
    "K2O": 0.78732,
}
FUGACITIES = (1.0e-12, 1.0e-10, 1.0e-8, 1.0e-6, 1.0e-4)
TEMPERATURES_K = tuple(float(T) for T in range(1200, 3001, 100))
MODELED_ION_ELEMENTS = frozenset({"Ca", "Na", "K"})
SCREEN_SPECIES = {
    "Cr": ("Cr", "CrO", "CrO2", "CrO3"),
    "V": ("V", "VO", "VO2"),
    "Nb": ("Nb", "NbO", "NbO2"),
}
JANAF_CRYSTAL_TABLE_IDS = frozenset({
    "B-004", "Fe-004", "Fe-023", "Fe-030", "Hf-005", "Mn-004",
    "Mo-004", "Nb-004", "V-004", "W-004", "Zr-005",
    "Ti-002", "Ti-003", "Ni-002", "Cr-002", "Ca-002", "Ca-003",
    "Si-002", "Co-002", "Ta-002", "Cu-002", "K-017", "K-018",
    "Na-019", "Na-020", "Na-021", "Na-022", "Na-023", "Al-041",
    "Ba-001", "Ba-002", "Mg-001", "Mg-002", "Sr-001", "Sr-002",
    "Sr-003", "Al-001", "Al-002", "P-001", "P-002", "P-005",
    "P-006", "P-007", "S-001", "S-002", "S-003", "K-001",
    "K-002", "Zn-001", "Zn-002", "Pb-001", "Pb-002",
})
JANAF_CRYSTAL_YAML_TABLE_IDS = frozenset({
    "B-095", "Ca-027", "Mg-008", "O-065", "O-085",
})
JANAF_SUBSOLIDUS_YAML_TABLE_IDS = frozenset({"C-095"})
JANAF_LIQUID_TABLE_IDS = frozenset({
    "Na-003", "Ga-003", "Li-003", "Br-039", "I-025", "Cl-094",
    "F-034", "Na-024", "H-063", "H-075", "Cl-162", "B-126",
    "F-152", "C-146", "H-086", "Ca-004", "Cu-003", "Si-003",
    "Ni-003", "Fe-006", "Co-003", "Ti-004",
})
RH_CRYSTAL_TABLE_IDS = frozenset({
    "USGS-B2131-p127", "USGS-B2131-p128", "USGS-B2131-p129",
    "USGS-B2131-p132", "USGS-B2131-p133", "USGS-B2131-p266",
    "USGS-B2131-p267", "USGS-B2131-p268", "USGS-B2131-p269",
    "USGS-B2131-p270", "USGS-B2131-p271", "USGS-B2131-p316",
    "USGS-B2131-p338", "USGS-B2131-p345", "USGS-B2131-p350",
    "USGS-B2131-p351", "USGS-B2131-p366", "USGS-B2131-p367",
    "USGS-B2131-p373", "USGS-B2131-p374", "USGS-B2131-p67",
    "USGS-B2131-p69", "USGS-B2131-p80", "USGS-B2131-p106",
    "USGS-B2131-p109", "USGS-B2131-p111", "USGS-B2131-p112",
    "USGS-B2131-p114", "USGS-B2131-p232",
    "USGS-B2131-p315", "USGS-B2131-p327", "USGS-B2131-p383",
    "USGS-B2131-p384", "USGS-B2131-p385",
    "USGS-B2131-p141", "USGS-B2131-p278", "USGS-B2131-p281",
})
ELEMENTAL_REFERENCE_CRYSTAL_CARD_IDS = frozenset({
    "BU-0054", "BU-3110", "BU-3120", "P672-Rh-cr", "BU-2611",
    "BURCAT-OS-CR", "P672-Ru-cr",
})


def _record(table_id: str, source_dir: Path = JANAF_DATA) -> dict:
    text = (source_dir / f"{table_id}.yaml").read_text(encoding="utf-8")
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        return yaml.safe_load(text)


def _neutral_oxide_sources(
    source_dir: Path = JANAF_DATA,
) -> dict[str, tuple[str, str]]:
    """Return source-table candidates: table ID -> (element, neutral gas)."""
    result = {}
    paths = [
        path
        for path in sorted(source_dir.glob("*.yaml"))
        + sorted(source_dir.glob("*.txt"))
        if source_dir != JANAF_DATA or path.stem not in GAS_PACK_V2_TEXT_TABLE_IDS
    ]
    for path in paths:
        if path.suffix == ".yaml":
            entry = _record(path.stem, source_dir)["table"]["index_entry"]
            formula = entry.get("formula_normalised", entry.get("formula"))
            formula = {
                "O6P4": "P4O6",
                "O10P4": "P4O10",
                "O1S2": "SSO",
                "O6W2": "(WO3)2",
                "O9W3": "(WO3)3",
                "O12W4": "(WO3)4",
                "O8W3": "W3O8",
            }.get(
                formula, formula
            )
            state = entry.get("state")
            charge = entry.get("charge", 0)
        else:
            fields = path.read_text(encoding="utf-8").splitlines()[0].split("\t")
            if len(fields) < 2:
                continue
            match = re.fullmatch(r"(?P<formula>.+)\((?P<state>[^()]*)\)", fields[1])
            if match is None:
                continue
            formula = match["formula"]
            state = match["state"]
            charge = 1 if re.search(r"\d*[+-]$", formula) else 0
        formula = {
            "Li1O1": "LiO",
            "Li2O1": "Li2O",
            "O1Pb1": "PbO",
            "B1O1": "BO",
            "B1O2": "BO2",
            "B2O1": "B2O",
            "Cs1O1": "CsO",
            "Cs2O1": "Cs2O",
            "Cu1O1": "CuO",
            "Sn1O1": "SnO",
            "Sn1O2": "SnO2",
            "Hf1": "Hf",
        }.get(formula, formula)
        if state != "g" or charge != 0:
            continue
        if "O" not in formula and formula != "Hf":
            continue
        for element in sorted(ELEMENT_STATUS, key=len, reverse=True):
            if element == "O":
                continue
            if re.search(rf"(?<![A-Za-z]){element}(?:[0-9]*)", formula):
                result[path.stem] = (element, formula)
                break
    if source_dir == JANAF_DATA:
        result["H-038"] = ("H", "OH")
        for species_name, table_id, formula, cation, *_ in (
            build_gas_tables.TRACE_NASA_GAS_SOURCES
            + build_gas_tables.TRACE_PUBLISHED_GAS_SOURCES
        ):
            if "O" in formula:
                result[table_id] = (cation, species_name.removesuffix("(g)"))
            if "O" not in species_name.removesuffix("(g)"):
                continue
            result[table_id] = (cation, species_name.removesuffix("(g)"))
        if (ROOT / "data-src/konings/la.json").exists():
            result["Konings-Table89-LaO"] = ("La", "LaO")
        if (ROOT / "data-src/konings/ce.json").exists():
            result["Konings-Table89-CeO"] = ("Ce", "CeO")
            result["Konings-Table89-CeO2"] = ("Ce", "CeO2")
        if (ROOT / "data-src/konings/pr.json").exists():
            result["Konings-Table89-PrO"] = ("Pr", "PrO")
        if (ROOT / "data-src/konings/nd.json").exists():
            result["Konings-Table89-NdO"] = ("Nd", "NdO")
        if (ROOT / "data-src/konings/sm.json").exists():
            result["Konings-Table89-SmO"] = ("Sm", "SmO")
        if (ROOT / "data-src/konings/eu.json").exists():
            result["Konings-Table89-EuO"] = ("Eu", "EuO")
        if (ROOT / "data-src/konings/gd.json").exists():
            result["Konings-Table89-GdO"] = ("Gd", "GdO")
        for element in ("Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu"):
            if (ROOT / f"data-src/konings/{element.lower()}.json").exists():
                result[f"Konings-Table89-{element}O"] = (element, f"{element}O")
    return result


def _evaluated_public_c2_species(
    source_candidates: dict[str, tuple[str, str]],
    pack,
) -> set[str]:
    evaluated = set()
    for element, species in source_candidates.values():
        if element == "Ce" and species == "CeO2":
            parent_oxide = "CeO2"
        else:
            parent_oxide = None
        if element in {"P", "S"} and f"{species}(g)" in pack.gas_df.index:
            # Their C2 evidence is the public gas row; callers supply P2O5/S2
            # activities, and the P2O5 parent standard is tracked separately.
            evaluated.add(species)
            continue
        ion_bound = ELEMENT_STATUS[element].get("c3_ion_bound")
        if ion_bound is None:
            continue
        parent_oxide = parent_oxide or ion_bound.get("parent_oxide")
        if parent_oxide is None and species in gas_module._SF04_REACTIONS:
            parent_oxide = gas_module._SF04_REACTIONS[species][0]
        if parent_oxide is None:
            continue
        temperature = 1800.0 if element == "Mn" else 2200.0
        try:
            pressures = evaluate_gas(
                {parent_oxide: 1.0},
                temperature,
                1.0e-10,
                pack,
                parent_oxides=(parent_oxide,),
                gas_species=(species,),
            )
        except ImccGasSpeciesNotFoundError:
            continue
        if species in pressures:
            evaluated.add(species)
    return evaluated


def _assert_c2_candidate_coverage(
    source_candidates: dict[str, tuple[str, str]],
    statuses: dict[str, dict],
    evaluated_species: set[str],
    pack,
) -> dict[tuple[str, str], float]:
    screened_ratios = {}
    recorded_candidates = {
        (table_id, element, species)
        for element, status in statuses.items()
        for table_id, species in status["c2_candidates"]
    }
    assert {
        (table_id, element, species)
        for table_id, (element, species) in source_candidates.items()
    } == recorded_candidates
    for element, status in statuses.items():
        for table_id, species in status["c2_candidates"]:
            screen = status.get("c2_screened_out", {}).get(species)
            if screen is None and species in evaluated_species:
                continue
            assert screen is not None, (
                f"{element} {species} is neither included nor screened"
            )
            assert math.isfinite(screen["max_ratio"])
            assert screen["max_ratio"] < 1.0e-4
            assert screen["temperature_K"] in TEMPERATURES_K
            assert screen["fO2"] in FUGACITIES
            assert source_candidates[table_id] == (element, species)
            measured_ratio = _recompute_c2_screen_ratio(
                table_id, element, species, screen, status, pack
            )
            assert math.isclose(
                screen["max_ratio"], measured_ratio, rel_tol=1.0e-12,
                abs_tol=0.0,
            ), (
                f"{element} {species} declared C2 max_ratio "
                f"{screen['max_ratio']!r} does not match recomputed "
                f"ratio {measured_ratio!r}"
            )
            screened_ratios[(element, species)] = measured_ratio
    return screened_ratios


def _recompute_c2_screen_ratio(
    table_id: str,
    element: str,
    species: str,
    screen: dict,
    status: dict,
    pack,
) -> float:
    temperature = float(screen["temperature_K"])
    fugacity = float(screen["fO2"])
    ion_status = status.get("c3_ion_bound", {})
    parent = ion_status.get("parent_oxide")
    if parent is None and species in gas_module._SF04_REACTIONS:
        parent = gas_module._SF04_REACTIONS[species][0]
    assert parent is not None, f"{element} {species} C2 screen has no modeled parent"
    parent_activity = float(ion_status.get("parent_activity", 1.0e-3))

    parent_liquid = f"{parent}(l)"
    if parent_liquid in pack.oxide_df.index:
        parent_row = gas_module._nearest_interval_row(
            pack.oxide_df, parent_liquid, temperature, allow_extrapolation=True
        )
        parent_g_j = gas_module._lamor_gibbs(temperature, parent_row)
    else:
        parent_gas = f"{parent}(g)"
        parent_row = gas_module._nearest_interval_row(
            pack.gas_df, parent_gas, temperature, allow_extrapolation=True
        )
        parent_g_j = gas_module._janaf_gibbs(temperature, parent_row)
    oxygen_row = gas_module._nearest_interval_row(
        pack.gas_df, "O2(g)", temperature, allow_extrapolation=True
    )
    oxygen_g_j = gas_module._janaf_gibbs(temperature, oxygen_row)
    species_g_j = _source_standard_gibbs_j_mol(table_id, temperature)

    parent_atoms = _gas_element_atom_count(parent, element)
    species_atoms = _gas_element_atom_count(species, element)
    assert parent_atoms > 0 and species_atoms > 0
    parent_per_species = species_atoms / parent_atoms
    n_o2 = (
        parent_per_species * _gas_element_atom_count(parent, "O")
        - _gas_element_atom_count(species, "O")
    ) / 2.0
    # For n_parent E_xO_y(parent) -> E_aO_b(g) + n_O2 O2(g),
    # ΔG° = G_species + n_O2*G_O2 - n_parent*G_parent and
    # log Kp = -ΔG°/(R*T*ln(10)). Source Hf(298)+ΔH(T)-T*S(T) puts the
    # excluded candidate on the same absolute standard-G scale as the runtime
    # _lamor_gibbs/_janaf_gibbs parent and O2 rows.
    delta_g_j = species_g_j + n_o2 * oxygen_g_j - parent_per_species * parent_g_j
    species_pressure = (
        math.exp(-delta_g_j / (R_J_MOL_K * temperature))
        * parent_activity**parent_per_species
        / fugacity**n_o2
    )
    pressures = evaluate_gas(
        {parent: parent_activity},
        temperature,
        fugacity,
        pack,
        parent_oxides=(parent,),
        allow_extrapolation=True,
    )
    assert sum(pressures.values()) <= 1.0, (
        f"{element} {species} C2 screen is outside the modeled <=1 bar domain"
    )
    modeled_element_pressure = sum(
        _gas_element_atom_count(modeled_species, element) * pressure
        for modeled_species, pressure in pressures.items()
    )
    excluded_element_pressure = species_atoms * species_pressure
    total_element_pressure = modeled_element_pressure + excluded_element_pressure
    return (
        excluded_element_pressure / total_element_pressure
        if total_element_pressure
        else 0.0
    )


def _source_standard_gibbs_j_mol(table_id: str, temperature: float) -> float:
    nasa_path = NASA_DATA / f"{table_id}.json"
    if nasa_path.is_file():
        record = json.loads(nasa_path.read_text(encoding="utf-8"))
        properties = build_gas_tables._nasa7_properties(record, temperature)
        return R_J_MOL_K * temperature * (
            properties["h_rt"] - properties["s_R"]
        )

    formation_enthalpy = _source_value(
        table_id, "formation_enthalpy", 298.15
    )
    enthalpy_increment = _source_value(
        table_id, "enthalpy_increment", temperature
    )
    entropy = _source_value(table_id, "entropy", temperature)
    return (
        (formation_enthalpy + enthalpy_increment) * 1000.0
        - temperature * entropy
    )


@pytest.mark.slow
def test_janaf_neutral_oxide_sources_are_included_or_measured_screens(
    packaged_gas_pack,
) -> None:
    """Use data-src plus checked-in candidates; no JANAF manifest exists."""
    source_candidates = _neutral_oxide_sources()
    assert all(
        isinstance(status["criteria"]["C2"], bool)
        for status in ELEMENT_STATUS.values()
    )
    _assert_c2_candidate_coverage(
        source_candidates,
        ELEMENT_STATUS,
        _evaluated_public_c2_species(source_candidates, packaged_gas_pack),
        packaged_gas_pack,
    )


def test_janaf_b2_and_cs2_neutral_dimers_are_below_the_gas_share_cutoff(
    packaged_gas_pack,
) -> None:
    """Keep JANAF elemental dimers screened without adding runtime rows."""
    cases = (
        ("B", "B2O3", "B-083", "B-096", 1.5, "d4b699aefa6a314b1318638581f9aab10a32c8ec85173afc17df2b7a2874ed09", 3.835911646719254e-6, (2600.0, 1.0e-12)),
        ("Cs", "Cs2O", "Cs-018", "NG-1842", 0.5, "8ece1162a62bc74f2c47f145590897c1fe9baf1cc76362ced4f34762d5620d3b", 4.866283621514257e-23, (1200.0, 1.0e-12)),
    )
    pack = packaged_gas_pack
    for element, parent, gas_table, parent_table, n_o2, source_sha, expected, location in cases:
        record = _record(gas_table)
        entry = record["table"]["index_entry"]
        assert entry["formula_normalised"] == f"{element}2"
        assert entry["state"] == "g"
        assert entry["charge"] == 0
        assert record["extraction"]["source_sha256"] == source_sha

        maximum = 0.0
        maximum_location = None
        for temperature in TEMPERATURES_K:
            gas_g = _source_value(
                gas_table, "formation_gibbs_energy", temperature
            )
            parent_g = _source_value(
                parent_table, "formation_gibbs_energy", temperature
            )
            # Premise: E2O_b(l) -> E2(g) + b/2 O2(g). JANAF uses O2(g) as
            # the elemental reference, so ΔfG(O2)=0. Therefore ΔG is the
            # gas-minus-parent formation Gibbs energy; Kp=p(E2)fO2^(b/2)/a.
            # Convert kJ/mol to J/mol before dividing by RT, leaving Kp and
            # the 1-bar-relative pressure dimensionless. The coefficients
            # (B2O3 -> B2 + 3/2 O2; Cs2O -> Cs2 + 1/2 O2) balance atoms.
            delta_g_j = (gas_g - parent_g) * 1000.0
            for fugacity in FUGACITIES:
                pressures = evaluate_gas(
                    {parent: 1.0e-3},
                    temperature,
                    fugacity,
                    pack,
                    parent_oxides=(parent,),
                    allow_extrapolation=True,
                )
                # Parent-only neutral pressure retains extra nodes that the
                # complete background can remove at the 1-bar ceiling, so the
                # largest resulting share is a conservative upper bound.
                if sum(pressures.values()) > 1.0:
                    continue
                element_pressure = sum(
                    _gas_element_atom_count(species, element) * pressure
                    for species, pressure in pressures.items()
                )
                dimer_pressure = (
                    math.exp(-delta_g_j / (R_J_MOL_K * temperature))
                    * 1.0e-3
                    / fugacity**n_o2
                )
                share = 2.0 * dimer_pressure / (
                    element_pressure + 2.0 * dimer_pressure
                )
                if share > maximum:
                    maximum = share
                    maximum_location = (temperature, fugacity)

        assert maximum == pytest.approx(expected, rel=1.0e-12, abs=0)
        assert maximum_location == location
        assert maximum < 1.0e-4


def test_text_neutral_oxide_source_is_scanned(tmp_path: Path) -> None:
    (tmp_path / "SiO3.txt").write_text(
        "Silicon trioxide\tSiO3(g)\n", encoding="utf-8"
    )
    (tmp_path / "B-004.txt").write_text(
        "Boron\tB1(cr,l)\n", encoding="utf-8"
    )
    (tmp_path / "Nb-004.txt").write_text(
        "Niobium\tNb1(cr,l)\n", encoding="utf-8"
    )
    assert _neutral_oxide_sources(tmp_path) == {"SiO3": ("Si", "SiO3")}


def test_unscreened_fixture_candidate_is_rejected(packaged_gas_pack) -> None:
    fixture_dir = ROOT / "tests" / "fixtures" / "janaf-c2"
    source_candidates = _neutral_oxide_sources(fixture_dir)
    statuses = {
        "Mn": {"c2_candidates": (("MnO2", "MnO2"),), "c2_screened_out": {}}
    }
    assert source_candidates == {"MnO2": ("Mn", "MnO2")}
    assert "MnO2" not in IMCC_GAS_CHANNEL_SPECIES
    with pytest.raises(ImccGasSpeciesNotFoundError):
        evaluate_gas(
            {"MnO": 1.0},
            2200.0,
            1.0e-10,
            packaged_gas_pack,
            parent_oxides=("MnO",),
            gas_species=("MnO2",),
        )
    with pytest.raises(AssertionError, match="MnO2 is neither included nor screened"):
        _assert_c2_candidate_coverage(
            source_candidates,
            statuses,
            _evaluated_public_c2_species(source_candidates, packaged_gas_pack),
            packaged_gas_pack,
        )


def test_fabricated_c2_screen_is_rejected(packaged_gas_pack) -> None:
    source_candidates = {"B-083": ("B", "B2")}
    statuses = {
        "B": {
            "c2_candidates": (("B-083", "B2"),),
            "c2_screened_out": {
                "B2": {
                    "max_ratio": 0.0,
                    "temperature_K": 2600.0,
                    "fO2": 1.0e-12,
                }
            },
            "c3_ion_bound": {"parent_oxide": "B2O3", "parent_activity": 1.0e-3},
        }
    }

    with pytest.raises(AssertionError, match="declared C2 max_ratio"):
        _assert_c2_candidate_coverage(
            source_candidates, statuses, set(), packaged_gas_pack
        )


def test_c2_screen_recomputation_uses_runtime_parent_thermochemistry(
    packaged_gas_pack,
) -> None:
    screen = {"temperature_K": 2600.0, "fO2": 1.0e-12}
    status = {
        "c3_ion_bound": {"parent_oxide": "B2O3", "parent_activity": 1.0e-3}
    }
    baseline = _recompute_c2_screen_ratio(
        "B-083", "B", "B2", screen, status, packaged_gas_pack
    )

    altered_gas = packaged_gas_pack.gas_df.copy(deep=True)
    altered_gas.loc["B2O3(g)", "F"] += 1.0
    altered_pack = gas_module.ImccGasDatapack(
        altered_gas,
        packaged_gas_pack.oxide_df,
        packaged_gas_pack.gas_path,
        packaged_gas_pack.oxide_path,
    )
    altered = _recompute_c2_screen_ratio(
        "B-083", "B", "B2", screen, status, altered_pack
    )

    assert not math.isclose(baseline, altered, rel_tol=1.0e-8, abs_tol=0.0)


def test_c2_screen_recomputation_uses_runtime_oxygen_thermochemistry(
    packaged_gas_pack,
) -> None:
    screen = {"temperature_K": 2600.0, "fO2": 1.0e-12}
    status = {
        "c3_ion_bound": {"parent_oxide": "B2O3", "parent_activity": 1.0e-3}
    }
    baseline = _recompute_c2_screen_ratio(
        "B-083", "B", "B2", screen, status, packaged_gas_pack
    )

    altered_gas = packaged_gas_pack.gas_df.copy(deep=True)
    altered_gas.loc["O2(g)", "F"] += 1.0
    altered_pack = gas_module.ImccGasDatapack(
        altered_gas,
        packaged_gas_pack.oxide_df,
        packaged_gas_pack.gas_path,
        packaged_gas_pack.oxide_path,
    )
    altered = _recompute_c2_screen_ratio(
        "B-083", "B", "B2", screen, status, altered_pack
    )

    assert not math.isclose(baseline, altered, rel_tol=1.0e-8, abs_tol=0.0)


def _caller_parent_activities() -> dict[str, float]:
    return {"Cr2O3": 1.0e-3, "V2O3": 1.0e-3, "NbO2": 1.0e-3}


def _screen_maxima(pack) -> dict[str, dict[str, dict[str, float | str]]]:
    activities = _caller_parent_activities()
    maxima = {element: {} for element in SCREEN_SPECIES}
    for temperature in TEMPERATURES_K:
        for fugacity in FUGACITIES:
            for element, species in SCREEN_SPECIES.items():
                pressures = evaluate_gas(
                    activities,
                    temperature,
                    fugacity,
                    pack,
                    gas_species=species,
                    allow_extrapolation=True,
                )
                dominant = max(species, key=lambda name: pressures[name])
                for name in species:
                    ratio = pressures[name] / pressures[dominant]
                    current = maxima[element].get(name)
                    if current is None or ratio > current["max_ratio"]:
                        maxima[element][name] = {
                            "max_ratio": ratio,
                            "temperature_K": temperature,
                            "fO2": fugacity,
                            "dominant": dominant,
                        }
    return maxima


def test_cr_v_nb_screen_ratios_match_the_status_source(packaged_gas_pack) -> None:
    measured = _screen_maxima(packaged_gas_pack)
    for element, species_rows in measured.items():
        recorded = ELEMENT_STATUS[element]["c2_screen_maxima"]
        assert set(recorded) == set(species_rows)
        for species, result in species_rows.items():
            expected = recorded[species]
            assert expected["temperature_K"] == result["temperature_K"]
            assert expected["fO2"] == result["fO2"]
            assert expected["dominant"] == result["dominant"]
            assert expected["max_ratio"] == pytest.approx(
                result["max_ratio"], rel=1.0e-12, abs=0
            )


@cache
def _source_value(table_id: str, field: str, temperature: float) -> float:
    nasa_path = NASA_DATA / f"{table_id}.json"
    if nasa_path.is_file():
        record = json.loads(nasa_path.read_text(encoding="utf-8"))
        if field == "formation_enthalpy":
            return float(record["delta_f_H_298_15"]["value"]) / 1000.0
        if field == "formation_gibbs_energy":
            properties = build_gas_tables._nasa7_properties(record, temperature)
            return (
                R_J_MOL_K
                * temperature
                * (properties["h_rt"] - properties["s_R"])
                / 1000.0
            )
        raise AssertionError(f"unsupported NASA source field {field}")
    text_path = JANAF_DATA / f"{table_id}.txt"
    if text_path.is_file():
        columns = {
            "temperature": 0,
            "heat_capacity": 1,
            "entropy": 2,
            "enthalpy_increment": 4,
            "formation_enthalpy": 5,
            "formation_gibbs_energy": 6,
        }
        return _text_table_value(table_id, columns[field], temperature)
    for row in _record(table_id)["table"]["values"]:
        if row["temperature"]["value"] == temperature:
            value = row[field]["value"]
            assert value is not None, f"{table_id} has no {field} at {temperature} K"
            return float(value)
    raise AssertionError(f"{table_id} has no JANAF row at {temperature} K")


@cache
def _neutral_gibbs_value(table_id: str, temperature: float) -> float:
    if (NASA_DATA / f"{table_id}.json").is_file():
        return _source_value(table_id, "formation_gibbs_energy", temperature)
    if (JANAF_DATA / f"{table_id}.txt").is_file():
        reference = _source_value(table_id, "formation_enthalpy", 298.15)
        enthalpy_increment = _source_value(
            table_id, "enthalpy_increment", temperature
        )
        entropy = _source_value(table_id, "entropy", temperature)
        # Match the fitted runtime row's 298 K anchor construction, including
        # after JANAF's printed formation columns change at a reference-phase
        # transition.
        return reference + enthalpy_increment - temperature * entropy / 1000.0
    rows = _record(table_id)["table"]["values"]
    points = [
        (float(row["temperature"]["value"]), float(row["formation_gibbs_energy"]["value"]))
        for row in rows
        if row["formation_gibbs_energy"]["value"] is not None
    ]
    for source_temperature, value in points:
        if source_temperature == temperature:
            return value
    below = [point for point in points if point[0] < temperature]
    above = [point for point in points if point[0] > temperature]
    # A few neutral JANAF tables omit an isolated point on the status grid.
    # Use adjacent tabulated values only to evaluate that diagnostic grid point.
    if below and above:
        first, second = below[-1], above[0]
    elif len(below) >= 2:
        first, second = below[-2:]
    elif len(above) >= 2:
        first, second = above[:2]
    else:
        raise AssertionError(f"{table_id} cannot bracket {temperature} K")
    return first[1] + (temperature - first[0]) * (second[1] - first[1]) / (second[0] - first[0])


@cache
def _text_table_value(table_id: str, column: int, temperature: float) -> float:
    lines = (JANAF_DATA / f"{table_id}.txt").read_text(encoding="utf-8").splitlines()
    for line in lines[2:]:
        columns = line.split("\t")
        if columns and float(columns[0]) == temperature:
            value = columns[column].strip() if column < len(columns) else ""
            assert value and value != "INFINITE", (
                f"{table_id} has no value at {temperature} K"
            )
            return float(value)
    raise AssertionError(f"{table_id} has no JANAF row at {temperature} K")


def _gas_element_atom_count(species: str, element: str) -> int:
    polymer = re.fullmatch(r"\((MoO3|WO3)\)([2-5])", species)
    if polymer:
        atoms_per_unit = 1 if element in {"Mo", "W"} else 3 if element == "O" else 0
        return atoms_per_unit * int(polymer.group(2))
    return sum(
        int(count) if count else 1
        for symbol, count in re.findall(r"([A-Z][a-z]?)(\d*)", species)
        if symbol == element
    )


@cache
def _ion_bound_maxima() -> dict[str, dict[str, object]]:
    # These status values are pinned to the published source run, including its
    # JANAF Fe-019 FeO standard. Keep that explicit when the package default moves.
    pack = load_gas_datapack(
        gas_path=ROOT / "src/openimcc/data/gas/gas-shomate.csv",
        oxide_path=ROOT / "src/openimcc/data/gas/condensate-feo-janaf-legacy.csv"
    )
    # The screen is also pinned to the melt identity used by its source values.
    melt_pack = load_datapack(
        ROOT / "src/openimcc/data/packs/imcc-sf04-v1.0.2.json"
    )
    computed = {
        element: status["c3_ion_bound"]
        for element, status in ELEMENT_STATUS.items()
        if status.get("c3_ion_bound", {}).get("status")
        not in {"not computed", "declined"}
        and "c3_ion_bound" in status
    }
    assert set(computed) == {
        "Si", "Mg", "Fe", "Ca", "Al", "Ti", "Cr", "V", "Nb", "Na", "K",
        "Li", "Rb", "Pb", "Cs", "Cu", "Sn", "Ga", "Ge", "B",
        "Zn", "Cd", "Bi", "Mn", "Ag", "Mo", "W",
        "Ba", "Sr", "Zr", "Ni", "Co", "Sc", "Hf", "Th",
        "Au", "Hg", "Pd", "Pt",
        *build_gas_tables.CONSTRUCTED_SAHA_ION_ELEMENTS,
    }
    caller_parent_oxides = {
        "Cr": "Cr2O3", "V": "V2O3", "Nb": "NbO2",
        "Li": "Li2O", "Rb": "Rb2O", "Pb": "PbO",
        "Mo": "MoO3", "W": "WO3",
        "Ba": "BaO", "Sr": "SrO", "Zr": "ZrO2", "Ni": "NiO", "Co": "CoO",
        "Cs": "Cs2O", "Cu": "Cu2O", "Sn": "SnO", "Ag": "Ag2O",
        "Sc": "Sc2O3",
        "Hf": "HfO2",
        "La": "La2O3",
        "Ce": "Ce2O3",
        "Pr": "Pr2O3",
        "Nd": "Nd2O3",
        "Sm": "Sm2O3",
        "Eu": "Eu2O3",
        "Gd": "Gd2O3",
        "Tb": "Tb2O3", "Dy": "Dy2O3", "Ho": "Ho2O3", "Er": "Er2O3",
        "Tm": "Tm2O3", "Yb": "Yb2O3", "Lu": "Lu2O3", "Y": "Y2O3",
        "Th": "ThO2", "U": "UO2",
        "Ru": "Ru", "Rh": "Rh", "Ir": "Ir",
    }
    new_trace_elements = {
        "Ga", "Ge", "B", "In", "Cu", "Mn", "Ba", "Sr", "Zr",
        "Ni", "Co", "Sc", "Hf", "Th",
        *build_gas_tables.CONSTRUCTED_SAHA_ION_ELEMENTS,
    }
    new_trace_elements.update({"Au", "Hg", "Pd", "Pt"})
    new_trace_parents = {
        "Ga": "Ga2O3", "Ge": "GeO2", "B": "B2O3", "In": "In2O3",
        "Cu": "Cu2O", "Zn": "ZnO", "Cd": "CdO", "Bi": "Bi2O3",
        "Mn": "MnO",
        "Mo": "MoO3", "W": "WO3",
        "Ba": "BaO", "Sr": "SrO", "Zr": "ZrO2",
        "Ni": "NiO", "Co": "CoO", "Sc": "Sc2O3", "Hf": "HfO2",
        "Th": "ThO2",
        "Au": "Au", "Hg": "Hg", "Pd": "Pd", "Pt": "Pt",
        "La": "La2O3", "Ce": "Ce2O3", "Pr": "Pr2O3", "Nd": "Nd2O3",
        "Sm": "Sm2O3", "Eu": "Eu2O3", "Gd": "Gd2O3", "Tb": "Tb2O3",
        "Dy": "Dy2O3", "Ho": "Ho2O3", "Er": "Er2O3", "Tm": "Tm2O3",
        "Yb": "Yb2O3", "Lu": "Lu2O3", "Y": "Y2O3", "U": "UO2",
        "Ru": "Ru", "Rh": "Rh", "Ir": "Ir",
    }
    new_trace_elements.update({"Zn", "Cd", "Bi"})
    caller_parent_oxides.update(
        {"Zn": "ZnO", "Cd": "CdO", "Bi": "Bi2O3"}
    )
    trace_elements = {"Li", "Rb", "Pb", "Cs", "Sn", "Ag", "Mo", "W"}
    existing_caller_parent_oxides = {
        element: oxide
        for element, oxide in caller_parent_oxides.items()
        if element not in trace_elements | {
            "Zn", "Cd", "Bi", "Ba", "Sr", "Zr", "Ni", "Co", "Sc",
            "Ru", "Rh", "Ir",
        }
    }
    activities_by_temperature = {}
    trace_activities_by_temperature = {}
    for temperature in TEMPERATURES_K:
        melt = evaluate_imcc(
            README_BASALT,
            temperature,
            melt_pack,
            basis_type="wt",
            allow_extrapolation=True,
        )
        activities = {name: melt.activity(name) for name in melt.parent_oxides}
        activities.update(
            {oxide: 1.0e-3 for oxide in existing_caller_parent_oxides.values()}
        )
        activities_by_temperature[temperature] = activities
        # Preserve the established Li/Rb/Pb joint screen. Measure each new
        # parent independently so adding one element cannot perturb another
        # element's status through the shared charge-balance closure.
        legacy_trace_activities = dict(activities)
        legacy_trace_activities.update(
            {caller_parent_oxides[element]: 1.0e-3 for element in ("Li", "Rb", "Pb")}
        )
        trace_activities_by_temperature[temperature] = {
            "legacy": legacy_trace_activities,
            **{
                element: {
                    **activities,
                    caller_parent_oxides[element]: 1.0e-3,
                }
                for element in ("Cs", "Cu", "Sn", "Ag", "Mo", "W", "Ba", "Sr", "Zr", "Ni", "Co", "Sc", "Hf", "Th")
            },
        }

    unmodeled_constants = {}
    for element, source in computed.items():
        if element in MODELED_ION_ELEMENTS | new_trace_elements:
            continue
        cation_table = source["source_tables"]["cation"]
        constants = {}
        for temperature in TEMPERATURES_K:
            delta_g_kj = (
                (
                    _text_table_value(cation_table, 6, temperature)
                    if cation_table in {"Na-006", "K-006"}
                    else _source_value(
                        cation_table, "formation_gibbs_energy", temperature
                    )
                )
                + _text_table_value("D-020", 6, temperature)
                - _neutral_gibbs_value(
                    source["source_tables"]["neutral"], temperature
                )
            )
            constants[temperature] = math.exp(
                -delta_g_kj * 1000.0 / (R_J_MOL_K * temperature)
            )
        unmodeled_constants[element] = constants

    gas_pressures = {}
    trace_gas_pressures = {}
    for temperature in TEMPERATURES_K:
        for fugacity in FUGACITIES:
            gas_pressures[(temperature, fugacity)] = evaluate_gas(
                activities_by_temperature[temperature],
                temperature,
                fugacity,
                pack,
                allow_extrapolation=True,
                include_ions=True,
            )
            for trace_case, trace_activities in trace_activities_by_temperature[
                temperature
            ].items():
                trace_gas_pressures[(temperature, fugacity, trace_case)] = evaluate_gas(
                    trace_activities,
                    temperature,
                    fugacity,
                    pack,
                    allow_extrapolation=True,
                    include_ions=True,
                )

    maxima = {}
    maxima_by_point = {}
    negative_screen_species = ("O2", "AlO2", "KO", "Cr", "V", "Nb")
    attachment_term_max = {
        neutral: 0.0
        for neutral in negative_screen_species
    }
    negative_to_neutral_ratio_max = {
        neutral: 0.0 for neutral in negative_screen_species
    }
    attachment_term_location = {}
    negative_to_neutral_ratio_location = {}
    for temperature in TEMPERATURES_K:
        for fugacity in FUGACITIES:
            pressures = gas_pressures[(temperature, fugacity)]
            neutral_pressures = {
                species: pressure
                for species, pressure in pressures.items()
                if not species.endswith(("+", "-"))
            }
            electron_pressure = pressures["e-"]
            # Premise: A + e- = A- has K_A = exp[-(G(A-) - G(A) - G(e-))/RT],
            # and its charge-balance term is K_A*p(A) = p(A-)/p(e-).
            # This fitted-output screen covers all temperatures and fO2 nodes
            # used by C3. Since p(A-) = K_A*p(A)*p(e-), read both the
            # charge-balance term and pressure ratio directly from the closure.
            for neutral in negative_screen_species:
                anion_pressure = pressures[neutral + "-"]
                term = anion_pressure / electron_pressure
                ion_ratio = anion_pressure / pressures[neutral]
                if term > attachment_term_max[neutral]:
                    attachment_term_max[neutral] = term
                    attachment_term_location[neutral] = (temperature, fugacity)
                if ion_ratio > negative_to_neutral_ratio_max[neutral]:
                    negative_to_neutral_ratio_max[neutral] = ion_ratio
                    negative_to_neutral_ratio_location[neutral] = (
                        temperature,
                        fugacity,
                    )
            ion_constants = {}
            for element in computed:
                if element in trace_elements | new_trace_elements:
                    continue
                if element in MODELED_ION_ELEMENTS:
                    ion_constants[element] = (
                        pressures[element + "+"] * electron_pressure
                        / neutral_pressures[element]
                    )
                else:
                    ion_constants[element] = unmodeled_constants[element][temperature]
            source_terms = {
                element: ion_constants[element] * neutral_pressures[element]
                for element in ion_constants
            }
            maxima_by_point[(temperature, fugacity)] = {
                "electron_pressure_bar": electron_pressure,
                "electron_source_terms": source_terms,
            }

            # C3 compares channel shares only in the documented <=1-bar
            # neutral-pressure validity domain.
            if sum(neutral_pressures.values()) > 1.0:
                continue

            for element in computed:
                if element in trace_elements | new_trace_elements:
                    continue
                source = computed[element]
                neutral = neutral_pressures[element]
                k_ion = ion_constants[element]
                ion_pressure = (
                    pressures[element + "+"]
                    if element in MODELED_ION_ELEMENTS
                    else k_ion * neutral / electron_pressure
                    if electron_pressure > 0.0
                    else 0.0
                )
                element_total = sum(
                    _gas_element_atom_count(species, element) * pressure
                    for species, pressure in neutral_pressures.items()
                )
                ratio = ion_pressure / element_total if element_total else 0.0
                current = maxima.get(element)
                isolated_bound = math.sqrt(k_ion / neutral) if neutral > 0.0 else 0.0
                if current is None:
                    current = {
                        "max_ratio": -1.0,
                        "isolated_bound": 0.0,
                    }
                    maxima[element] = current
                current["isolated_bound"] = max(
                    current["isolated_bound"], isolated_bound
                )
                if ratio > current["max_ratio"]:
                    current.update(
                        {
                            "max_ratio": ratio,
                            "temperature_K": temperature,
                            "fO2": fugacity,
                            "neutral_pressure_bar": neutral,
                            "element_total_pressure_bar": element_total,
                            "joint_ion_pressure_bar": ion_pressure,
                            "electron_pressure_bar": electron_pressure,
                            "electron_source_terms": source_terms,
                            "K_ion": k_ion,
                            "parent_oxide": source["parent_oxide"],
                        }
                    )

            # Trace parents are screened in their own caller-supplied
            # 1e-3-activity case so their ions do not perturb the established
            # basalt/Cr/V/Nb C3 and negative-ion screens.
            for element in trace_elements:
                trace_case = "legacy" if element in {"Li", "Rb", "Pb"} else element
                trace_pressures = trace_gas_pressures[
                    (temperature, fugacity, trace_case)
                ]
                trace_neutrals = {
                    species: pressure
                    for species, pressure in trace_pressures.items()
                    if not species.endswith(("+", "-"))
                }
                trace_electron = trace_pressures["e-"]
                source = computed[element]
                neutral = trace_neutrals[element]
                k_ion = unmodeled_constants[element][temperature]
                ion_pressure = sum(
                    _gas_element_atom_count(species, element) * pressure
                    for species, pressure in trace_pressures.items()
                    if species.endswith("+")
                    and _gas_element_atom_count(species, element)
                )
                if element == "Cs":
                    # Cs- is the JANAF-supported attachment channel; include
                    # its atom pressure in the joint Cs bound with Cs+ and Cs2O+.
                    ion_pressure += trace_pressures["Cs-"]
                element_total = sum(
                    _gas_element_atom_count(species, element) * pressure
                    for species, pressure in trace_neutrals.items()
                )
                if sum(trace_neutrals.values()) > 1.0:
                    continue
                ratio = ion_pressure / element_total if element_total else 0.0
                current = maxima.get(element)
                isolated_bound = math.sqrt(k_ion / neutral) if neutral > 0.0 else 0.0
                if current is None:
                    current = {"max_ratio": -1.0, "isolated_bound": 0.0}
                    maxima[element] = current
                current["isolated_bound"] = max(
                    current["isolated_bound"], isolated_bound
                )
                if ratio > current["max_ratio"]:
                    current.update(
                        {
                            "max_ratio": ratio,
                            "temperature_K": temperature,
                            "fO2": fugacity,
                            "neutral_pressure_bar": neutral,
                            "element_total_pressure_bar": element_total,
                            "joint_ion_pressure_bar": ion_pressure,
                            "electron_pressure_bar": trace_electron,
                            "electron_source_terms": {},
                            "K_ion": k_ion,
                            "parent_oxide": source["parent_oxide"],
                        }
                    )

    new_trace_ions = {
        "Ga": ("Ga+", "Ga-"),
        "Ge": ("Ge+",),
        "B": ("B+", "B-", "BO-", "BO2-"),
        "Cu": ("Cu-",),
        "Zn": ("Zn+", "Zn-"),
        "Cd": ("Cd+",),
        "Bi": ("Bi+",),
        "Mn": ("Mn+",),
        "Ba": ("Ba+",),
        "Sr": ("Sr+",),
        "Zr": ("Zr+", "Zr-"),
        "Ni": ("Ni+", "Ni-"),
        "Co": ("Co+", "Co-"),
        "Sc": ("Sc+",),
        "Hf": ("Hf+", "Hf-"),
        "Th": ("Th+",),
        "Au": ("Au+", "Au-"),
        "Hg": ("Hg+",),
        "Pd": ("Pd+",),
        "Pt": ("Pt+", "Pt-"),
        **{
            element: (f"{element}+",)
            for element in build_gas_tables.CONSTRUCTED_SAHA_ION_ELEMENTS
        },
    }
    for element in (
        "Ga", "Ge", "B", "Cu", "Zn", "Cd", "Bi", "Mn", "Ba", "Sr",
        "Zr", "Ni", "Co", "Sc", "Hf", "Th", "Au", "Hg", "Pd", "Pt",
        *build_gas_tables.CONSTRUCTED_SAHA_ION_ELEMENTS,
    ):
        current = {"max_ratio": -1.0, "isolated_bound": 0.0}
        for temperature in TEMPERATURES_K:
            activities = dict(activities_by_temperature[temperature])
            activities[new_trace_parents[element]] = 1.0e-3
            selected_parents = (
                tuple(activities)
                if element in {"Ru", "Rh", "Ir"}
                else None
            )
            for fugacity in FUGACITIES:
                pressures = evaluate_gas(
                    activities,
                    temperature,
                    fugacity,
                    pack,
                    allow_extrapolation=True,
                    include_ions=True,
                    parent_oxides=selected_parents,
                )
                neutral_pressures = {
                    species: pressure
                    for species, pressure in pressures.items()
                    if not species.endswith(("+", "-"))
                }
                if sum(neutral_pressures.values()) > 1.0:
                    continue
                neutral = neutral_pressures.get(element, 0.0)
                element_total = sum(
                    _gas_element_atom_count(species, element) * pressure
                    for species, pressure in neutral_pressures.items()
                )
                ion_pressure = sum(
                    _gas_element_atom_count(ion.rstrip("+-"), element)
                    * pressures.get(ion, 0.0)
                    for ion in new_trace_ions[element]
                )
                electron_pressure = pressures["e-"]
                cation_pressure = pressures.get(element + "+", 0.0)
                k_ion = (
                    cation_pressure * electron_pressure / neutral
                    if neutral > 0.0
                    else 0.0
                )
                isolated_bound = (
                    math.sqrt(k_ion / neutral) if neutral > 0.0 else 0.0
                )
                current["isolated_bound"] = max(
                    current["isolated_bound"], isolated_bound
                )
                ratio = ion_pressure / element_total if element_total else 0.0
                if ratio > current["max_ratio"]:
                    current.update(
                        {
                            "max_ratio": ratio,
                            "temperature_K": temperature,
                            "fO2": fugacity,
                            "neutral_pressure_bar": neutral,
                            "element_total_pressure_bar": element_total,
                            "joint_ion_pressure_bar": ion_pressure,
                            "electron_pressure_bar": electron_pressure,
                            "electron_source_terms": {},
                            "K_ion": k_ion,
                            "parent_oxide": new_trace_parents[element],
                            "parent_activity_species": new_trace_parents[element],
                        }
                    )
        maxima[element] = current

    assert attachment_term_max["O2"] > 1.0e-4
    assert negative_to_neutral_ratio_max["AlO2"] > 1.0e-4
    assert negative_to_neutral_ratio_max["KO"] > 1.0e-4
    for neutral in ("Cr", "V", "Nb"):
        assert attachment_term_max[neutral] > 1.0e-4
    negative_screen_results = {}
    for neutral in negative_screen_species:
        source_name = f"{neutral}-"
        negative_screen_results[source_name] = {
            "maximum_attachment_term": attachment_term_max[neutral],
            "attachment_term_location": attachment_term_location[neutral],
            "maximum_ion_to_neutral_pressure_ratio": negative_to_neutral_ratio_max[
                neutral
            ],
            "pressure_ratio_location": negative_to_neutral_ratio_location[neutral],
        }
    maxima["Cu"]["negative_ion_screen"] = negative_screen_results
    source_terms_3000 = maxima_by_point[
        (3000.0, 1.0e-4)
    ]["electron_source_terms"]
    for maximum in maxima.values():
        maximum["electron_source_terms_3000K"] = source_terms_3000
    return maxima


def test_halogen_selected_authority_labels_match_provenance() -> None:
    rows = yaml.safe_load(
        GAS_PROVENANCE.read_text(encoding="utf-8")
    )["rows"]
    for element in ("Br", "I", "Cl", "F"):
        selected_rows = [
            row for row in rows
            if row["table"] == "gas"
            and row["species_name"].startswith(("Na", "Rb", "Cs"))
            and element in row["species_name"]
            and row["species_name"].endswith("(g)")
        ]
        nasa_rows = [
            row for row in selected_rows
            if row["authority"] == "nasa_glenn_fitted"
        ]
        label = ELEMENT_STATUS[element]["c3_ion_bound"]["source_tables"]["selected"]
        assert bool(nasa_rows) == ("NASA Glenn" in label)
        nasa_alkali_prefixes = {
            row["species_name"][:2]
            for row in nasa_rows
            if row["species_name"].startswith(("Rb", "Cs"))
        }
        assert ("Rb/Cs" in label) == (nasa_alkali_prefixes == {"Rb", "Cs"})
        assert ("Rb/Cs" in label or "Rb " in label) == (
            "Rb" in nasa_alkali_prefixes
        )
        assert bool([row for row in nasa_rows if row["species_name"].startswith("NaI")]) == (
            "NaI" in label
        )


@pytest.mark.slow
def test_joint_thermal_ionisation_estimates_match_the_status_source() -> None:
    measured = _ion_bound_maxima()
    ionisation_source_ids = {
        table_id
        for status in ELEMENT_STATUS.values()
        for table_id in (
            status.get("c3_ion_bound", {})
            .get("source_tables", {})
            .values()
        )
        if isinstance(table_id, str)
    }
    assert not JANAF_CRYSTAL_TABLE_IDS & ionisation_source_ids
    assert not JANAF_CRYSTAL_YAML_TABLE_IDS & ionisation_source_ids
    assert not JANAF_SUBSOLIDUS_YAML_TABLE_IDS & ionisation_source_ids
    assert not RH_CRYSTAL_TABLE_IDS & ionisation_source_ids
    # These crystal cards establish metal reference H/S/Cp, not gas ionisation.
    assert not ELEMENTAL_REFERENCE_CRYSTAL_CARD_IDS & ionisation_source_ids
    negative_screen = yaml.safe_load(
        GAS_PROVENANCE.read_text(encoding="utf-8")
    )["source_notes"]["negative_ion_screen"]
    for species, result in measured["Cu"]["negative_ion_screen"].items():
        term = negative_screen["maximum_attachment_terms"][species]
        ratio = negative_screen["maximum_ion_to_neutral_pressure_ratios"][species]
        assert result["maximum_attachment_term"] == pytest.approx(
            term["value"], rel=1.0e-12, abs=0
        )
        assert result["attachment_term_location"] == (
            float(term["temperature_K"]), float(term["fO2_bar"])
        )
        assert result["maximum_ion_to_neutral_pressure_ratio"] == pytest.approx(
            ratio["value"], rel=1.0e-12, abs=0
        )
        assert result["pressure_ratio_location"] == (
            float(ratio["temperature_K"]), float(ratio["fO2_bar"])
        )
    assert {path.stem for path in JANAF_DATA.glob("*.txt")} == {
        "Na-006", "K-006", "D-020",
        "Na-007", "K-007", "O-003", "Al-007", "Fe-010",
        "Si-007", "Ti-008", "Al-076", "Na-009", "Na-016",
        "O-031", "Al-078", "K-009", "Mg-012",
        "Li-007", "Li-012", "Rb-007", "Pb-007",
        "Cs-007", "Cu-007",
        "Cs-005", "Cs-006", "Cs-017", "Cs-021",
        "Cu-005", "Cu-006", "Cu-016", "Cu-018", "Cu-020",
        "Cr-007", "V-007", "Nb-007",
        "Zn-005", "Zn-006", "Zn-007",
        "Li-005", "Li-006", "Li-011", "Li-015", "Li-017", "Li-019",
        "O-007", "O-009", "Pb-005", "Pb-006", "Rb-005", "Rb-006",
        "B-005", "B-006", "B-007", "B-078", "B-079", "B-080",
        "B-093", "B-094", "B-096", "B-098", "Ga-005", "Ga-006", "Ga-007",
        "Hf-006", "Hf-007", "Hf-008", "Hg-004",
        # Subsolidus decomposition ceilings (sulfate and hydroxide hosts).
        "Fe-031", "Fe-022", "Ca-020", "H-057",
    } | JANAF_CRYSTAL_TABLE_IDS | JANAF_LIQUID_TABLE_IDS | GAS_PACK_V2_TEXT_TABLE_IDS
    assert JANAF_CRYSTAL_YAML_TABLE_IDS <= {
        path.stem for path in JANAF_DATA.glob("*.yaml")
    }
    assert JANAF_SUBSOLIDUS_YAML_TABLE_IDS <= {
        path.stem for path in JANAF_DATA.glob("*.yaml")
    }
    assert set(measured) == {
        "Si", "Mg", "Fe", "Ca", "Al", "Ti", "Cr", "V", "Nb", "Na", "K",
        "Li", "Rb", "Pb", "Cs", "Cu", "Sn", "Ga", "Ge", "B",
        "Zn", "Cd", "Bi", "Mn", "Ag", "Mo", "W",
        "Ba", "Sr", "Zr", "Ni", "Co", "Sc",
        "Hf", "Th", *build_gas_tables.CONSTRUCTED_SAHA_ION_ELEMENTS,
        "Au", "Hg", "Pd", "Pt",
    }
    cs_bound = ELEMENT_STATUS["Cs"]["c3_ion_bound"]
    assert cs_bound["source_tables"]["anions"] == ["Cs-007"]
    assert hashlib.sha256((JANAF_DATA / "Cs-007.txt").read_bytes()).hexdigest() == (
        cs_bound["upstream_sha256"]["Cs-007"]
    )
    for element, result in measured.items():
        recorded = ELEMENT_STATUS[element]["c3_ion_bound"]
        if element in {
            "Li", "Rb", "Pb", "Cs", "Cu", "Sn", "Ga", "Ge", "B", "In",
            "Zn", "Cd", "Bi", "Mn", "Ag", "Mo", "W", "Ba", "Sr", "Zr", "Ni", "Co", "Sc",
            "Hf", "Th", *build_gas_tables.CONSTRUCTED_SAHA_ION_ELEMENTS,
            "Au", "Hg", "Pd", "Pt",
        }:
            assert recorded["parent_activity"] == 1.0e-3
        assert recorded["temperature_K"] == result["temperature_K"], element
        assert recorded["fO2"] == result["fO2"], element
        for field in (
            "max_ratio",
            "neutral_pressure_bar",
            "element_total_pressure_bar",
            "joint_ion_pressure_bar",
            "electron_pressure_bar",
            "K_ion",
        ):
            assert recorded[field] == pytest.approx(result[field], rel=1.0e-12, abs=0)
        assert recorded["isolated_bound"] == pytest.approx(
            result["isolated_bound"], rel=1.0e-12, abs=0
        )
        assert ELEMENT_STATUS[element]["criteria"]["C3"] is (
            result["max_ratio"] < 1.0e-4
        )
    declined_in = ELEMENT_STATUS["In"]["c3_ion_bound"]
    assert declined_in["status"] == "declined"
    assert ELEMENT_STATUS["In"]["criteria"]["C3"] is False
    assert declined_in["source_tables"]["cation"] == "NG-6016"
    assert ELEMENT_STATUS["Cu"]["c3_ion_bound"].get("status") != "declined"
    assert ELEMENT_STATUS["Cu"]["criteria"]["C3"] is (
        measured["Cu"]["max_ratio"] < 1.0e-4
    )
    source_terms_3000 = measured["Si"]["electron_source_terms_3000K"]
    assert set(
        sorted(source_terms_3000, key=source_terms_3000.get, reverse=True)[:2]
    ) == {"K", "Na"}
    assert source_terms_3000["K"] + source_terms_3000["Na"] > sum(
        source_terms_3000.values()
    ) / 2
    assert ELEMENT_STATUS["Mg"]["criteria"]["C3"] is True
    assert ELEMENT_STATUS["Fe"]["status"] == "complete"
    legacy_measured = {
        element: result
        for element, result in measured.items()
        if element not in {
            "Ga", "Ge", "B", "In", "Cu", "Zn", "Cd", "Bi", "Mn", "Ag",
            "Mo", "W", "Ba", "Sr", "Zr", "Ni", "Co", "Sc", "Hf", "Th",
            *build_gas_tables.CONSTRUCTED_SAHA_ION_ELEMENTS,
            "Au", "Hg", "Pd", "Pt",
        }
    }
    ratio_order = sorted(
        legacy_measured,
        key=lambda element: legacy_measured[element]["max_ratio"],
        reverse=True,
    )
    first_ionisation_energies = {}
    for element in legacy_measured:
        sources = ELEMENT_STATUS[element]["c3_ion_bound"]["source_tables"]
        cation = sources["cation"]
        cation_enthalpy = _source_value(cation, "formation_enthalpy", 0.0)
        neutral_enthalpy = _source_value(
            sources["neutral"], "formation_enthalpy", 0.0
        )
        first_ionisation_energies[element] = (
            cation_enthalpy - neutral_enthalpy
        ) / 96.4853321233
    ionisation_order = sorted(first_ionisation_energies, key=first_ionisation_energies.get)
    assert ionisation_order == [
        "Cs", "Rb", "K", "Na", "Li", "Al", "Ca", "V", "Cr", "Ti",
        "Nb", "Sn", "Pb", "Mg", "Fe", "Si",
    ]
    assert ratio_order == [
        "K", "Na", "Cs", "Ca", "Rb", "Al", "Cr", "Mg", "Li",
        "Sn", "Fe", "V", "Ti", "Pb", "Nb", "Si",
    ]
    assert ratio_order != ionisation_order


def test_cation_janaf_records_match_the_pinned_manifest_hashes() -> None:
    for element, table_id in (
        ("Si", "Si-006"), ("Mg", "Mg-006"), ("Fe", "Fe-009"),
        ("Ca", "Ca-007"), ("Al", "Al-006"), ("Ti", "Ti-007"),
        ("Cr", "Cr-006"), ("V", "V-006"), ("Nb", "Nb-006"),
        ("Mn", "Mn-006"), ("Ni", "Ni-006"), ("Co", "Co-006"),
        ("Li", "Li-006"), ("Rb", "Rb-006"), ("Pb", "Pb-006"),
        ("Ga", "Ga-006"), ("Ge", "NG-5197"), ("B", "B-006"),
        ("In", "NG-6016"),
        ("Cs", "Cs-006"), ("Cu", "Cu-006"),
        ("Zn", "Zn-006"), ("Cd", "NG-4071"),
        ("Bi", "NBS-T22-ASD-BiII"),
        ("Ag", "NG-0085"),
        ("Mo", "Mo-006"), ("W", "W-006"),
        ("Ba", "Ba-006"), ("Sr", "Sr-007"), ("Zr", "Zr-007"),
        ("Sc", "NG-1088"),
        ("Hf", "Hf-007"),
    ):
        c3 = ELEMENT_STATUS[element]["c3_ion_bound"]
        text_path = JANAF_DATA / f"{table_id}.txt"
        if text_path.is_file():
            header = text_path.read_text(encoding="utf-8").splitlines()[0]
            formula = header.split("\t", 1)[1]
            assert formula == f"{element}1+(g)"
            digest = hashlib.sha256(text_path.read_bytes()).hexdigest()
            rows = yaml.safe_load(GAS_PROVENANCE.read_text(encoding="utf-8"))["rows"]
            provenance = next(
                row for row in rows if row.get("table_id") == table_id
            )
            assert provenance["source_sha256"] == digest
            assert provenance["user_agent"] == "neutral-source-vendor/1.0"
        elif (NASA_DATA / f"{table_id}.json").is_file():
            source_path = NASA_DATA / f"{table_id}.json"
            record = json.loads(source_path.read_text(encoding="utf-8"))
            assert record["record_id"] == table_id
            assert record["phase"] == "gas"
            assert record["formula"] == (
                "ScE-1" if table_id == "NG-1088" else element
            )
            assert record["name_as_published"] == f"{element}+"
            digest = hashlib.sha256(source_path.read_bytes()).hexdigest()
        elif table_id == "NBS-T22-ASD-BiII":
            source_path = ROOT / "data-src" / "published-thermo" / (
                "bismuth-ion-sources.json"
            )
            digest = hashlib.sha256(source_path.read_bytes()).hexdigest()
        else:
            record = _record(table_id)
            extraction = record["extraction"]
            assert record["table"]["table_id"] == table_id
            assert record["table"]["index_entry"]["state"] == "g"
            assert record["table"]["index_entry"]["charge"] == 1
            expected_agent = "openimcc-janaf-vendor/1.0"
            assert extraction["user_agent"] == expected_agent, table_id
            assert "source_cache_path" not in extraction
            digest = extraction["source_sha256"]
        assert digest == c3["upstream_sha256"][table_id]
        if element in {"Ga", "Ge", "B", "In"}:
            for source_id, expected_sha in c3["upstream_sha256"].items():
                source_path = NASA_DATA / f"{source_id}.json"
                if not source_path.is_file():
                    source_path = JANAF_DATA / f"{source_id}.txt"
                assert source_path.is_file()
                assert hashlib.sha256(source_path.read_bytes()).hexdigest() == (
                    expected_sha
                )


def _status_is_complete(status: dict) -> str:
    criteria = status["criteria"]
    c3_not_computed = status.get("c3_ion_bound", {}).get("status") == "not computed"
    if all(criteria.values()):
        return "complete"
    if (
        not criteria["C1"]
        and criteria["C2"]
        and criteria["C4"]
        and (criteria["C3"] or c3_not_computed)
    ):
        return "gas-complete-melt-pending"
    if (
        criteria["C1"]
        and criteria["C2"]
        and not criteria["C3"]
        and criteria["C4"]
        and "c3_ion_bound" in status
    ):
        return "complete-except-ions"
    return "gas-partial"


def _one_bar_janaf_source(table_id: str) -> bool:
    yaml_path = JANAF_DATA / f"{table_id}.yaml"
    if yaml_path.is_file():
        standard_state = _record(table_id)["table"]["standard_state_as_published"]
        return "0.1 MPa" in standard_state
    text_path = JANAF_DATA / f"{table_id}.txt"
    if text_path.is_file():
        source_notes = yaml.safe_load(
            GAS_PROVENANCE.read_text(encoding="utf-8")
        )["source_notes"]
        return "0.1 MPa (1 bar)" in source_notes["janaf"]["gas_standard_state"]
    return False


def _c4_rows_cover_domain(
    element: str,
    parent_by_element: dict[str, str],
    pack,
    gas_parent_by_element: dict[str, str] | None = None,
) -> bool:
    domain_start = 1200
    domain_end = 3000
    provenance_rows = yaml.safe_load(GAS_PROVENANCE.read_text(encoding="utf-8"))["rows"]
    by_key: dict[tuple[str, str, tuple[float, ...]], list[dict]] = {}
    for entry in provenance_rows:
        key = (
            entry["table"],
            entry["species_name"],
            tuple(float(value) for value in entry.get("T_range_K", ())),
        )
        by_key.setdefault(key, []).append(entry)

    def source_for_runtime_row(table: str, species: str, row) -> dict | None:
        key = (
            table,
            species,
            (float(row["T_min"]), float(row["T_max"])),
        )
        runtime_ref = str(row["Ref"])
        matches = [
            entry for entry in by_key.get(key, ())
            if entry.get("runtime_ref") in (None, runtime_ref)
            # Candidate and legacy liquid rows can share species, range, and Ref.
            and (
                species not in {"SiO2(l)", "Na2O(l)"}
                or entry.get("table_id") == str(row["table_id"])
            )
        ]
        return matches[0] if len(matches) == 1 else None
    gas_rows = pack.gas_df[
        (pack.gas_df["cation"] == element)
        & ~pack.gas_df.index.str.endswith(("+(g)", "-(g)"))
        & ~pack.gas_df.index.isin(GAS_PACK_V2_SPECIES)
    ]
    if gas_rows.empty:
        return False
    for species_name in gas_rows.index.unique():
        species_rows = gas_rows.loc[gas_rows.index == species_name]
        coverage_end = domain_start
        for _, row in species_rows.sort_values("T_min").iterrows():
            row_start = max(domain_start, int(row["T_min"]))
            row_end = min(domain_end, int(row["T_max"]))
            if row_end < row_start:
                continue
            if row_start > coverage_end:
                return False
            source = source_for_runtime_row("gas", species_name, row)
            if source is None:
                return False
            if source["authority"] == "janaf_fitted":
                if not _one_bar_janaf_source(source["table_id"]):
                    return False
            elif source["authority"] == "nasa_glenn_fitted":
                citation = source.get("source", {}).get("citation", "")
                source_record = source.get("source_record", "")
                if (
                    "NASA/TP-2002-211556" not in citation
                    and not source_record.startswith("data-src/nasa-glenn/")
                    and not source.get("source_path", "").startswith(
                        "data-src/nasa-glenn/"
                    )
                ):
                    return False
            elif source["authority"] == "published_fitted":
                if (
                    source["method"] not in {
                        "fitted", "generated_constant_cp_extrapolation_fit",
                        "integrated_printed_Cp_then_fitted",
                        "constructed_from_equilibrium_and_condensed_function_with_held_cp_continuation",
                        "published_gibbs_function", "molecular_constants",
                    }
                    or not source.get("source", {}).get("citation")
                ):
                    return False
            else:
                return False
            coverage_end = max(coverage_end, row_end)
        if coverage_end < domain_end:
            return False

    parent = parent_by_element.get(element)
    gas_parent = (gas_parent_by_element or {}).get(element)
    if parent is None:
        if gas_parent == "C(cr)":
            graphite_rows = pack.oxide_df.loc[pack.oxide_df.index == "C(cr)"]
            return any(
                int(row["T_min"]) <= domain_start
                and int(row["T_max"]) >= domain_end
                and (source := source_for_runtime_row(
                    "condensate", "C(cr)", row
                )) is not None
                and source["table_id"] == "C-002"
                and _one_bar_janaf_source(source["table_id"])
                for _, row in graphite_rows.iterrows()
            )
        if gas_parent in {"Hg", "Au", "Pd", "Pt", "Ru", "Rh", "Ir", "Os", "Re"}:
            import openimcc.gas as gas_module

            metal_rows = gas_module._parent_standard_rows(gas_parent)
            coverage_end = domain_start
            for row_name in metal_rows:
                lookup = row_name
                if lookup not in pack.oxide_df.index:
                    return False
                parent_rows = pack.oxide_df.loc[pack.oxide_df.index == lookup]
                for _, parent_row in parent_rows.iterrows():
                    row_start = max(domain_start, int(parent_row["T_min"]))
                    row_end = min(domain_end, int(parent_row["T_max"]))
                    if row_start > coverage_end:
                        return False
                    source = source_for_runtime_row(
                        "condensate", lookup, parent_row
                    )
                    if (
                        source is None
                        or source["authority"] != "published_fitted"
                        or not source.get("source", {}).get("citation")
                    ):
                        return False
                    coverage_end = max(coverage_end, row_end)
            return coverage_end >= domain_end
        # Gas-parent rows share the gas coverage checks above; S2(g) is both
        # the caller reference and an exposed sulfur product channel.
        return gas_parent is not None and f"{gas_parent}(g)" in pack.gas_df.index
    if f"{parent}(l)" not in pack.oxide_df.index:
        return False
    liquid_rows = pack.oxide_df.loc[pack.oxide_df.index == f"{parent}(l)"]
    coverage_end = domain_start
    for _, liquid in liquid_rows.sort_values("T_min").iterrows():
        row_start = max(domain_start, int(liquid["T_min"]))
        row_end = min(domain_end, int(liquid["T_max"]))
        if row_end < row_start:
            continue
        if row_start > coverage_end:
            return False
        source = source_for_runtime_row(
            "condensate", f"{parent}(l)", liquid
        )
        if source is None:
            source = next(
                (
                    candidate
                    for (table, species, source_range), candidates in by_key.items()
                    for candidate in candidates
                    if table == "condensate"
                    and species == f"{parent}(l)"
                    and candidate.get("runtime_ref") in (None, str(liquid["Ref"]))
                    and source_range[0] <= float(liquid["T_min"])
                    and source_range[1] >= float(liquid["T_max"])
                    and (
                        candidate.get("method") == "fitted"
                        or any(
                            fit_range[0] <= float(liquid["T_min"])
                            and fit_range[1] >= float(liquid["T_max"])
                            for fit_range in candidate.get("fit_intervals_K", [])
                        )
                    )
                ),
                None,
            )
        if source is None:
            return False
        if source.get("extrapolation") is True:
            if source["source_data"] is True:
                source_fit_range = source.get("source_fit_range_K")
                if (
                    source_fit_range is None
                    or source_fit_range[0] != row_start
                    or source_fit_range[1]
                    != source.get("extrapolation_source_limit_K")
                ):
                    return False
            elif source["source_data"] is not False:
                return False
            if source["authority"] == "liquid_from_solid_estimate":
                if source["method"] != "liquid_from_solid_construction":
                    return False
            elif source["method"] not in {
                "generated_constant_cp_extrapolation_fit",
                "integrated_phase_chain_and_supercooled_liquid",
            }:
                return False
            if source["authority"] == "nasa_glenn_fitted":
                if "NASA pure-liquid standard state at 1 atm" not in source.get(
                    "note", ""
                ):
                    return False
            elif source["authority"] == "janaf_fitted":
                if not _one_bar_janaf_source(source["table_id"]):
                    return False
            elif source["authority"] not in {
                "published_fitted", "liquid_from_solid_estimate"
            }:
                return False
            if source["authority"] == "janaf_fitted":
                if not _one_bar_janaf_source(source["table_id"]):
                    return False
            elif source["authority"] == "nasa_glenn_fitted":
                if (
                    "NASA/TP-2002-211556"
                    not in source["source"].get("citation", "")
                    or "NASA pure-liquid standard state at 1 atm"
                    not in source.get("note", "")
                ):
                    return False
            elif source["authority"] in {
                "published_fitted", "liquid_from_solid_estimate"
            }:
                if (
                    source.get("tier") not in {1, 3, 4}
                    or not source.get("source", {}).get("citation")
                ):
                    return False
            else:
                return False
        elif source["authority"] == "janaf_fitted":
            if source["method"] not in {
                "fitted",
                "janaf_anchored_nasa_tail_fit",
            } or not _one_bar_janaf_source(source["table_id"]):
                return False
            if source["method"] == "janaf_anchored_nasa_tail_fit":
                tail_sources = {
                    "PbO": "data-src/nasa-glenn/NG-1801.json",
                    "Cu2O": "data-src/nasa-glenn/NG-1844.json",
                }
                if source.get("tail_source_path") != tail_sources.get(parent):
                    return False
        elif source["authority"] == "nasa_glenn_fitted":
            if (
                source["method"] not in {
                    "fitted", "integrated_phase_chain_and_supercooled_liquid"
                }
                or "NASA pure-liquid standard state at 1 atm"
                not in source.get("note", "")
            ):
                return False
        elif source["authority"] == "estimated_systematic":
            if (
                source.get("method_class") != "estimated_systematic"
                or source.get("method_rule") != "liquid_from_solid"
                or source.get("source_table_id") != "K-012"
            ):
                return False
        elif (
            source["authority"] == "liquid_from_solid_estimate"
            and source["method"] == "measured_liquid_cp_construction"
        ):
            if (
                source.get("runtime_ref") != str(liquid["Ref"])
                or source.get("table_id") != str(liquid["table_id"])
                or source.get("source_table_id") is None
                or source.get("source_path") is None
                or source.get("source_sha256") is None
                or source.get("source_data") is not False
                or float(source.get("Cp_l_J_molK", 0.0)) <= 0.0
                or source.get("fusion_temperature_K")
                != float(liquid["fusion_temperature_K"])
                or not source.get("source", {}).get("citation")
            ):
                return False
        elif source["authority"] in {"published_fitted", "liquid_from_solid_estimate"}:
            method = source["method"]
            if method not in {
                "fitted",
                "integrated_phase_chain_and_supercooled_liquid",
                "fitted_assessed_reaction_function",
            } or not source.get("source", {}).get("citation"):
                return False
            if (
                method == "fitted_assessed_reaction_function"
                and source.get("tier") != 2
            ):
                return False
        elif source["authority"] not in {
            "janaf_transcribed",
            "lam1984_transcribed",
            "lam1987_transcribed",
            "secondary_transcription_unverified_primary",
            "primary_measurement_reanchored",
        } or source["method"] not in {
            "transcribed",
            "transcribed_secondary_unverified_primary",
            "standard_state_reduction",
        }:
            return False
        if source["authority"] == "primary_measurement_reanchored":
            citation_dois = source.get("source", {}).get("doi", [])
            if (
                "10.1021/ja01209a030" not in citation_dois
                or "10.1098/rspa.1965.0176" not in citation_dois
            ):
                return False
        coverage_end = max(coverage_end, row_end)
    return coverage_end >= domain_end


@pytest.mark.slow
def test_status_criteria_and_melt_basis_are_consistent(packaged_gas_pack) -> None:
    expected_elements = {
        "O", "Si", "Mg", "Fe", "Ca", "Al", "Ti", "Na", "K",
        "Cr", "V", "Nb", "Li", "Rb", "Pb", "Ga", "Ge", "B", "In",
        "Cs", "Cu", "Sn",
        "Mn", "Ni", "Co", "P", "S",
        "Zn", "Cd", "Bi", "Te", "Se", "As", "Sb", "Ag", "Mo", "W",
        "Ba", "Sr", "Zr", "Sc", "U", "Th", "Hf", "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd",
        "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Y", "Br", "I", "Cl", "F",
        "H", "C", "N", "Ta", "Be", "Tl",
        "H", "C", "N", "Hg", "Au", "Pd", "Pt", "Ru", "Rh", "Ir", "Os", "Re",
    }
    assert set(ELEMENT_STATUS) == expected_elements
    assert "only a <3-5% abundance upper bound" in ELEMENT_STATUS["Re"]["reason"]
    for element, status in ELEMENT_STATUS.items():
        if element in {"Ca", "Mg", "Sr", "Ba", "Li", "Rb", "Cs"}:
            assert status["halide_gas_channels"]["oxide_parent"]
            assert status["halide_gas_channels"]["species"]
            assert status["halide_gas_channels"]["halogen_activity_required"] is True
    parent_by_element = {
        "Si": "SiO2",
        "Mg": "MgO",
        "Fe": "FeO",
        "Ca": "CaO",
        "Al": "Al2O3",
        "Ti": "TiO2",
        "Na": "Na2O",
        "K": "K2O",
        "Ga": "Ga2O3",
        "Ge": "GeO2",
        "B": "B2O3",
        "In": "In2O3",
        "Te": "TeO2",
        "Se": "SeO2",
        "As": "As2O3",
        "Sb": "Sb2O3",
        "Ag": "Ag2O",
        "Mo": "MoO3",
        "W": "WO3",
        "Ba": "BaO",
        "Sr": "SrO",
        "Zr": "ZrO2",
        "Ni": "NiO",
        "Co": "CoO",
        "U": "UO2",
        "Sc": "Sc2O3",
        "Th": "ThO2",
        "Hf": "HfO2",
        "Ta": "Ta2O5",
        "Be": "BeO",
        "Tl": "Tl2O",
        "Y": "Y2O3",
        "La": "La2O3",
        "Ce": "Ce2O3",
        "Pr": "Pr2O3",
        "Nd": "Nd2O3",
        "Sm": "Sm2O3",
        "Eu": "Eu2O3",
        "Gd": "Gd2O3",
        "Tb": "Tb2O3", "Dy": "Dy2O3", "Ho": "Ho2O3", "Er": "Er2O3",
        "Tm": "Tm2O3", "Yb": "Yb2O3", "Lu": "Lu2O3", "Y": "Y2O3",
    }
    liquid_by_element = {
        **parent_by_element,
        "P": "P2O5",
        "Cr": "Cr2O3",
        "V": "V2O3",
        "Nb": "NbO2",
        "Li": "Li2O",
        "Rb": "Rb2O",
        "Pb": "PbO",
        "Ga": "Ga2O3",
        "Ge": "GeO2",
        "B": "B2O3",
        "In": "In2O3",
        "Cs": "Cs2O",
        "Cu": "Cu2O",
        "Sn": "SnO",
        "Zn": "ZnO",
        "Cd": "CdO",
        "Bi": "Bi2O3",
        "Te": "TeO2",
        "Se": "SeO2",
        "As": "As2O3",
        "Sb": "Sb2O3",
        "Ag": "Ag2O",
        "Mn": "MnO",
        "Mo": "MoO3",
        "W": "WO3",
        "Ba": "BaO",
        "Sr": "SrO",
        "Zr": "ZrO2",
        "Ni": "NiO",
        "Co": "CoO",
        "U": "UO2",
        "Th": "ThO2",
        "Hf": "HfO2",
    }
    gas_parent_by_element = {
        "S": "S2", "Br": "Br2", "I": "I2", "Cl": "Cl2", "F": "F2",
        "H": "H2", "C": "C(cr)", "N": "N2",
        "Hg": "Hg", "Au": "Au", "Pd": "Pd", "Pt": "Pt", "Ru": "Ru", "Rh": "Rh",
            "Ir": "Ir", "Os": "Os", "Re": "Re",
    }
    melt = evaluate_imcc(README_BASALT, 1800.0, basis_type="wt")
    parent_oxides = set(melt.parent_oxides)
    gas_pack = packaged_gas_pack
    measured_ions = _ion_bound_maxima()
    source_candidates = _neutral_oxide_sources()
    recorded_candidates = {
        (table_id, element, species)
        for element, status in ELEMENT_STATUS.items()
        for table_id, species in status["c2_candidates"]
    }
    assert {
        (table_id, element, species)
        for table_id, (element, species) in source_candidates.items()
    } == recorded_candidates
    evaluated_c2_species = _evaluated_public_c2_species(
        source_candidates, gas_pack
    )
    screened_c2_ratios = _assert_c2_candidate_coverage(
        source_candidates, ELEMENT_STATUS, evaluated_c2_species, gas_pack
    )
    assert not any("+" in species for species in IMCC_GAS_CHANNEL_SPECIES)

    for element, status in ELEMENT_STATUS.items():
        assert set(status["criteria"]) == {"C1", "C2", "C3", "C4"}
        parent = parent_by_element.get(element)
        c1 = (
            parent is not None
            and parent in parent_oxides
            and math.isfinite(melt.activity(parent))
        )
        assert status["criteria"]["C1"] is c1
        c2 = all(
            species in IMCC_GAS_CHANNEL_SPECIES
            or (
                screened_c2_ratios.get((element, species), math.inf) < 1.0e-4
            )
            for _table_id, species in status["c2_candidates"]
        )
        assert status["criteria"]["C2"] is c2
        ion_bound = measured_ions.get(element)
        c3 = ion_bound is not None and ion_bound["max_ratio"] < 1.0e-4
        if element == "O":
            assert status["status"] == "input (fO2 pinned)"
            assert status["criteria"]["C1"] is False
            assert status["criteria"]["C3"] is False
            assert status["criteria"]["C4"] is False
        else:
            assert status["criteria"]["C3"] is c3
        c4 = _c4_rows_cover_domain(
            element, liquid_by_element, gas_pack, gas_parent_by_element
        )
        assert status["criteria"]["C4"] is c4, element
        assert status["validation"] in {"validated", "unvalidated"}
        assert status["status"] in {
            "input (fO2 pinned)",
            "complete",
            "complete-except-ions",
            "gas-complete-melt-pending",
            "gas-partial",
        }
        assert status["reason"] and "\n" not in status["reason"]
        if element != "O":
            assert status["status"] == _status_is_complete(status), element


def test_re_and_os_metal_parents_cover_c4(packaged_gas_pack) -> None:
    assert ELEMENT_STATUS["Re"]["criteria"]["C4"] is True
    assert ELEMENT_STATUS["Os"]["criteria"]["C4"] is True
    pack = packaged_gas_pack
    assert _c4_rows_cover_domain(
        "Re", {}, pack, {"Re": "Re"}
    )
    assert _c4_rows_cover_domain(
        "Os", {}, pack, {"Os": "Os"}
    )


def test_robie_hemingway_element_tables_are_in_the_crystal_inventory() -> None:
    source = json.loads(
        (
            ROOT / "data-src" / "robie-hemingway-1995-usgs-b2131"
            / "crystal-tables.json"
        ).read_text(encoding="utf-8")
    )
    table_pages = {
        int(phase["printed_page"])
        for phase in source["phases"]
        if phase["id"] in {
            "perovskite-table", "silver-fcc", "thorium-alpha",
            "thorium-beta", "uranium-alpha", "uranium-beta", "uranium-gamma",
            "uranium-liquid", "arsenic-rhombohedral", "cerium-alpha",
            "cerium-beta", "cerium-liquid", "antimony-rhombohedral",
            "antimony-liquid", "tin-crystals", "tin-liquid",
            "tellurium-crystals", "tellurium-liquid",
        }
    }

    assert table_pages == {67, 69, 80, 106, 109, 111, 112, 114, 232}
    assert {
        f"USGS-B2131-p{page}" for page in table_pages
    } <= RH_CRYSTAL_TABLE_IDS


def test_robie_hemingway_carbonate_tables_are_in_the_crystal_inventory() -> None:
    source = json.loads(
        (
            ROOT / "data-src" / "robie-hemingway-1995-usgs-b2131"
            / "crystal-tables.json"
        ).read_text(encoding="utf-8")
    )
    expected_pages = {
        "calcite": 268,
        "dolomite": 269,
        "siderite": 270,
        "magnesite": 271,
    }
    actual_pages = {
        phase["id"]: int(phase["printed_page"])
        for phase in source["phases"]
        if phase["id"] in expected_pages
    }

    assert actual_pages == expected_pages
    assert {
        f"USGS-B2131-p{page}" for page in actual_pages.values()
    } <= RH_CRYSTAL_TABLE_IDS


def test_subsolidus_janaf_tables_are_in_the_source_inventory() -> None:
    yaml_table_ids = {path.stem for path in JANAF_DATA.glob("*.yaml")}
    assert {"Ca-027", "Mg-008"} <= JANAF_CRYSTAL_YAML_TABLE_IDS
    assert {"C-095"} <= JANAF_SUBSOLIDUS_YAML_TABLE_IDS
    assert JANAF_CRYSTAL_YAML_TABLE_IDS <= yaml_table_ids
    assert JANAF_SUBSOLIDUS_YAML_TABLE_IDS <= yaml_table_ids


def test_janaf_liquid_species_tables_are_in_the_element_inventory() -> None:
    data = json.loads(
        (
            ROOT / "src" / "openimcc" / "data" / "diagnostics"
            / "janaf-liquid-species.json"
        ).read_text(encoding="utf-8")
    )
    table_ids = {row["table_id"] for row in data["rows"]}

    assert table_ids == {
        "Al-001", "Pb-001", "Ba-001", "Mg-001", "K-001", "Zn-001",
        "Mn-004", "O-085", "Sr-001", "S-001",
        "Na-003", "Ga-003", "Ca-004", "Li-003", "Cu-003", "Si-003",
        "Br-039", "Ni-003", "Fe-006", "Co-003", "I-025", "Ti-004",
        "Cl-094", "F-034", "Na-024", "H-063", "H-075", "Cl-162",
        "B-126", "F-152", "C-146", "H-086",
    }
    assert table_ids <= (
        JANAF_CRYSTAL_TABLE_IDS
        | JANAF_CRYSTAL_YAML_TABLE_IDS
        | JANAF_SUBSOLIDUS_YAML_TABLE_IDS
        | JANAF_LIQUID_TABLE_IDS
    )


def test_robie_hemingway_silicate_tables_are_in_the_crystal_inventory() -> None:
    source = json.loads(
        (
            ROOT / "data-src" / "robie-hemingway-1995-usgs-b2131"
            / "crystal-tables.json"
        ).read_text(encoding="utf-8")
    )
    expected_pages = {315, 327, 383, 384, 385}
    table_pages = {
        int(phase["printed_page"])
        for phase in source["phases"]
        if phase["id"] in {
            "rankinite", "pyrophyllite", "margarite", "prehnite", "zoisite",
        }
    }

    assert table_pages == expected_pages
    assert {
        f"USGS-B2131-p{page}" for page in table_pages
    } <= RH_CRYSTAL_TABLE_IDS


def test_robie_hemingway_salt_and_sulfide_tables_are_in_the_crystal_inventory() -> None:
    source = json.loads(
        (
            ROOT / "data-src" / "robie-hemingway-1995-usgs-b2131"
            / "crystal-tables.json"
        ).read_text(encoding="utf-8")
    )
    expected_pages = {141, 278, 281}
    table_pages = {
        int(phase["printed_page"])
        for phase in source["phases"]
        if phase["id"] in {
            "niter-orthorhombic", "niter-rhombohedral", "soda-niter-alpha",
            "herzenbergite-orthorhombic", "herzenbergite-cubic",
        }
    }

    assert table_pages == expected_pages
    assert {
        f"USGS-B2131-p{page}" for page in table_pages
    } <= RH_CRYSTAL_TABLE_IDS


def test_roadmap_status_table_matches_element_status() -> None:
    roadmap = (ROOT / "docs" / "project" / "ROADMAP.md").read_text(encoding="utf-8")
    rows = {}
    in_table = False
    for line in roadmap.splitlines():
        if line == "| Element | Status | C1 | C2 | C3 | C4 | Validation | Reason |":
            in_table = True
            continue
        if in_table and line.startswith("| ---"):
            continue
        if in_table and line.startswith("| "):
            values = [part.strip() for part in line.strip("|").split("|")]
            if len(values) == 8:
                rows[values[0]] = values[1:]
        elif in_table:
            break
    assert set(rows) == set(ELEMENT_STATUS)
    for element, status in ELEMENT_STATUS.items():
        values = rows[element]
        c3 = status.get("c3_ion_bound", {})
        criteria = [
            "n/a" if element == "O" and criterion in {"C1", "C3", "C4"}
            else "yes" if status["criteria"][criterion]
            else "no"
            for criterion in ("C1", "C2", "C3", "C4")
        ]
        if c3.get("status") == "not computed":
            criteria[2] = c3["reason"]
        elif c3.get("status") == "declined":
            criteria[2] = "declined"
        assert values == [
            status["status"],
            *criteria,
            status["validation"],
            status["reason"],
        ]
    assert "fitted over 1200-3000 K" in ELEMENT_STATUS["Mn"]["reason"]
    assert "within the fitted interval" in ELEMENT_STATUS["Mn"]["reason"]
    assert "1.621e-7 (2800 K, 1e-4; within the 1200-3000 K fitted interval)" in roadmap


def test_species_coverage_assets_and_data_are_current() -> None:
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "tools" / "render_species_coverage.py"),
            "--check",
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "species coverage assets and per-element data are current" in result.stdout
