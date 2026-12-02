"""Computed species-coverage data used by the coverage document and figure."""

from __future__ import annotations

import csv

from openimcc.gas_data import ELEMENT_STATUS
from tools.render_species_coverage import (
    GAS_TABLE,
    SYMBOLS,
    _formula_from_species_name,
    _parse_formula,
    coverage_data,
)


def test_coverage_data_tracks_source_species_roles_and_totals() -> None:
    result = coverage_data()
    elements = result["elements"]
    totals = result["totals"]

    assert tuple(elements) == tuple(SYMBOLS)
    assert len(elements) == 118
    assert elements["Si"]["melt_role"] == "major_melt_parent"
    assert elements["P"]["melt_role"] == "candidate_parent_only"
    assert elements["Cr"]["melt_role"] == "trace_melt_component"
    assert elements["Br"]["melt_role"] == "gas_phase_only"
    assert elements["Og"]["melt_role"] == "not_covered"

    iron = elements["Fe"]
    assert iron["oxide_count"] == len(iron["oxide_species"])
    assert {"FeO(l)", "FeO(g)", "Fe2O3(l)", "Fe2O3(cr)"} <= set(
        iron["oxide_species"]
    )
    assert {0, 2, 3} <= set(iron["oxidation_states"])
    assert "CaTiO3(cr)" in elements["Ti"]["oxide_species"]
    assert "CaTiSiO5(l)" in elements["Ti"]["oxide_species"]
    assert "CaCO3(cr)" not in elements["Ca"]["oxide_species"]
    assert "K2SO4(cr)" not in elements["K"]["oxide_species"]
    assert "NOBr(g)" not in elements["Br"]["oxide_species"]
    assert "POBr3(g)" not in elements["Br"]["oxide_species"]
    assert "COCl2(g)" not in elements["C"]["oxide_species"]
    assert "F2O(g)" not in elements["F"]["oxide_species"]

    source_gas_species: set[str] = set()
    source_gas_elements = {symbol: set() for symbol in SYMBOLS}
    source_opt_in_species: set[str] = set()
    with GAS_TABLE.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["state"] != "g":
                continue
            name = row["species_name"]
            formula = _formula_from_species_name(name)
            if formula == "e-" or formula.endswith(("+", "-")):
                source_opt_in_species.add(name)
                continue
            source_gas_species.add(name)
            for element in _parse_formula(formula, GAS_TABLE.name):
                source_gas_elements[element].add(name)

    assert totals["neutral_gas_species"] == len(source_gas_species)
    assert totals["opt_in_ions_and_electrons"] == len(source_opt_in_species)
    assert all(
        elements[symbol]["gas_species_count"] == len(source_gas_elements[symbol])
        for symbol in SYMBOLS
    )

    assert totals["covered_elements"] == sum(
        bool(record["covered"]) for record in elements.values()
    )
    assert totals["distinct_oxide_species"] == len(
        {species for record in elements.values() for species in record["oxide_species"]}
    )
    assert totals["multi_valence_elements"] == sum(
        len(record["oxidation_states"]) > 1 for record in elements.values()
    )
    assert totals["scored_elements"] == sum(
        record["scored"] for record in elements.values()
    )
    assert all(
        elements[symbol]["scored"]
        == (
            ELEMENT_STATUS.get(symbol, {}).get("status") == "complete"
            and ELEMENT_STATUS.get(symbol, {}).get("validation") == "validated"
        )
        for symbol in SYMBOLS
    )
