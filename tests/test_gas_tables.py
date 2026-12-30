"""Data-source, provenance, fit, and cross-check gates for the gas tables."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
import re
import struct
import subprocess
import sys
from collections import Counter
from dataclasses import FrozenInstanceError, replace
from decimal import Decimal, ROUND_HALF_UP
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from tools import build_gas_tables
from openimcc import default_gas_channels, species_thermo
from openimcc.gas import (
    _GAS_IONIZATION_PAIRS,
    _GAS_PROVENANCE_AUTHORITY,
    _OXIDE_PROVENANCE_AUTHORITY,
    _OXIDE_SOURCE_TABLE_IDS,
    _formula_atoms,
    ImccGasTemperatureOutsideDomainError,
    IMCC_GAS_CHANNEL_SPECIES,
    IMCC_SF04_WORKBOOK_GRID_K,
    R_J_MOL_K,
    _SF04_REACTIONS,
    SpeciesThermo,
    _default_reactions,
    evaluate_gas,
    _janaf_gibbs,
    _lamor_gibbs,
    _nearest_interval_row,
    load_gas_datapack,
)


ROOT = Path(__file__).resolve().parents[1]
GAS_DATA = ROOT / "src" / "openimcc" / "data" / "gas"
LEGACY_JANAF_CONDENSATE = GAS_DATA / "condensate-sio2-na2o-janaf-legacy.csv"
JANAF_DATA = ROOT / "data-src" / "janaf"
NASA_DATA = ROOT / "data-src" / "nasa-glenn"
PUBLISHED_DATA = ROOT / "data-src" / "published-thermo"
LH84_DATA = ROOT / "data-src" / "lh84"
LH87_DATA = ROOT / "data-src" / "lh87"
PROVENANCE_PATH = GAS_DATA / "PROVENANCE.yaml"
_GAS_PACK_V2_SPECIES = frozenset(
    f"{formula}(g)"
    for formula, _table_id in build_gas_tables.GAS_PACK_V2_JANAF_TEXT_SOURCES
) | frozenset(
    f"{formula}(g)"
    for formula, *_rest in build_gas_tables.GAS_PACK_V2_JANAF_YAML_SOURCES
)
_GAS_PACK_V2_SOURCE_PATHS = frozenset(
    f"data-src/janaf/{table_id}.txt"
    for _formula, table_id in build_gas_tables.GAS_PACK_V2_JANAF_TEXT_SOURCES
) | frozenset(
    f"data-src/janaf/{table_id}.yaml"
    for _formula, table_id, *_rest in build_gas_tables.GAS_PACK_V2_JANAF_YAML_SOURCES
)

# Exact compilation values present in the shipped gas and parent provenance.
_COMPILATION_CLASS_BY_SOURCE_FILE = {
    'al-005.yaml': 'JANAF',
    'al-007.txt': 'JANAF',
    'al-074.yaml': 'JANAF',
    'al-076.txt': 'JANAF',
    'al-077.yaml': 'JANAF',
    'al-078.txt': 'JANAF',
    'al-080.yaml': 'JANAF',
    'al-092.yaml': 'JANAF',
    'al-094.yaml': 'JANAF',
    'al-100.yaml': 'JANAF',
    'b-005.txt': 'JANAF',
    'b-006.txt': 'JANAF',
    'b-007.txt': 'JANAF',
    'b-078.txt': 'JANAF',
    'b-079.txt': 'JANAF',
    'b-080.txt': 'JANAF',
    'b-093.txt': 'JANAF',
    'b-094.txt': 'JANAF',
    'b-096.txt': 'JANAF',
    'b-098.txt': 'JANAF',
    'ba-005.yaml': 'JANAF',
    'ba-006.yaml': 'JANAF',
    'ba-007.yaml': 'JANAF',
    'ba-011.yaml': 'JANAF',
    'ba-012.yaml': 'JANAF',
    'ba-016.yaml': 'JANAF',
    'ba-017.yaml': 'JANAF',
    'ba-022.yaml': 'JANAF',
    'ba-029.yaml': 'JANAF',
    'ba-033.yaml': 'JANAF',
    'ba-035.yaml': 'JANAF',
    'ba-037.yaml': 'JANAF',
    'bismuth-ion-sources.json': 'other',
    'br-001.yaml': 'JANAF',
    'br-004.yaml': 'JANAF',
    'br-010.yaml': 'JANAF',
    'br-018.yaml': 'JANAF',
    'br-022.yaml': 'JANAF',
    'br-023.yaml': 'JANAF',
    'br-030.yaml': 'JANAF',
    'br-034.yaml': 'JANAF',
    'br-040.yaml': 'JANAF',
    'br-044.yaml': 'JANAF',
    'br-055.yaml': 'JANAF',
    'br-056.yaml': 'JANAF',
    'br-060.yaml': 'JANAF',
    'br-064.yaml': 'JANAF',
    'br-073.yaml': 'JANAF',
    'br-092.yaml': 'JANAF',
    'burcat-au-minus.json': 'other',
    'burcat-au-plus.json': 'other',
    'burcat-au.json': 'other',
    'burcat-hg.json': 'other',
    'burcat-ir.json': 'other',
    'burcat-os.json': 'other',
    'burcat-pd-plus.json': 'other',
    'burcat-pd.json': 'other',
    'burcat-pt-minus.json': 'other',
    'burcat-pt-plus.json': 'other',
    'burcat-pt.json': 'other',
    'burcat-th-plus.json': 'other',
    'c-002.yaml': 'JANAF',
    'c-093.yaml': 'JANAF',
    'c-095.yaml': 'JANAF',
    'ca-006.yaml': 'JANAF',
    'ca-007.yaml': 'JANAF',
    'ca-008.yaml': 'JANAF',
    'ca-012.yaml': 'JANAF',
    'ca-013.yaml': 'JANAF',
    'ca-017.yaml': 'JANAF',
    'ca-022.yaml': 'JANAF',
    'ca-026.yaml': 'JANAF',
    'ca-028.yaml': 'JANAF',
    'ca-030.yaml': 'JANAF',
    'ce.json': 'Konings',
    'cl-001.yaml': 'JANAF',
    'cl-008.yaml': 'JANAF',
    'cl-026.yaml': 'JANAF',
    'cl-039.yaml': 'JANAF',
    'cl-044.yaml': 'JANAF',
    'cl-049.yaml': 'JANAF',
    'cl-056.yaml': 'JANAF',
    'cl-069.yaml': 'JANAF',
    'cl-073.yaml': 'JANAF',
    'cl-078.yaml': 'JANAF',
    'cl-091.yaml': 'JANAF',
    'cl-092.yaml': 'JANAF',
    'cl-096.yaml': 'JANAF',
    'cl-098.yaml': 'JANAF',
    'cl-122.yaml': 'JANAF',
    'cl-150.yaml': 'JANAF',
    'co-005.yaml': 'JANAF',
    'co-006.yaml': 'JANAF',
    'co-007.yaml': 'JANAF',
    'constructed-ion-sources.json': 'other',
    'cr-005.yaml': 'JANAF',
    'cr-007.txt': 'JANAF',
    'cr-010.yaml': 'JANAF',
    'cr-011.yaml': 'JANAF',
    'cr-012.yaml': 'JANAF',
    'cr-015.yaml': 'JANAF',
    'crystal-thermochemistry.json': 'TSIV',
    'cs-005.txt': 'JANAF',
    'cs-006.txt': 'JANAF',
    'cs-007.txt': 'JANAF',
    'cs-011.yaml': 'JANAF',
    'cs-017.txt': 'JANAF',
    'cs-019.yaml': 'JANAF',
    'cs-021.txt': 'JANAF',
    'cu-005.txt': 'JANAF',
    'cu-006.txt': 'JANAF',
    'cu-007.txt': 'JANAF',
    'cu-016.txt': 'JANAF',
    'cu-018.txt': 'JANAF',
    'cu-020.txt': 'JANAF',
    'd-020.txt': 'JANAF',
    'dy.json': 'Konings',
    'er.json': 'Konings',
    'eu.json': 'Konings',
    'f-001.yaml': 'JANAF',
    'f-005.yaml': 'JANAF',
    'f-020.yaml': 'JANAF',
    'f-024.yaml': 'JANAF',
    'f-026.yaml': 'JANAF',
    'f-036.yaml': 'JANAF',
    'f-049.yaml': 'JANAF',
    'f-054.yaml': 'JANAF',
    'f-069.yaml': 'JANAF',
    'f-071.yaml': 'JANAF',
    'f-075.yaml': 'JANAF',
    'f-082.yaml': 'JANAF',
    'f-105.yaml': 'JANAF',
    'f-129.yaml': 'JANAF',
    'fe-008.yaml': 'JANAF',
    'fe-010.txt': 'JANAF',
    'fe-021.yaml': 'JANAF',
    'ga-005.txt': 'JANAF',
    'ga-006.txt': 'JANAF',
    'ga-007.txt': 'JANAF',
    'gd.json': 'Konings',
    'h-001.yaml': 'JANAF',
    'h-005.yaml': 'JANAF',
    'h-038.yaml': 'JANAF',
    'h-050.yaml': 'JANAF',
    'h-064.yaml': 'JANAF',
    'hf-006.txt': 'JANAF',
    'hf-007.txt': 'JANAF',
    'hf-008.txt': 'JANAF',
    'hg-004.txt': 'JANAF',
    'ho.json': 'Konings',
    'i-001.yaml': 'JANAF',
    'i-007.yaml': 'JANAF',
    'i-011.yaml': 'JANAF',
    'i-012.yaml': 'JANAF',
    'i-020.yaml': 'JANAF',
    'i-027.yaml': 'JANAF',
    'i-028.yaml': 'JANAF',
    'i-029.yaml': 'JANAF',
    'i-033.yaml': 'JANAF',
    'i-044.yaml': 'JANAF',
    'ivtan-table-264.json': 'TSIV',
    'jung-hudon-p2o5.json': 'JANAF',
    'k-005.yaml': 'JANAF',
    'k-006.txt': 'JANAF',
    'k-007.txt': 'JANAF',
    'k-008.yaml': 'JANAF',
    'k-009.txt': 'JANAF',
    'k-011.yaml': 'JANAF',
    'k-012.yaml': 'JANAF',
    'kelley-1960-sbo.json': 'Pankratz',
    'la.json': 'Konings',
    'li-005.txt': 'JANAF',
    'li-006.txt': 'JANAF',
    'li-007.txt': 'JANAF',
    'li-011.txt': 'JANAF',
    'li-012.txt': 'JANAF',
    'li-015.txt': 'JANAF',
    'li-017.txt': 'JANAF',
    'li-019.txt': 'JANAF',
    'lu.json': 'Konings',
    'mg-005.yaml': 'JANAF',
    'mg-009.yaml': 'JANAF',
    'mg-011.yaml': 'JANAF',
    'mn-005.yaml': 'JANAF',
    'mn-006.yaml': 'JANAF',
    'mo-005.yaml': 'JANAF',
    'mo-006.yaml': 'JANAF',
    'mo-007.yaml': 'JANAF',
    'mo-008.yaml': 'JANAF',
    'mo-010.yaml': 'JANAF',
    'mo-015.yaml': 'JANAF',
    'mo-017.yaml': 'JANAF',
    'n-002.yaml': 'JANAF',
    'n-005.yaml': 'JANAF',
    'n-007.yaml': 'JANAF',
    'n-023.yaml': 'JANAF',
    'na-005.yaml': 'JANAF',
    'na-006.txt': 'JANAF',
    'na-007.txt': 'JANAF',
    'na-008.yaml': 'JANAF',
    'na-009.txt': 'JANAF',
    'na-011.yaml': 'JANAF',
    'na-012.yaml': 'JANAF',
    'na-013.yaml': 'JANAF',
    'nb-005.yaml': 'JANAF',
    'nb-007.txt': 'JANAF',
    'nb-011.yaml': 'JANAF',
    'nb-013.yaml': 'JANAF',
    'nb-015.yaml': 'JANAF',
    'nd.json': 'Konings',
    'ng-0074.json': 'NASA',
    'ng-0085.json': 'NASA',
    'ng-0086.json': 'NASA',
    'ng-0185.json': 'NASA',
    'ng-0200.json': 'NASA',
    'ng-0205.json': 'NASA',
    'ng-0208.json': 'NASA',
    'ng-0210.json': 'NASA',
    'ng-0211.json': 'NASA',
    'ng-0212.json': 'NASA',
    'ng-0511.json': 'NASA',
    'ng-0515.json': 'NASA',
    'ng-0524.json': 'NASA',
    'ng-0528.json': 'NASA',
    'ng-0760.json': 'NASA',
    'ng-0831.json': 'NASA',
    'ng-0832.json': 'NASA',
    'ng-0833.json': 'NASA',
    'ng-0834.json': 'NASA',
    'ng-0893.json': 'NASA',
    'ng-0904.json': 'NASA',
    'ng-0905.json': 'NASA',
    'ng-0926.json': 'NASA',
    'ng-1018.json': 'NASA',
    'ng-1019.json': 'NASA',
    'ng-1020.json': 'NASA',
    'ng-1022.json': 'NASA',
    'ng-1030.json': 'NASA',
    'ng-1031.json': 'NASA',
    'ng-1032.json': 'NASA',
    'ng-1033.json': 'NASA',
    'ng-1074.json': 'NASA',
    'ng-1087.json': 'NASA',
    'ng-1088.json': 'NASA',
    'ng-1090.json': 'NASA',
    'ng-1092.json': 'NASA',
    'ng-1206.json': 'NASA',
    'ng-1224.json': 'NASA',
    'ng-1230.json': 'NASA',
    'ng-1235.json': 'NASA',
    'ng-12403.json': 'NASA',
    'ng-12434.json': 'NASA',
    'ng-1258.json': 'NASA',
    'ng-12662.json': 'NASA',
    'ng-1276.json': 'NASA',
    'ng-1329.json': 'NASA',
    'ng-1352.json': 'NASA',
    'ng-1841.json': 'NASA',
    'ng-1842.json': 'NASA',
    'ng-1843.json': 'NASA',
    'ng-1845.json': 'NASA',
    'ng-1846.json': 'NASA',
    'ng-1847.json': 'NASA',
    'ng-1848.json': 'NASA',
    'ng-1849.json': 'NASA',
    'ng-1857.json': 'NASA',
    'ng-1977.json': 'NASA',
    'ng-4060.json': 'NASA',
    'ng-4071.json': 'NASA',
    'ng-5066.json': 'NASA',
    'ng-5178.json': 'NASA',
    'ng-5186.json': 'NASA',
    'ng-5197.json': 'NASA',
    'ng-5331.json': 'NASA',
    'ng-5339.json': 'NASA',
    'ng-6005.json': 'NASA',
    'ng-6131.json': 'NASA',
    'ng-6243.json': 'NASA',
    'ng-beo-l-1352.json': 'NASA',
    'ni-005.yaml': 'JANAF',
    'ni-006.yaml': 'JANAF',
    'ni-007.yaml': 'JANAF',
    'nureg-cr-4308-teo.json': 'other',
    'o-001.yaml': 'JANAF',
    'o-003.txt': 'JANAF',
    'o-004.yaml': 'JANAF',
    'o-007.txt': 'JANAF',
    'o-009.txt': 'JANAF',
    'o-010.yaml': 'JANAF',
    'o-011.yaml': 'JANAF',
    'o-012.yaml': 'JANAF',
    'o-014.yaml': 'JANAF',
    'o-016.yaml': 'JANAF',
    'o-017.yaml': 'JANAF',
    'o-022.yaml': 'JANAF',
    'o-026.yaml': 'JANAF',
    'o-027.yaml': 'JANAF',
    'o-028.yaml': 'JANAF',
    'o-029.yaml': 'JANAF',
    'o-031.txt': 'JANAF',
    'o-032.yaml': 'JANAF',
    'o-034.yaml': 'JANAF',
    'o-035.yaml': 'JANAF',
    'o-038.yaml': 'JANAF',
    'o-040.yaml': 'JANAF',
    'o-041.yaml': 'JANAF',
    'o-044.yaml': 'JANAF',
    'o-046.yaml': 'JANAF',
    'o-048.yaml': 'JANAF',
    'o-053.yaml': 'JANAF',
    'o-055.yaml': 'JANAF',
    'o-058.yaml': 'JANAF',
    'o-063.yaml': 'JANAF',
    'o-066.yaml': 'JANAF',
    'o-068.yaml': 'JANAF',
    'o-076.yaml': 'JANAF',
    'o-078.yaml': 'JANAF',
    'o-087.yaml': 'JANAF',
    'o-088.yaml': 'JANAF',
    'o-092.yaml': 'JANAF',
    'o-093.yaml': 'JANAF',
    'o-095.yaml': 'JANAF',
    'o-096.yaml': 'JANAF',
    'p-008.yaml': 'JANAF',
    'p-011.yaml': 'JANAF',
    'p-012.yaml': 'JANAF',
    'p-013.yaml': 'JANAF',
    'pankratz-bulletin-672.json': 'Pankratz',
    'pankratz-bulletin-677-re.json': 'Pankratz',
    'pankratz-bulletin-696.json': 'Pankratz',
    'pankratz-hf.json': 'Pankratz',
    'pankratz-rh.json': 'Pankratz',
    'pankratz-ru.json': 'Pankratz',
    'pb-005.txt': 'JANAF',
    'pb-006.txt': 'JANAF',
    'pb-007.txt': 'JANAF',
    'pedley-marshall-1983-yo.json': 'other',
    'pr.json': 'Konings',
    'rb-005.txt': 'JANAF',
    'rb-006.txt': 'JANAF',
    'rb-007.txt': 'JANAF',
    's-006.yaml': 'JANAF',
    's-012.yaml': 'JANAF',
    's-016.yaml': 'JANAF',
    's-017.yaml': 'JANAF',
    's-018.yaml': 'JANAF',
    's-019.yaml': 'JANAF',
    's-020.yaml': 'JANAF',
    's-021.yaml': 'JANAF',
    'si-005.yaml': 'JANAF',
    'si-007.txt': 'JANAF',
    'si-008.yaml': 'JANAF',
    'si-009.yaml': 'JANAF',
    'sm.json': 'Konings',
    'sr-006.yaml': 'JANAF',
    'sr-007.yaml': 'JANAF',
    'ta-005.yaml': 'JANAF',
    'tb.json': 'Konings',
    'ti-006.yaml': 'JANAF',
    'ti-008.txt': 'JANAF',
    'tm.json': 'Konings',
    'tsiv-table-1334.json': 'TSIV',
    'tsiv-table-1335.json': 'TSIV',
    'tsiv-table-1436.json': 'TSIV',
    'tsiv-table-1603.json': 'TSIV',
    'tsiv-table-2026.json': 'TSIV',
    'v-005.yaml': 'JANAF',
    'v-007.txt': 'JANAF',
    'w-005.yaml': 'JANAF',
    'w-006.yaml': 'JANAF',
    'w-007.yaml': 'JANAF',
    'yb.json': 'Konings',
    'zn-005.txt': 'JANAF',
    'zn-006.txt': 'JANAF',
    'zn-007.txt': 'JANAF',
    'zr-006.yaml': 'JANAF',
    'zr-007.yaml': 'JANAF',
    'zr-008.yaml': 'JANAF',
}
_COMPILATION_CLASS_BY_MISSING_SOURCE_IDENTITY = {
    ('primary_measurement_reanchored', '', ''): 'JANAF',
    ('published_fitted', 'lh87', 'lh87'): 'other',
    ('published_fitted', 'nasa-tn-d-7123', 'nasa-tn-d-7123'): 'NASA',
}


def _compilation(row: dict[str, object]) -> str:
    source_path = row.get("source_path")
    if source_path:
        if str(source_path) in _GAS_PACK_V2_SOURCE_PATHS:
            return "JANAF"
        return _COMPILATION_CLASS_BY_SOURCE_FILE.get(
            Path(str(source_path)).name.casefold(), "other"
        )
    identity = tuple(
        str(row.get(key) or "").casefold()
        for key in ("authority", "table_id", "source_table_id")
    )
    return _COMPILATION_CLASS_BY_MISSING_SOURCE_IDENTITY.get(identity, "other")

_BASE_INTERVAL_1_SHA256 = "aa46b44c69f6f226f4a18841ae0faf3951c2bf4f0073ed81eab61cd27104884f"
_PROMOTED_CONDENSATE_BASELINE_ROW_KEYS = {
    ("Na2O(l)", "l", "1200", "1500", "Na-013", None),
    ("Na2O(l)", "l", "1500", "3000", "Na-013", None),
    ("SiO2(l)", "l", "1200", "1500", "O-038-SC-CP", None),
    ("SiO2(l)", "l", "1500", "1800", "O-038-SC-CP", None),
    ("SiO2(l)", "l", "1800", "3000", "O-038", None),
}
_PROMOTED_CONDENSATE_ROW_COUNT = 12
_PROMOTED_CONDENSATE_ROWS_SHA256 = (
    "073cde20a3b85c5257e2b6cf4df33af130479739883d41a25107c8aa7752de3a"
)
_ION_GAS_PROVENANCE_SPECIES = tuple(
    source[0]
    for source in (
        *build_gas_tables.ION_GAS_TEXT_SOURCES,
        *build_gas_tables.ION_GAS_YAML_SOURCES,
        *build_gas_tables.TRACE_ION_GAS_TEXT_SOURCES,
        *build_gas_tables.TRACE_ION_GAS_NASA_SOURCES,
        *build_gas_tables.TRACE_ION_GAS_BURCAT_SOURCES,
        *build_gas_tables.TRACE_ION_PUBLISHED_SOURCES,
        *build_gas_tables.TRACE_ION_NASA_SOURCES,
        *build_gas_tables.TRACE_ION_GAS_YAML_SOURCES,
        *build_gas_tables.CONSTRUCTED_SAHA_ION_SOURCES,
    )
)

GAS_TABLE_IDS = {
    "Na": "Na-005",
    "K": "K-005",
    "SiO": "O-012",
    "Fe": "Fe-008",
    "FeO": "Fe-021",
    "Mg": "Mg-005",
    "MgO": "Mg-011",
    "SiO2": "O-040",
    "O": "O-001",
    "AlO": "Al-074",
    "AlO2": "Al-077",
    "Al2O": "Al-092",
    "Al2O2": "Al-094",
    "Na2": "Na-011",
    "NaO": "Na-008",
    "K2": "K-011",
    "KO": "K-008",
    "Si": "Si-005",
    "Al": "Al-005",
    "CaO": "Ca-030",
    "Ca": "Ca-006",
    "O2": "O-029",
    "Ti": "Ti-006",
    "TiO": "O-022",
    "TiO2": "O-046",
    "Al2": "Al-080",
    "Si2": "Si-008",
    "Si3": "Si-009",
    "Cr": "Cr-005",
    "CrO": "Cr-010",
    "CrO2": "Cr-011",
    "CrO3": "Cr-012",
    "V": "V-005",
    "VO": "O-026",
    "VO2": "O-076",
    "Nb": "Nb-005",
    "NbO": "Nb-011",
    "NbO2": "Nb-015",
    "Ta": "Ta-005",
    "TaO": "O-017",
    "TaO2": "O-041",
    "Mn": "Mn-005",
    "Ni": "Ni-005",
    "Co": "Co-005",
    "P": "P-008",
    "P2": "P-012",
    "P4": "P-013",
    "PO": "O-004",
    "PO2": "O-032",
    "P4O6": "O-087",
    "P4O10": "O-095",
    "PS": "P-011",
    "S": "S-006",
    "S2": "S-012",
    "S3": "S-016",
    "S4": "S-017",
    "S5": "S-018",
    "S6": "S-019",
    "S7": "S-020",
    "S8": "S-021",
    "SO": "O-010",
    "SSO": "O-011",
    "SO2": "O-034",
    "SO3": "O-058",
}

NASA_TABLE_IDS = {"Na2O": "NG-0905", "K2O": "NG-0760"}

PARENT_TABLE_IDS = {
    "Na2O": "Na-013",
    "K2O": "K-012",  # JANAF has crystal K2O; the liquid row uses its construction.
    "MgO": "Mg-009",
    "CaO": "Ca-028",
    "Al2O3": "Al-100",
    "SiO2": "O-038",
    "FeO": "Fe-019",
    "TiO2": "O-044",
    "Cr2O3": "Cr-015",
    "V2O3": "O-063",
    "NbO2": "Nb-013",
    "Ta2O5": "O-078",
}

# Fitted, not transcribed, condensate rows: species -> JANAF table ID.
FITTED_CONDENSATE_TABLE_IDS = {
    "TiO2(l)": "O-044",
    "Cr2O3(l)": "Cr-015",
    "V2O3(l)": "O-063",
    "NbO2(l)": "Nb-013",
    "Ta2O5(l)": "O-078",
}

JANAF_CONDENSATE_TABLE_IDS = {
    "FeO(l)": "Fe-019",
    # Kept here for the legacy coefficient comparison; Na-013 supplies only
    # the phase marker in current provenance.
    "Na2O(l)": "Na-013",
    **FITTED_CONDENSATE_TABLE_IDS,
}

# Rounded just above the measured worst residual across all 101 packaged
# JANAF-backed gas interval rows and 1402 in-interval source nodes. The S
# maximum is P4O10(g) interval 2 at 500 K.
GAS_PROPERTY_RESIDUAL_LIMITS = {
    "Cp_J_molK": 0.129,
    "S_J_molK": 0.014,
    "H_app_kJ_mol": 0.009,
    "G_kJ_mol": 0.0021,
}
# Same-Ref closure moves these packaged rows off the single-interval envelope.
_SEAM_PROPERTY_LIMITS = {
    ("K2(g)", 1): {"H_app_kJ_mol": 0.0106},
    ("CaO(g)", 1): {"H_app_kJ_mol": 0.0121},
    ("Ni(g)", 1): {"H_app_kJ_mol": 0.0147},
    ("P4O10(g)", 1): {"Cp_J_molK": 0.331, "H_app_kJ_mol": 0.0421},
    ("MgO(g)", 2): {"H_app_kJ_mol": 0.0107},
    ("P4O10(g)", 2): {"Cp_J_molK": 0.239},
    ("ZrO(g)", 2): {"Cp_J_molK": 0.376},
    ("Co+(g)", 1): {
        "Cp_J_molK": 1.113,
        "S_J_molK": 0.0467,
        "H_app_kJ_mol": 0.142,
        "G_kJ_mol": 0.00567,
    },
    ("Co+(g)", 2): {
        "Cp_J_molK": 0.792,
        "S_J_molK": 0.0149,
        "H_app_kJ_mol": 0.0223,
    },
    ("HCl(g)", 1): {"G_kJ_mol": 0.00221},
    ("OH(g)", 1): {
        "Cp_J_molK": 0.318,
        "S_J_molK": 0.0147,
        "H_app_kJ_mol": 0.0422,
    },
    ("SrO(g)", 1): {"H_app_kJ_mol": 0.0135},
    ("ZrO2(g)", 1): {"H_app_kJ_mol": 0.0093},
    ("KCl(g)", 1): {"H_app_kJ_mol": 0.0163},
    ("(KF)2(g)", 1): {"Cp_J_molK": 0.157, "H_app_kJ_mol": 0.0183},
    ("KCl(g)", 2): {"Cp_J_molK": 0.239},
    ("HF(g)", 2): {
        "Cp_J_molK": 1.006,
        "S_J_molK": 0.0153,
        "H_app_kJ_mol": 0.0150,
    },
    ("NaCl(g)", 2): {"Cp_J_molK": 0.548},
    ("NaF(g)", 2): {"Cp_J_molK": 0.424},
}

# Measured maximum absolute Gibbs residuals at complete source nodes, in
# kJ/mol. Cp/S/H residuals are derivative-fit information and are not gates.
JANAF_CONDENSATE_G_RESIDUALS = {
    ("FeO(l)", 1000.0): 2.273853686498944,
    ("TiO2(l)", 1500.0): 0.00687822891632095,
    ("Cr2O3(l)", 1900.0): 0.001551177412737161,
    ("V2O3(l)", 1700.0): 0.00129979831143282,
    ("NbO2(l)", 1200.0): 3.4924596548080445e-13,
    ("NbO2(l)", 1500.0): 2.3283064365386963e-13,
    ("NbO2(l)", 1530.0): 0.001405104221543297,
    ("Na2O(l)", 1000.0): 0.0004841441633179784,
    ("Na2O(l)", 1500.0): 0.005218239571899176,
    ("Ta2O5(l)", 1200.0): 2.7939677238464356e-12,
    ("Ta2O5(l)", 1500.0): 2.7939677238464356e-12,
    ("Ta2O5(l)", 1520.0): 0.00020330544793978333,
    ("Ta2O5(l)", 1980.0): 6.51925802230835e-12,
    ("Ta2O5(l)", 2000.0): 5.587935447692871e-12,
    ("Ta2O5(l)", 2500.0): 5.587935447692871e-12,
    ("Ta2O5(l)", 2530.0): 0.000711127957329154,
}

# G source disagreements are model-minus-JANAF, measured over complete liquid
# branch nodes in each row's overlap. Derivative residuals of LAM G fits are
# fit-implied and are not source-quantity gate pins.
LAM_PARENT_SOURCE_EXCEPTIONS = {
    "Al2O3(l)": {
        "table_id": "Al-100",
        "sources": "LH87 Tables 2/3 vs NIST-JANAF 4th-edition Al-100",
        "reason": "Both anchors refer to the stable 298 K solid; the LH87 and JANAF Al-100 liquid G fits differ without a source-stated reconciliation.",
        "ranges": {
            "G_kJ_mol": (-0.130343, 0.101552, 0.002),
        },
    },
    "SiO2(l)": {
        "table_id": "O-038",
        "sources": "LH87 Table 2 vs NIST-JANAF 4th-edition O-038",
        "reason": "LH87 Table 2 and JANAF O-038 give different liquid G thermochemistry with no source-stated reconciliation.",
        "ranges": {
            "G_kJ_mol": (-2.972323, -2.302783, 0.002),
        },
    },
    "MgO(l)": {
        "table_id": "Mg-009",
        "sources": "LH87 Table 2 vs NIST-JANAF 4th-edition Mg-009",
        "reason": "The complete JANAF nodes inside the packaged LH87 liquid interval are included; the sources do not reconcile their G difference.",
        "ranges": {
            "G_kJ_mol": (-0.998335, -0.356769, 0.000001),
        },
    },
    "CaO(l)": {
        "table_id": "Ca-028",
        "sources": "LH87 Table 2 vs NIST-JANAF 4th-edition Ca-028",
        "reason": "The complete JANAF nodes inside the packaged LH87 liquid interval are included; the sources do not reconcile their G difference.",
        "ranges": {
            "G_kJ_mol": (-6.185, -1.210793, 0.000001),
        },
    },
}

CANDIDATE_LIQUID_TABLE_IDS = {
    "VO(l)": "O-024",
    "V2O3(l)": "O-063",
    "V2O4(l)": "O-074",
    "V2O5(l)": "O-085",
    "NbO(l)": "Nb-009",
    "NbO2(l)": "Nb-013",
    "Nb2O5(l)": "Nb-017",
}

CANDIDATE_LIQUID_TRANSITIONS_K = {
    "VO(l)": 2063.0,
    "V2O3(l)": 2340.0,
    "V2O4(l)": 1818.0,
    "V2O5(l)": 943.0,
    "NbO(l)": 2210.0,
    "NbO2(l)": 2175.0,
    "Nb2O5(l)": 1785.0,
}

_SOURCE_FIELDS = (
    "temperature",
    "heat_capacity",
    "entropy",
    "enthalpy_increment",
    "formation_enthalpy",
    "formation_gibbs_energy",
)


@lru_cache(maxsize=None)
def _record(table_id: str) -> dict:
    text = (JANAF_DATA / f"{table_id}.yaml").read_text(encoding="utf-8")
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        return yaml.safe_load(text)


@lru_cache(maxsize=None)
def _nasa_record(table_id: str) -> dict:
    return json.loads((NASA_DATA / f"{table_id}.json").read_text(encoding="utf-8"))


def _value(row: dict, field: str):
    return row[field]["value"]


def _fit_residual_metric(row: dict, metric: str) -> float:
    return float(row["fit_residual"]["value"][metric])


def _accuracy_band_value(row: dict) -> dict | None:
    band = row.get("accuracy_band")
    return band.get("value") if isinstance(band, dict) else None


def _accuracy_band_values(row: dict) -> list[dict]:
    band = _accuracy_band_value(row) or {}
    return [
        band,
        *band.get("additional_uncertainty_bands", []),
        *row.get("additional_uncertainty_bands", []),
    ]


@lru_cache(maxsize=None)
def _complete_rows(table_id: str) -> list[dict[str, float]]:
    rows = []
    for raw in _record(table_id)["table"]["values"]:
        values = {field: _value(raw, field) for field in _SOURCE_FIELDS}
        if all(value is not None for value in values.values()):
            rows.append({field: float(value) for field, value in values.items()})
    return rows


@lru_cache(maxsize=None)
def _ambiguous_temperatures(table_id: str) -> set[float]:
    result = set()
    for ambiguity in _record(table_id)["table"].get("parse_ambiguities", []):
        token = str(ambiguity.get("raw_line", "")).strip().split("\t", 1)[0]
        try:
            result.add(float(token))
        except ValueError:
            continue
    return result


def _gas_row_for_interval(pack, species: str, interval: int) -> pd.Series:
    rows = pack.gas_df.loc[pack.gas_df.index == f"{species}(g)"]
    return rows.loc[rows["T_interval"].astype(int) == interval].iloc[0]


def _shomate_entropy(row: pd.Series, temperature: float) -> float:
    t = temperature / 1000.0
    return float(
        row["A"] * math.log(t)
        + row["B"] * t
        + row["C"] * t**2 / 2.0
        + row["D"] * t**3 / 3.0
        - row["E"] / (2.0 * t**2)
        + row["G"]
    )


def _synthetic_source_row(temperature: float) -> dict[str, dict[str, float]]:
    return {
        field: {"value": temperature if field == "temperature" else 1.0}
        for field in build_gas_tables.REQUIRED_FIELDS
    }


def test_usable_rows_requires_exact_fit_interval_and_declared_gaps() -> None:
    complete_temperatures = [
        float(temperature)
        for temperature in range(
            int(build_gas_tables.FIT_T_MIN),
            int(build_gas_tables.FIT_T_MAX) + 1,
            int(build_gas_tables.JANAF_GRID_STEP_K),
        )
    ]
    incomplete_tail = {
        "values": [
            _synthetic_source_row(temperature)
            for temperature in complete_temperatures[:-1]
        ],
        "parse_ambiguities": [],
    }
    with pytest.raises(
        ValueError, match="does not cover the required fit interval"
    ) as tail_error:
        build_gas_tables._usable_rows(incomplete_tail, "tail")
    assert "to 2900.0 K" in str(tail_error.value)

    unaccounted_gap = {
        "values": [
            _synthetic_source_row(temperature)
            for temperature in complete_temperatures
            if temperature != 2200.0
        ],
        "parse_ambiguities": [],
    }
    with pytest.raises(ValueError, match="has an unaccounted gap") as gap_error:
        build_gas_tables._usable_rows(unaccounted_gap, "gap")
    assert "2100.0 K to 2300.0 K" in str(gap_error.value)

    disclosed_gap = {
        **unaccounted_gap,
        "parse_ambiguities": [{"raw_line": "2200\tambiguous"}],
    }
    assert len(build_gas_tables._usable_rows(disclosed_gap, "disclosed")) == 15

    # Two adjacent ambiguous rows open a 300 K hole: a coverage gap, not one
    # unreadable row, even though both rows are declared.
    wide_gap = {
        "values": [
            _synthetic_source_row(temperature)
            for temperature in complete_temperatures
            if temperature not in (2200.0, 2300.0)
        ],
        "parse_ambiguities": [
            {"raw_line": "2200\tambiguous"},
            {"raw_line": "2300\tambiguous"},
        ],
    }
    # On the 1500-3000 K, 100 K grid the row minimum trips first; the
    # one-skipped-point bound guards a wider fit interval.  Either refuses.
    with pytest.raises(
        ValueError, match="at most one skipped grid point|does not cover"
    ):
        build_gas_tables._usable_rows(wide_gap, "wide")

    repeated_node = {
        "values": [
            _synthetic_source_row(temperature)
            for temperature in [*complete_temperatures, 2000.0]
        ],
        "parse_ambiguities": [],
    }
    with pytest.raises(ValueError, match="repeats"):
        build_gas_tables._usable_rows(repeated_node, "repeat")

    low_temperatures = list(
        range(
            int(build_gas_tables.LOW_FIT_T_MIN),
            int(build_gas_tables.LOW_FIT_T_MAX) + 1,
            int(build_gas_tables.JANAF_GRID_STEP_K),
        )
    )
    assert len(low_temperatures) == 11
    low_with_disclosed_gap = {
        "values": [
            _synthetic_source_row(temperature)
            for temperature in low_temperatures
            if temperature != 1100
        ],
        "parse_ambiguities": [{"raw_line": "1100\tambiguous"}],
    }
    assert len(
        build_gas_tables._usable_rows(
            low_with_disclosed_gap,
            "low-disclosed",
            fit_t_min=build_gas_tables.LOW_FIT_T_MIN,
            fit_t_max=build_gas_tables.LOW_FIT_T_MAX,
            minimum_rows=build_gas_tables.LOW_FIT_MINIMUM_ROWS,
        )
    ) == 10

    low_unreported_gap = {
        **low_with_disclosed_gap,
        "parse_ambiguities": [],
    }
    with pytest.raises(ValueError, match="gap"):
        build_gas_tables._usable_rows(
            low_unreported_gap,
            "low-unreported",
            fit_t_min=build_gas_tables.LOW_FIT_T_MIN,
            fit_t_max=build_gas_tables.LOW_FIT_T_MAX,
            minimum_rows=build_gas_tables.LOW_FIT_MINIMUM_ROWS,
        )

    low_ambiguous_row = {
        "values": [_synthetic_source_row(temperature) for temperature in low_temperatures],
        "parse_ambiguities": [{"raw_line": "1100\tambiguous"}],
    }
    with pytest.raises(ValueError, match="parse-ambiguous row"):
        build_gas_tables._usable_rows(
            low_ambiguous_row,
            "low-ambiguous",
            fit_t_min=build_gas_tables.LOW_FIT_T_MIN,
            fit_t_max=build_gas_tables.LOW_FIT_T_MAX,
            minimum_rows=build_gas_tables.LOW_FIT_MINIMUM_ROWS,
        )


def test_fitter_validates_formula_and_emitted_phase() -> None:
    with pytest.raises(ValueError, match="formula"):
        build_gas_tables._fit_row(JANAF_DATA, "K(g)", "Na-005", "K", 1, 0)
    mixed_phase = {
        "table": {
            "table_id": "Cr-016",
            "index_entry": {"formula": "Cr2O3", "state": "cr,l"},
        }
    }
    assert mixed_phase["table"]["index_entry"]["state"] == "cr,l"
    with pytest.raises(ValueError, match="mixed-phase"):
        build_gas_tables._validate_record_identity(
            mixed_phase, "Cr2O3(l)", "Cr-016", "l"
        )


def test_supercooled_liquid_fitter_rejects_parse_ambiguous_anchor() -> None:
    with pytest.raises(ValueError, match="anchor at 1600 K is parse-ambiguous"):
        build_gas_tables._fit_supercooled_liquid_row(
            JANAF_DATA, "V2O3(l)", "O-063", "V", 2, 3, 1600.0, 1500.0
        )


def test_cr_atomic_source_uses_only_its_declared_fit_endpoint(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    record = _record("Cr-005")
    rows = build_gas_tables._usable_rows(record["table"], "Cr-005")
    assert rows[0]["temperature"] == 1500.0
    assert rows[-1]["temperature"] == 2900.0

    monkeypatch.setitem(build_gas_tables._FIT_T_MAX_BY_TABLE, "Cr-005", 3000.0)
    with pytest.raises(ValueError):
        build_gas_tables._usable_rows(record["table"], "Cr-005")


def test_cr_3000_thermal_cells_recover_g_app_without_refitting_coefficients() -> None:
    record = _record("Cr-005")
    raw_line = next(
        ambiguity["raw_line"]
        for ambiguity in record["table"]["parse_ambiguities"]
        if ambiguity["raw_line"].startswith("3000\t")
    )
    cells = raw_line.split("\t")
    assert cells[5] == "0. 0. 0."
    cp_source, entropy_source, enthalpy_increment_source = map(
        float, (cells[1], cells[2], cells[4])
    )
    reference_h = next(
        row["formation_enthalpy"]
        for row in _complete_rows("Cr-005")
        if row["temperature"] == 298.15
    )
    source_g = (reference_h + enthalpy_increment_source) * 1000.0 - 3000.0 * entropy_source

    packaged = next(
        row
        for row in csv.DictReader(
            io.StringIO((GAS_DATA / "gas-shomate.csv").read_text(encoding="utf-8"))
        )
        if row["species_name"] == "Cr(g)" and row["T_interval"] == "1"
    )
    t = 3.0
    A, B, C, D, E, F, G = (float(packaged[key]) for key in "ABCDEFG")
    # Premise: dfG(298) is ambiguous at the elemental boiling transition, but
    # the species' dfH298 and thermal cells still define its G_app. Algebra:
    # evaluate Cp, S, and H_app from the current Shomate fit, then compare with
    # dfH298 + (H-H298) - T*S. Unit check: H_app kJ/mol is converted to J/mol.
    # Sanity: all four residuals stay below the gas fit's existing gates.
    cp_fit = A + B * t + C * t**2 + D * t**3 + E / t**2
    entropy_fit = (
        A * math.log(t) + B * t + C * t**2 / 2.0
        + D * t**3 / 3.0 - E / (2.0 * t**2) + G
    )
    h_app_fit = (
        A * t + B * t**2 / 2.0 + C * t**3 / 3.0
        + D * t**4 / 4.0 - E / t + F
    )
    g_fit = h_app_fit * 1000.0 - 3000.0 * entropy_fit
    assert reference_h == 397.480
    assert source_g == pytest.approx(-215491.0, abs=1.0e-9)
    assert cp_fit - cp_source == pytest.approx(-0.028941446287589656, abs=1.0e-6)
    assert entropy_fit - entropy_source == pytest.approx(-0.0003727607322616677, abs=1.0e-6)
    assert (h_app_fit - reference_h - enthalpy_increment_source) * 1000.0 == pytest.approx(
        -1.1801753380780156, abs=1.0e-3
    )
    assert g_fit - source_g == pytest.approx(-0.061893141304608434, abs=1.0e-6)
    assert float(packaged["T_max"]) == 3000.0


def test_public_sources_contain_no_private_paths_or_tooling_names() -> None:
    # Vendored records carry harvesting metadata; only the neutral tool name
    # may ship, and no file may carry a local filesystem path.
    agents = {}
    expected_agents = {}
    for source_root, neutral_agent, pattern in (
        (ROOT / "data-src" / "janaf", "openimcc-janaf-vendor/1.0", "*.yaml"),
        (NASA_DATA, "neutral-source-vendor/1.0", "PROVENANCE.yaml"),
        (LH84_DATA, "neutral-source-vendor/1.0", "*.yaml"),
        (LH87_DATA, "neutral-source-vendor/1.0", "*.yaml"),
    ):
        for path in sorted(source_root.glob(pattern)):
            text = path.read_text(encoding="utf-8")
            agents[str(path.relative_to(ROOT))] = re.findall(
                r'"?user_agent"?:\s*"?([^",\n]+)"?', text
            )
            expected_agents[str(path.relative_to(ROOT))] = [neutral_agent]
    assert agents
    assert agents == expected_agents

    forbidden = (b"/users/", b"/private/", b"docs-private")
    offenders = {}
    for root in (ROOT / "data-src", ROOT / "src", ROOT / "tools"):
        for path in sorted(root.rglob("*")):
            if not path.is_file() or "__pycache__" in path.parts or path.suffix == ".pyc":
                continue
            contents = path.read_bytes().lower()
            matches = [marker.decode() for marker in forbidden if marker in contents]
            if matches:
                offenders[str(path.relative_to(ROOT))] = matches
    assert offenders == {}


def test_nasa_vendored_record_ids_and_filename_stems_do_not_collide() -> None:
    records_by_id = {}
    records_by_ng_stem = {}
    for path in sorted(NASA_DATA.glob("*.json")):
        record = json.loads(path.read_text(encoding="utf-8"))
        contents = path.read_bytes()
        records_by_id.setdefault(record["record_id"], []).append((path, contents))
        match = re.match(r"^(NG-\d+)", path.stem)
        if match:
            records_by_ng_stem.setdefault(match.group(1), []).append(
                (path, contents)
            )

    for identity, groups in (
        ("record_id", records_by_id), ("NASA filename stem", records_by_ng_stem)
    ):
        for key, records in groups.items():
            assert len(records) == 1, (
                f"NASA cards share {identity} {key!r}: "
                f"{[path.name for path, _contents in records]}"
            )


def test_vendored_source_hashes_and_provenance_are_row_complete() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    rows = provenance["rows"]
    gas_records = [row for row in rows if row["table"] == "gas"]
    legacy_gas_records = [
        row for row in gas_records if row["species_name"] not in _GAS_PACK_V2_SPECIES
    ]
    ion_species = set(_ION_GAS_PROVENANCE_SPECIES)
    gas_rows = {}
    for row in legacy_gas_records:
        if not (
            (
                row["T_range_K"][0] >= 1500
                or row["table_id"]
                in {
                    *build_gas_tables.HALOGEN_JANAF_TABLES,
                    *build_gas_tables.HALOGEN_NASA_TABLES,
                }
                or row["species_name"] == "Re2O7(g)"
            )
            and row["species_name"] not in ion_species
        ):
            continue
        current = gas_rows.get(row["species_name"])
        # A short seam window shares the species with the long high interval.
        # Keep the row that reaches the highest temperature.
        if current is None or row["T_range_K"][1] > current["T_range_K"][1]:
            gas_rows[row["species_name"]] = row
    low_gas_rows = {
        row["species_name"].removesuffix("(g)"): row
        for row in legacy_gas_records
        if row.get("T_interval") == 2 and row["species_name"] not in ion_species
    }
    oxide_rows = {}
    for row in rows:
        if row["table"] != "condensate":
            continue
        current = oxide_rows.get(row["species_name"])
        if current is None or row["T_range_K"][1] > current["T_range_K"][1]:
            oxide_rows[row["species_name"]] = row
    public_gas_channels = set(IMCC_GAS_CHANNEL_SPECIES)
    assert set(gas_rows) == {
        f"{name}(g)" for name in public_gas_channels
    } | {"Si2O2(g)", "AlSiO(g)"}
    assert set(low_gas_rows) == (
        build_gas_tables.LOW_T_GAS_SPECIES
        | {"Na2O", "K2O"}
        | build_gas_tables.TRACE_GAS_SPECIES
        - {
            "Br2", "Br", "I2", "I", "NaBr", "(NaBr)2", "KBr", "(KBr)2", "KI", "(KI)2", "NaI", "(NaI)2",
            "Cl2", "Cl", "NaCl", "(NaCl)2", "KCl", "(KCl)2",
            "F2", "F", "NaF", "(NaF)2", "KF", "(KF)2",
            "HCl", "HF", "HBr", "HI",
        }
        - build_gas_tables.HALOGEN_GAS_SPECIES
        | {
            "La", "LaO", "Ce", "CeO", "CeO2", "Pr", "PrO", "Nd", "NdO",
            "Y", "YO",
            "Sm", "SmO", "Eu", "EuO", "Gd", "GdO",
            "Tb", "TbO", "Dy", "DyO", "Ho", "HoO", "Er", "ErO",
            "Tm", "TmO", "Yb", "YbO", "Lu", "LuO",
        }
        | {"Hg", "Au", "Pd", "Pt", "PtO2", "Ir", "Os", "Re2O7"}
        | {
            "HCl", "HF", "NaCl", "(NaCl)2", "KCl", "(KCl)2",
            "NaF", "(NaF)2", "KF", "(KF)2",
        }
        | {"Si2O2", "AlSiO"}
    )
    assert len(oxide_rows) == 78

    ion_species = set(_ION_GAS_PROVENANCE_SPECIES)
    ion_records = {}
    for row in gas_records:
        if row["species_name"] in ion_species:
            ion_records.setdefault(row["species_name"], []).append(row)
    assert set(ion_records) == ion_species
    convention = provenance["source_notes"]["janaf"]["ion_reference_convention"]
    assert "0.1 MPa (1 bar)" in convention
    assert "monatomic ideal-gas" in convention
    assert "elemental reference states" in convention
    nasa_ion_species = {
        source[0]
        for source in (
            *build_gas_tables.TRACE_ION_GAS_NASA_SOURCES,
            *build_gas_tables.TRACE_ION_NASA_SOURCES,
        )
    }
    split_ion_species = nasa_ion_species | {
        "Zn+(g)", "Zn-(g)", "Bi+(g)", "Mn+(g)",
        "Mo+(g)", "Mo-(g)", "W+(g)", "W-(g)",
        "Ba+(g)", "Sr+(g)", "Zr+(g)", "Zr-(g)",
        "Sc+(g)",
        *(source[0] for source in build_gas_tables.CONSTRUCTED_SAHA_ION_SOURCES),
        "Ni+(g)", "Ni-(g)", "Co+(g)", "Co-(g)",
    }
    nasa_atomic_ion_species = {
        source[0] for source in build_gas_tables.TRACE_ION_GAS_NASA_SOURCES
    }
    burcat_ion_species = {
        source[0] for source in build_gas_tables.TRACE_ION_GAS_BURCAT_SOURCES
    }
    for species, records in ion_records.items():
        if species in split_ion_species:
            assert {tuple(row["T_range_K"]) for row in records} == {
                (1500, 3000), (1200, 1500),
            }
        else:
            assert len(records) == 1
            assert records[0]["T_range_K"] == [1200, 3000]
        for row in records:
            source_path = ROOT / row["source_path"]
            assert source_path.is_file()
            assert row["source_sha256"] == hashlib.sha256(
                source_path.read_bytes()
            ).hexdigest()
            expected_method = (
                "fitted_burcat_nasa7_to_shomate"
                if species in burcat_ion_species
                else "fitted"
            )
            assert row["method"] == expected_method
            if species in nasa_atomic_ion_species:
                assert row["authority"] == "nasa_glenn_fitted_ionisation"
                source_record = _nasa_record(row["table_id"])
                assert row["source"]["source_record"].endswith(row["table_id"])
                locator = source_record["source_locator"]
                expected_locator = (
                    f"thermo.inp lines {locator['name_line']}-{locator['end_line']}"
                    if isinstance(locator, dict)
                    else locator
                )
                assert (
                    row["source"]["source_locator"] == expected_locator
                    or row["source"]["source_locator"] == locator
                )
                assert row["source"]["upstream_source_sha256"] == (
                    "fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363"
                )
            elif species in nasa_ion_species:
                assert row["authority"] == "nasa_glenn_fitted"
                assert row["source_path"].startswith("data-src/nasa-glenn/")
                assert row["source_locator"].startswith("thermo.inp lines ")
            elif species == "Bi+(g)":
                assert row["authority"] == "nist_partition_fitted_ionisation"
                assert row["source_path"] == (
                    "data-src/published-thermo/bismuth-ion-sources.json"
                )
            elif species in {
                source[0] for source in build_gas_tables.CONSTRUCTED_SAHA_ION_SOURCES
            }:
                assert row["authority"] == "nist_partition_fitted_ionisation"
                assert row["source_path"] == (
                    "data-src/published-thermo/constructed-ion-sources.json"
                )
                assert "FLAGGED" in row["flags"]
                assert "DERIVED" in row["flags"]
                assert row["source"]["citation_gaps"]
            elif species == "Th+(g)":
                assert row["authority"] == "published_fitted_ionisation"
                assert row["source_path"] == (
                    "data-src/published-thermo/burcat-th-plus.json"
                )
                assert row["source_locator"] == "Burcat Th+ card"
            elif species in burcat_ion_species:
                source = next(
                    item for item in build_gas_tables.TRACE_ION_GAS_BURCAT_SOURCES
                    if item[0] == species
                )
                expected_path = (
                    f"data-src/published-thermo/{source[1].lower()}.json"
                )
                assert row["authority"] == "published_fitted_ionisation"
                assert row["table_id"] == source[1]
                assert row["source_path"] == expected_path
                assert row["source_locator"] == (
                    f"Burcat {species.removesuffix('(g)')} card"
                )
                assert row["source_url"] == "https://respecth.elte.hu/burcat.php"
                source_manifest = yaml.safe_load(
                    (PUBLISHED_DATA / "PROVENANCE.yaml").read_text(
                        encoding="utf-8"
                    )
                )
                source_record = next(
                    item for item in source_manifest["records"]
                    if item["record_id"] == source[1]
                )
                assert source_record["path"] == expected_path
                assert source_record["source_sha256"] == row["source_sha256"]
            else:
                assert row["authority"] == "janaf_fitted_ionisation"
                assert row["source_url"] == (
                    f"https://janaf.nist.gov/tables/{row['table_id']}.html"
                )
                assert row["download_url"] == (
                    f"https://janaf.nist.gov/tables/{row['table_id']}.txt"
                )
                if row["table_id"] in {
                    "Na-007", "K-007", "O-003", "Al-007", "Fe-010",
                    "Si-007", "Ti-008", "Al-076", "Na-009",
                    "Li-006", "Rb-006", "Pb-006", "Ga-006", "B-006",
                }:
                    assert row["retrieval_date"] == "2026-10-01"

    for species, table_id in GAS_TABLE_IDS.items():
        source = _record(table_id)
        row = gas_rows[f"{species}(g)"]
        assert row["table_id"] == table_id
        assert row["source_path"] == f"data-src/janaf/{table_id}.yaml"
        assert (ROOT / row["source_path"]).is_file()
        assert row["source_sha256"] == hashlib.sha256(
            (ROOT / row["source_path"]).read_bytes()
        ).hexdigest()
        assert row["authority"] == "janaf_fitted"
        assert row["method"] == "fitted"
        expected_t_max = build_gas_tables._DECLARED_T_MAX_BY_TABLE.get(
            table_id,
            build_gas_tables._FIT_T_MAX_BY_TABLE.get(
                table_id, build_gas_tables.FIT_T_MAX
            ),
        )
        assert row["T_range_K"] == [1500, int(expected_t_max)]
        assert source["source"]["doi"] == "10.18434/T42S31"

    for species in (*build_gas_tables.LOW_T_GAS_SPECIES, "Na2O", "K2O"):
        row = low_gas_rows[species]
        assert row["species_name"] == f"{species}(g)"
        assert row["method"] == "fitted"
        assert row["T_range_K"] == [
            int(build_gas_tables.LOW_FIT_T_MIN),
            int(build_gas_tables.LOW_FIT_T_MAX),
        ]
        if species in NASA_TABLE_IDS:
            table_id = NASA_TABLE_IDS[species]
            source_path = NASA_DATA / f"{table_id}.json"
            assert row["table_id"] == table_id
            assert row["source_path"] == f"data-src/nasa-glenn/{table_id}.json"
            assert row["source_sha256"] == hashlib.sha256(
                source_path.read_bytes()
            ).hexdigest()
            assert row["authority"] == "nasa_glenn_fitted"
            assert row["T_interval"] == 2
            assert row["breakpoint_checks"][0]["temperature_K"] == 1000
        else:
            table_id = GAS_TABLE_IDS[species]
            source = _record(table_id)
            assert row["table_id"] == table_id
            assert row["source_path"] == f"data-src/janaf/{table_id}.yaml"
            assert (ROOT / row["source_path"]).is_file()
            assert row["source_sha256"] == hashlib.sha256(
                (ROOT / row["source_path"]).read_bytes()
            ).hexdigest()
            assert row["authority"] == "janaf_fitted"
            assert source["source"]["doi"] == "10.18434/T42S31"

    for species in ("La", "LaO", "Ce", "CeO", "CeO2", "Pr", "PrO", "Nd", "NdO", "Sm", "SmO", "Eu", "EuO", "Gd", "GdO", "Tb", "TbO", "Dy", "DyO", "Ho", "HoO", "Er", "ErO", "Tm", "TmO", "Yb", "YbO", "Lu", "LuO"):
        record_path = ROOT / f"data-src/konings/{species[:2].lower()}.json"
        record = json.loads(record_path.read_text(encoding="utf-8"))
        for row in (gas_rows[f"{species}(g)"], low_gas_rows[species]):
            assert row["authority"] == "published_fitted"
            assert row["method"] == "integrated_printed_Cp_then_fitted"
            assert row["source_path"] == record_path.relative_to(ROOT).as_posix()
            assert row["source_sha256"] == hashlib.sha256(
                record_path.read_bytes()
            ).hexdigest()
            assert row["source"]["citation"].startswith("Konings")
            assert _fit_residual_metric(row, "max_residual_J_per_mol") <= 10.0
        assert gas_rows[f"{species}(g)"]["T_range_K"] == [1500, 3000]
        assert low_gas_rows[species]["T_range_K"] == [1200, 1500]

    for species, table_id in NASA_TABLE_IDS.items():
        source_path = NASA_DATA / f"{table_id}.json"
        source = _nasa_record(table_id)
        row = gas_rows[f"{species}(g)"]
        assert row["table_id"] == table_id
        assert row["source_path"] == f"data-src/nasa-glenn/{table_id}.json"
        assert row["source_sha256"] == hashlib.sha256(source_path.read_bytes()).hexdigest()
        assert row["authority"] == "nasa_glenn_fitted"
        assert row["method"] == "fitted"
        assert row["T_interval"] == 1
        assert row["T_range_K"] == [1500, 3000]
        # The note must name the primary anchor, the 1 atm -> 1 bar entropy
        # conversion, and the open LH84-vs-card certification item.
        for phrase in ("Lamoreaux & Hildenbrand (1984)", "1 atm", "R ln 1.01325", "15 kJ/mol"):
            assert phrase in row["note"], phrase
        assert row["source"]["upstream_source_sha256"] == (
            "fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363"
        )
        assert source["record_id"] == table_id
        assert source["phase"] == "gas"

    lh84 = yaml.safe_load((LH84_DATA / "lh84.yaml").read_text(encoding="utf-8"))
    assert re.fullmatch(r"[0-9a-f]{64}", lh84["source"]["pdf_sha256"])
    assert lh84["source"]["doi"] == "10.1063/1.555706"
    assert lh84["source"]["verified_by"] == (
        "visual check of PDF page 7 (scanned; no text layer)"
    )
    expected_lh84 = {
        "Na2O(g)": (-3.82, 1.00, 31.35, 0.75, 1.64),
        "K2O(g)": (-7.05, 0.26, 34.17, 0.75, 1.64),
    }
    for row in lh84["rows"]:
        expected = expected_lh84[row["species_name"]]
        assert (
            row["dfH_over_R_kK"]["value"],
            row["dfH_over_R_kK"]["uncertainty"],
            row["S_over_R"]["value"],
            row["S_over_R"]["uncertainty"],
            row["Hinc_over_R_kK"]["value"],
        ) == expected

    for species, table_id in FITTED_CONDENSATE_TABLE_IDS.items():
        source = _record(table_id)
        row = oxide_rows[species]
        assert source["table"]["index_entry"]["state"] == "l"
        assert row["table_id"] == table_id
        assert row["source_path"] == f"data-src/janaf/{table_id}.yaml"
        assert row["source_sha256"] == hashlib.sha256(
            (ROOT / row["source_path"]).read_bytes()
        ).hexdigest()
        assert row["authority"] == "janaf_fitted"
        assert row["method"] == "fitted"
        expected_t_min = build_gas_tables._FIT_T_MIN_BY_TABLE.get(
            table_id, build_gas_tables.FIT_T_MIN
        )
        runtime_t_min = 1500 if species == "Na2O(l)" else int(expected_t_min)
        if species == "Ta2O5(l)":
            ta_rows = [
                item for item in rows
                if item["table"] == "condensate"
                and item["species_name"] == species
            ]
            assert sorted(item["T_range_K"] for item in ta_rows) == [
                [1200, 1500], [1500, 1520], [1520, 1980], [1980, 2000],
                [2000, 2500], [2500, 2530], [2530, 3000],
            ]
        elif species == "NbO2(l)":
            assert row["T_range_K"] == [1530, 3000]
        else:
            assert row["T_range_K"] == [runtime_t_min, 3000]
        assert source["source"]["doi"] == "10.18434/T42S31"

    nb_low = next(
        row
        for row in rows
        if row["table"] == "condensate"
        and row["species_name"] == "NbO2(l)"
        and row["T_range_K"] == [1200, 1500]
    )
    nb_source = _record("Nb-013")
    assert nb_low["source_path"] == "data-src/janaf/Nb-013.yaml"
    assert nb_low["source_sha256"] == hashlib.sha256(
        (ROOT / nb_low["source_path"]).read_bytes()
    ).hexdigest()
    assert nb_low["source_fit_range_K"] == [1100, 1500]
    assert nb_low["authority"] == "janaf_fitted"
    assert "liquid Cp" in nb_low["note"]

    for species in (
        "Ti",
        "TiO",
        "TiO2",
        "Cr",
        "CrO",
        "CrO2",
        "CrO3",
        "V",
        "VO",
        "VO2",
        "Nb",
        "NbO",
        "NbO2",
        "Mn",
        "Ni",
        "Co",
    ):
        assert _record(GAS_TABLE_IDS[species])["table"]["index_entry"]["state"] == "g"

    k_row = oxide_rows["K2O(l)"]
    assert k_row["authority"] == "estimated_systematic"
    assert k_row["method_class"] == "estimated_systematic"
    assert k_row["method_rule"] == "liquid_from_solid"
    assert k_row["source_table_id"] == "K-012"
    assert k_row["source_sha256"] == hashlib.sha256(
        (ROOT / k_row["source_path"]).read_bytes()
    ).hexdigest()
    assert k_row["inputs"]["fusion_temperature"]["band_K"] == [919, 1190]
    assert k_row["inputs"]["liquid_heat_capacity"]["band_includes_J_per_mol_K"] == [104.6]
    assert _accuracy_band_value(k_row)["combined_band"]["sample_temperatures_K"] == [
        1013, 1313, 1813,
    ]


def test_lh87_transcription_matches_packaged_rows_and_has_a_valid_hash() -> None:
    transcription = yaml.safe_load(
        (LH87_DATA / "lh87.yaml").read_text(encoding="utf-8")
    )
    source = transcription["source"]
    assert re.fullmatch(r"[0-9a-f]{64}", source["pdf_sha256"])
    assert source["doi"] == "10.1063/1.555799"
    verification = source["verified_by"].lower()
    assert "text layer" in verification
    assert "rendered page images" in verification

    expected_species = {"MgO(l)", "CaO(l)", "Al2O3(l)", "SiO2(l)", "SiO2(cr)"}
    rows = {row["species_name"]: row for row in transcription["rows"]}
    assert set(rows) == expected_species
    anchors = {
        anchor["species_name"]: anchor
        for anchor in transcription["table3_anchors"]
    }
    published_path = (
        ROOT / "src" / "openimcc" / "data" / "packs" / "sf04-published"
        / "condensate.csv"
    )
    with published_path.open(encoding="utf-8", newline="") as handle:
        published_rows = {
            row["species_name"]: row for row in csv.DictReader(handle)
        }
    with (GAS_DATA / "condensate.csv").open(
        encoding="utf-8", newline=""
    ) as handle:
        gas_rows = {
            row["species_name"]: row for row in csv.DictReader(handle)
            if row["species_name"] == "SiO2(cr)"
        }

    # See the tau polynomial in src/openimcc/gas.py:4325-4328. With τ=T/1000,
    # the Table 2 scales reduce as (10³B)·τ = B·T and (10⁶C)·τ² = C·T²,
    # with the same cancellation for D and E.
    coefficient_columns = {
        "A": "dG_A",
        "10^3 B": "dG_B",
        "10^6 C": "dG_C",
        "10^9 D": "dG_D",
        "10^12 E": "dG_E",
    }
    for species_name, source_row in rows.items():
        packaged_rows = [published_rows[species_name]]
        if species_name == "SiO2(cr)":
            packaged_rows.append(gas_rows[species_name])
        temperature_range = source_row["T_range_K"]
        assert tuple(temperature_range["value"]) == tuple(
            int(value) for value in temperature_range["as_published"].split("-")
        )
        anchor = anchors[source_row["table3_anchor_species_name"]]
        anchor_value = anchor["dfH_over_R_kK"]
        anchor_text = anchor_value["as_published"].split(" ± ", maxsplit=1)[0]
        assert Decimal(str(anchor_value["value"])) == Decimal(anchor_text)

        for packaged in packaged_rows:
            assert (int(packaged["T_min"]), int(packaged["T_max"])) == tuple(
                temperature_range["value"]
            )
            assert packaged["Ref"] == "LAM1987"
            anchor_decimal = Decimal(anchor_text)
            anchor_quantum = Decimal(1).scaleb(anchor_decimal.as_tuple().exponent)
            assert Decimal(packaged["dH298_R"]).quantize(
                anchor_quantum, rounding=ROUND_HALF_UP
            ) == anchor_decimal
            for published_label, column in coefficient_columns.items():
                coefficient = source_row["coefficients"].get(published_label)
                if coefficient is None:
                    assert Decimal(packaged[column]) == Decimal(0), (
                        species_name,
                        published_label,
                    )
                    continue
                published_text = coefficient["as_published"]
                published_decimal = Decimal(published_text)
                assert Decimal(str(coefficient["value"])) == published_decimal
                quantum = Decimal(1).scaleb(published_decimal.as_tuple().exponent)
                assert Decimal(packaged[column]).quantize(
                    quantum, rounding=ROUND_HALF_UP
                ) == published_decimal, (species_name, published_label)

    gas_provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    assert gas_provenance["source_notes"]["lamoreaux_1987"][
        "numeric_transcription"
    ] == "data-src/lh87/lh87.yaml"
    silica_row = next(
        row for row in gas_provenance["rows"]
        if row.get("species_name") == "SiO2(cr)"
    )
    assert silica_row["source_table_id"] == "O-035"
    assert silica_row["source_path"] == "data-src/janaf/O-035.yaml"


def test_janaf_gas_provenance_hashes_source_files_and_preserves_upstream_hashes() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    janaf_rows = [
        row for row in provenance["rows"]
        if row.get("source_path", "").startswith("data-src/janaf/")
    ]
    for row in janaf_rows:
        source_path = ROOT / row["source_path"]
        source_bytes = source_path.read_bytes()
        assert row["source_sha256"] == hashlib.sha256(source_bytes).hexdigest()
        if source_path.suffix == ".yaml":
            source = yaml.safe_load(source_bytes)
        elif source_path.suffix == ".json":
            source = json.loads(source_bytes)
        else:
            source = {}
        upstream_hash = source.get("extraction", {}).get("source_sha256")
        if upstream_hash and upstream_hash != hashlib.sha256(source_bytes).hexdigest():
            assert row["upstream_source_sha256"] == upstream_hash
        else:
            assert "upstream_source_sha256" not in row


def test_shipped_thermochemical_rows_have_unique_exact_provenance_joins() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    records = provenance["rows"]
    shipped_tables = {
        "gas-shomate-default-v1.csv": "gas",
        "gas-shomate-default-v2.csv": "gas",
        "condensate-default-v1.csv": "condensate",
        "condensate-sio2-na2o-janaf-legacy.csv": "condensate",
    }
    joined = 0
    for filename, table_name in shipped_tables.items():
        path = GAS_DATA / filename
        with path.open(encoding="utf-8", newline="") as handle:
            for line_number, csv_row in enumerate(csv.DictReader(handle), start=2):
                # This join covers only the legacy file's two replaced liquids;
                # its other rows are not part of the shipped provenance join.
                if filename.endswith("-janaf-legacy.csv") and csv_row["species_name"] not in {
                    "SiO2(l)", "Na2O(l)"
                }:
                    continue
                interval = (float(csv_row["T_min"]), float(csv_row["T_max"]))
                matches = [
                    record
                    for record in records
                    if record["table"] == table_name
                    and record["species_name"] == csv_row["species_name"]
                    and (
                        table_name != "condensate"
                        or csv_row["species_name"] not in {"SiO2(l)", "Na2O(l)"}
                        or record.get("table_id") == csv_row.get("table_id")
                    )
                    and bool(
                        {csv_row["Ref"], csv_row.get("table_id")}
                        & {
                            record.get("runtime_ref"),
                            record.get("table_id"),
                            record.get("source_table_id"),
                        }
                    )
                    and tuple(map(float, record["T_range_K"])) == interval
                ]
                assert len(matches) == 1, (
                    filename,
                    line_number,
                    csv_row["species_name"],
                    csv_row["Ref"],
                    interval,
                    matches,
                )
                if matches[0].get("method") == "measured_liquid_cp_construction":
                    # For G = 1000*R*dH298_R - R*T*sum(c_p*tau**p),
                    # dG/dT = -R*sum((p+1)*c_p*tau**p), so Cp = -T*d2G/dT2
                    # = R*sum(p*(p+1)*c_p*tau**p), with tau = T/1000.
                    temperature = sum(interval) / 2.0
                    tau = temperature / 1000.0
                    coefficients = [float(csv_row[f"dG_{letter}"]) for letter in "ABCDE"]
                    runtime_cp = R_J_MOL_K * sum(
                        power * (power + 1) * coefficient * tau**power
                        for power, coefficient in enumerate(coefficients)
                    )
                    assert abs(matches[0]["Cp_l_J_molK"] - runtime_cp) <= 0.05, (
                        filename,
                        line_number,
                        csv_row["species_name"],
                        interval,
                        matches[0]["Cp_l_J_molK"],
                        runtime_cp,
                    )
                joined += 1
    # The v2 table repeats its byte-identical v1 prefix and adds 515 rows.
    assert joined == 953 + 1200


def test_measured_liquid_provenance_and_feo_transcription_hashes() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    rows = [row for row in provenance["rows"] if row["table"] == "condensate"]

    na_rows = [
        row for row in rows
        if row["species_name"] == "Na2O(l)"
        and row.get("method") == "measured_liquid_cp_construction"
    ]
    assert len(na_rows) == 8
    for row in na_rows:
        assert row["authority"] == "liquid_from_solid_estimate"
        assert row["method"] == "measured_liquid_cp_construction"
        assert row["table_id"] == "Na2O-RBT84-CANDIDATE"
        assert row["source_table_id"] == "Na-012"
        assert row["runtime_ref"] == "Na-013"
        assert row["source_path"] == "data-src/janaf/Na-012.yaml"
        assert row["source_sha256"] == hashlib.sha256(
            (ROOT / row["source_path"]).read_bytes()
        ).hexdigest()
        assert row["Cp_l_J_molK"] == 100.6
        assert row["fusion_temperature_K"] == 1405.2
        assert row["fusion_enthalpy_kJ_mol"] == 47.698
        assert row["measured_range_K"] == [900, 1800]
        assert row["source"]["doi"] == (
            "10.1111/j.1151-2916.1984.tb19155.x"
        )
        assert (
            "Na2O partial-molar Cp measured in sodium-silicate liquids "
            "(900–1800 K), transferred to the pure-liquid standard"
            in row["note"]
        )
        assert [source["table_id"] for source in row["additional_sources"]] == [
            "Na-013"
        ]
        assert "marker only" in row["note"]
        assert "104.600" not in str(row)

    measured_silica = [
        row for row in rows
        if row["species_name"] == "SiO2(l)"
        and row.get("method") == "measured_liquid_cp_construction"
    ]
    assert [row["T_range_K"] for row in measured_silica] == [
        [1200, 1500],
        [1500, 1800],
        [1800, 1996],
        [1996, 3000],
    ]
    expected_silica_runtime_refs = {
        (1200, 1500): "O-038-SC-CP",
        (1500, 1800): "O-038-SC-CP",
        (1800, 1996): "O-038",
        (1996, 3000): "O-038",
    }
    for row in measured_silica:
        assert row["authority"] == "liquid_from_solid_estimate"
        assert row["table_id"] == "SiO2-RBT84-CANDIDATE"
        assert row["source_table_id"] == "O-035"
        assert row["runtime_ref"] == expected_silica_runtime_refs[
            tuple(row["T_range_K"])
        ]
        assert row["source_path"] == "data-src/janaf/O-035.yaml"
        assert row["source_sha256"] == hashlib.sha256(
            (ROOT / row["source_path"]).read_bytes()
        ).hexdigest()
        assert row["Cp_l_J_molK"] == 81.37
        assert row["fusion_temperature_K"] == 1996.0
        assert row["fusion_enthalpy_kJ_mol"] == 9.581
        assert row["measured_range_K"] == [900, 1800]
        assert row["source"]["doi"] == (
            "10.1111/j.1151-2916.1984.tb19155.x"
        )
        assert (
            "SiO2 partial-molar Cp measured in sodium-silicate liquids "
            "(900–1800 K), transferred to the pure-liquid standard"
            in row["note"]
        )

    supercooled_silica = next(
        row for row in measured_silica if row["T_range_K"] == [1200, 1500]
    )
    assert supercooled_silica["runtime_ref"] == "O-038-SC-CP"
    assert "below the 1480 K glass transition" in supercooled_silica["note"]
    assert "runtime emits a supercooled notice" in supercooled_silica["note"]

    feo = next(row for row in rows if row["species_name"] == "FeO(l)")
    source_files = {
        source["path"]: source["source_sha256"]
        for source in feo["source_files"]
    }
    assert set(source_files) == {
        "docs/feo-liquid-dg-anchor-data.csv",
        "docs/feo-liquid-dg-table-i.csv",
    }
    for source_path, recorded_hash in source_files.items():
        assert recorded_hash == hashlib.sha256(
            (ROOT / source_path).read_bytes()
        ).hexdigest()


def test_pankratz_yttrium_and_mno_source_pins_match_source_files() -> None:
    vendor = yaml.safe_load(
        (ROOT / "data-src/published-thermo/PROVENANCE.yaml").read_text(
            encoding="utf-8"
        )
    )
    yttrium = {
        row["record_id"]: row for row in vendor["records"]
        if row["record_id"] in {"P672-Y-g", "P672-Y2O3-c"}
    }
    assert set(yttrium) == {"P672-Y-g", "P672-Y2O3-c"}
    for row in yttrium.values():
        assert row["source_sha256"] == hashlib.sha256(
            (ROOT / row["path"]).read_bytes()
        ).hexdigest()
    gas = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    manganese = [
        row for row in gas["rows"] if row.get("species_name") == "MnO(g)"
    ]
    assert len(manganese) == 2
    for row in manganese:
        assert row["source_sha256"] == hashlib.sha256(
            (ROOT / row["source_path"]).read_bytes()
        ).hexdigest()


def test_inline_provenance_citations_match_their_source_records() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    for row in provenance["rows"]:
        source_path = row.get("source_path", "")
        if not source_path.startswith((
            "data-src/published-thermo/pankratz-",
            "data-src/konings/",
        )):
            continue
        source = row.get("source", {})
        citation = source.get("citation", "")
        assert ": null" not in citation
        assert all(value is not None for value in source.values())
    sb2o3 = next(
        row for row in provenance["rows"]
        if row.get("species_name") == "Sb2O3(l)"
        and row.get("table_id") == "P672-Sb2O3-c"
    )
    assert sb2o3["source"]["citation"] == (
        "Pankratz, L. B. (1982), Thermodynamic Properties of Elements and Oxides, "
        "U.S. Bureau of Mines Bulletin 672"
    )
    gd = next(
        row for row in provenance["rows"]
        if row.get("species_name") == "Gd(g)"
        and row.get("source_path") == "data-src/konings/gd.json"
    )
    assert gd["source"]["citation"] == json.loads(
        (ROOT / gd["source_path"]).read_text(encoding="utf-8")
    )["citation"]


def test_trace_rows_have_complete_source_hashes_and_fit_intervals() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    rows = provenance["rows"]
    gas_records = [row for row in rows if row["table"] == "gas"]

    for source in build_gas_tables.TRACE_JANAF_GAS_SOURCES:
        species_name, table_id, *_ = source
        source_path = JANAF_DATA / f"{table_id}.txt"
        expected_sha = hashlib.sha256(source_path.read_bytes()).hexdigest()
        if species_name in {"Zn(g)", "Pb(g)", "PbO(g)"}:
            intervals = (
                (1, [1500, 3000], [1500, 3000]),
                (2, [1000, 1500], [500, 1500]),
            )
        else:
            intervals = (
                (1, [1500, 3000], [1500, 3000]),
                (2, [1200, 1500], [500, 1500]),
            )
        for interval, runtime_range, source_range in intervals:
            record = next(
                row for row in gas_records
                if row["species_name"] == species_name
                and row.get("T_interval") == interval
            )
            assert record["table_id"] == table_id
            assert record["source_path"] == f"data-src/janaf/{table_id}.txt"
            assert record["source_sha256"] == expected_sha
            assert record["authority"] == "janaf_fitted"
            assert record["method"] == "fitted"
            assert record["T_range_K"] == runtime_range
            assert record.get("source_fit_range_K", runtime_range) == source_range
            assert record["source_url"] == (
                f"https://janaf.nist.gov/tables/{table_id}.html"
            )
            assert record["download_url"] == (
                f"https://janaf.nist.gov/tables/{table_id}.txt"
            )

    for species_name, table_id, *_ in build_gas_tables.TRACE_JANAF_YAML_GAS_SOURCES:
        source_path = JANAF_DATA / f"{table_id}.yaml"
        source_record = _record(table_id)
        expected_sha = hashlib.sha256(source_path.read_bytes()).hexdigest()
        low_halogen_species = {
            "HCl(g)", "HF(g)", "NaCl(g)", "(NaCl)2(g)", "KCl(g)",
            "(KCl)2(g)", "NaF(g)", "(NaF)2(g)", "KF(g)", "(KF)2(g)",
        }
        if species_name in low_halogen_species:
            intervals = (
                (1, [1200, 3000], [1200, 3000]),
                (2, [1000, 1200], [1000, 1500]),
            )
        elif table_id in build_gas_tables.HALOGEN_JANAF_TABLES:
            intervals = ((1, [1200, 3000], [1200, 3000]),)
        else:
            low_runtime = [1000, 1500] if species_name == "H2O(g)" else [1200, 1500]
            intervals = (
                (1, [1500, 3000], [1500, 3000]),
                (2, low_runtime, [500, 1500]),
            )
        for interval, runtime_range, source_range in intervals:
            record = next(
                row for row in gas_records
                if row["species_name"] == species_name
                and row.get("T_interval") == interval
            )
            assert record["table_id"] == table_id
            assert record["source_path"] == f"data-src/janaf/{table_id}.yaml"
            assert record["source_sha256"] == expected_sha
            assert record["upstream_source_sha256"] == source_record[
                "extraction"
            ]["source_sha256"]
            assert record["authority"] == "janaf_fitted"
            assert record["T_range_K"] == runtime_range
            assert record.get("source_fit_range_K", runtime_range) == source_range

    for source in (
        *build_gas_tables.TRACE_NASA_GAS_SOURCES,
        *build_gas_tables.TRACE_ION_GAS_NASA_SOURCES,
        *build_gas_tables.TRACE_ION_NASA_SOURCES,
    ):
        species_name, table_id, *_ = source
        source_path = NASA_DATA / f"{table_id}.json"
        expected_sha = hashlib.sha256(source_path.read_bytes()).hexdigest()
        nasa_source = _nasa_record(table_id)
        assert nasa_source["record_id"] == table_id
        assert nasa_source["phase"] == "gas"
        source_row = next(
            row
            for row in gas_records
            if row["species_name"] == species_name
            and row.get("T_interval") == 1
        )
        assert source_row.get(
            "upstream_source_sha256",
            source_row.get("source", {}).get("upstream_source_sha256"),
        ) == (
            "fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363"
        )
        low_runtime = [1000, 1500] if species_name in {"Cd(g)", "PbO2(g)"} else [1200, 1500]
        intervals = (
            ((1, [1200, 3000], [1200, 3000]),)
            if table_id in build_gas_tables.HALOGEN_NASA_TABLES
            else (
                (1, [1500, 3000], [1500, 3000]),
                (2, low_runtime, [1200, 1500] if species_name == "NiO(g)" else [500, 1500]),
            )
        )
        for interval, runtime_range, source_range in intervals:
            record = next(
                row for row in gas_records
                if row["species_name"] == species_name
                and row.get("T_interval") == interval
            )
            assert record["table_id"] == table_id
            assert record["source_path"] == f"data-src/nasa-glenn/{table_id}.json"
            assert record["source_sha256"] == expected_sha
            assert record["authority"] == (
                "nasa_glenn_fitted_ionisation"
                if source in build_gas_tables.TRACE_ION_GAS_NASA_SOURCES
                else "nasa_glenn_fitted"
            )
            assert record["method"] == "fitted"
            assert record["T_range_K"] == runtime_range
            assert record.get("source_fit_range_K", runtime_range) == source_range

    condensate_records = [row for row in rows if row["table"] == "condensate"]
    for record in condensate_records:
        species_name = record["species_name"]
        if species_name not in {
            "Li2O(l)", "Rb2O(l)", "PbO(l)",
            "Cs2O(l)", "Cu2O(l)", "SnO(l)",
            "ZnO(l)", "CdO(l)", "Bi2O3(l)",
            "MnO(l)", "BeO(l)",
        }:
            continue
        source_path = ROOT / record["source_path"]
        assert record["source_sha256"] == hashlib.sha256(
            source_path.read_bytes()
        ).hexdigest()
        assert record["authority"] in {
            "janaf_fitted", "nasa_glenn_fitted", "published_fitted",
            "liquid_from_solid_estimate",
        }
        assert record["method"] in {
            "fitted",
            "generated_constant_cp_extrapolation_fit",
            "janaf_anchored_nasa_tail_fit",
            "liquid_from_solid_construction",
        }
        if species_name == "PbO(l)" and record["T_range_K"] == [1500, 3000]:
            tail_path = ROOT / record["tail_source_path"]
            assert record["tail_source_sha256"] == hashlib.sha256(
                tail_path.read_bytes()
            ).hexdigest()
        if species_name == "Cu2O(l)" and "tail_source_path" in record:
            tail_path = ROOT / record["tail_source_path"]
            assert record["tail_source_sha256"] == hashlib.sha256(
                tail_path.read_bytes()
            ).hexdigest()


def test_trace_gas_fits_match_every_declared_source_node(
    legacy_packaged_gas_pack,
) -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    rows = {
        (row["species_name"], row.get("T_interval", 1)): row
        for row in provenance["rows"]
        if row["table"] == "gas"
    }
    pack = legacy_packaged_gas_pack

    for species_name, table_id, *_ in build_gas_tables.TRACE_JANAF_GAS_SOURCES:
        source_rows = build_gas_tables._janaf_text_source_rows(JANAF_DATA, table_id)
        reference = source_rows[298.15]["formation_enthalpy"]
        for interval, t_min, t_max, source_min in (
            (1, 1500.0, 3000.0, 1500.0),
            (2, 1200.0, 1500.0, 500.0),
        ):
            row = _gas_row_for_interval(pack, species_name.removesuffix("(g)"), interval)
            residuals = []
            log_residuals = []
            for temperature, source in source_rows.items():
                if not source_min <= temperature <= t_max:
                    continue
                # JANAF Hf(298) + [H(T)-H(298)] - T*S gives J/mol after
                # converting its two enthalpy columns from kJ/mol.
                source_g = (
                    (reference + source["enthalpy_increment"]) * 1000.0
                    - temperature * source["entropy"]
                )
                residual = _janaf_gibbs(temperature, row) - source_g
                residuals.append(abs(residual))
                log_residuals.append(
                    abs(residual)
                    / (R_J_MOL_K * temperature * math.log(10.0))
                )
            record = rows[(species_name, interval)]
            assert residuals
            assert max(residuals) == pytest.approx(
                _fit_residual_metric(record, "max_residual_J_per_mol"), abs=1.0e-7
            )
            assert max(log_residuals) == pytest.approx(
                _fit_residual_metric(record, "max_residual_log10_K"), abs=1.0e-10
            )

    for species_name, table_id, *_ in build_gas_tables.TRACE_JANAF_YAML_GAS_SOURCES:
        source_rows = _complete_rows(table_id)
        reference = next(row for row in source_rows if row["temperature"] == 298.15)
        for record in (
            item for item in provenance["rows"]
            if item["table"] == "gas" and item["species_name"] == species_name
        ):
            interval = record.get("T_interval", 1)
            source_min, source_max = record.get(
                "source_fit_range_K", record["T_range_K"]
            )
            row = _gas_row_for_interval(
                pack, species_name.removesuffix("(g)"), interval
            )
            residuals = []
            log_residuals = []
            for source in source_rows:
                temperature = source["temperature"]
                if not source_min <= temperature <= source_max:
                    continue
                source_g = (
                    reference["formation_enthalpy"] + source["enthalpy_increment"]
                ) * 1000.0 - temperature * source["entropy"]
                residual = _janaf_gibbs(temperature, row) - source_g
                residuals.append(abs(residual))
                log_residuals.append(
                    abs(residual) / (R_J_MOL_K * temperature * math.log(10.0))
                )
            assert max(residuals) == pytest.approx(
                _fit_residual_metric(record, "max_residual_J_per_mol"), abs=1.0e-7
            )
            assert max(log_residuals) == pytest.approx(
                _fit_residual_metric(record, "max_residual_log10_K"), abs=1.0e-10
            )

    for species_name, table_id, *_ in (
        *build_gas_tables.TRACE_NASA_GAS_SOURCES,
        *build_gas_tables.TRACE_ION_GAS_NASA_SOURCES,
        *build_gas_tables.TRACE_ION_NASA_SOURCES,
    ):
        record = _nasa_record(table_id)
        intervals = (
            ((1, 1200.0, 3000.0),)
            if table_id in build_gas_tables.HALOGEN_NASA_TABLES
            else (
                (1, 1500.0, 3000.0),
                (2, 1200.0 if species_name == "NiO(g)" else 500.0, 1500.0),
            )
        )
        for interval, t_min, t_max in intervals:
            row = _gas_row_for_interval(pack, species_name.removesuffix("(g)"), interval)
            residuals = []
            log_residuals = []
            at_298 = build_gas_tables._nasa7_properties(record, 298.15)
            reference = float(record["delta_f_H_298_15"]["value"])
            for temperature in np.arange(t_min, t_max + 50.0, 100.0):
                properties = build_gas_tables._nasa7_properties(
                    record, float(temperature)
                )
                enthalpy = reference + R_J_MOL_K * (
                    float(temperature) * properties["h_rt"]
                    - 298.15 * at_298["h_rt"]
                )
                entropy = R_J_MOL_K * properties["s_R"]
                source_g = enthalpy - float(temperature) * entropy
                residual = _janaf_gibbs(float(temperature), row) - source_g
                residuals.append(abs(residual))
                log_residuals.append(
                    abs(residual)
                    / (R_J_MOL_K * float(temperature) * math.log(10.0))
                )
            provenance_row = rows[(species_name, interval)]
            assert max(residuals) == pytest.approx(
                _fit_residual_metric(provenance_row, "max_residual_J_per_mol"),
                abs=1.0e-7,
            ), f"{species_name} interval {interval}"
            assert max(log_residuals) == pytest.approx(
                _fit_residual_metric(provenance_row, "max_residual_log10_K"), abs=1.0e-10
            )



    for species_name, table_id, *_ in build_gas_tables.TRACE_JANAF_YAML_GAS_SOURCES:
        source_values = _record(table_id)["table"]["values"]
        intervals = (
            ((1, 1200.0, 3000.0),)
            if table_id in build_gas_tables.HALOGEN_JANAF_TABLES
            else (
                (1, 1500.0, 3000.0),
                (2, 500.0, 1500.0),
            )
        )
        for interval, source_min, source_max in intervals:
            row = _gas_row_for_interval(
                pack, species_name.removesuffix("(g)"), interval
            )
            residuals = [
                abs(
                    _janaf_gibbs(float(value["temperature"]["value"]), row)
                    - _janaf_apparent_gibbs(
                        table_id, float(value["temperature"]["value"])
                    )
                )
                for value in source_values
                if source_min <= float(value["temperature"]["value"]) <= source_max
            ]
            record = rows[(species_name, interval)]
            assert residuals
            assert max(residuals) == pytest.approx(
                _fit_residual_metric(record, "max_residual_J_per_mol"), abs=1.0e-6
            )

    published_dir = ROOT / "data-src" / "published-thermo"
    for species_name, table_id, *_rest in build_gas_tables.TRACE_PUBLISHED_GAS_SOURCES:
        if table_id in {"NUREG-4308-TeO", "Kelley-584-SbO"}:
            continue
        source_limit = _rest[-1]
        split = (
            min(max(source_limit, 1500.0), 2000.0)
            if table_id.startswith(("P672-Te", "P672-Se", "P672-As", "P672-Sb", "P672-Tl"))
            else (2000.0 if table_id in {"P672-Rh-g", "P677-Re-g"} else 1500.0)
        )
        high_fit_start = math.floor(split / 100.0) * 100.0
        for interval, t_min, t_max, side in (
            (1, high_fit_start, 3000.0, "high"),
            (2, 1200.0, split, "low"),
        ):
            source_rows, reference, _source_limit = (
                build_gas_tables._published_gas_source_rows(
                    published_dir, table_id, breakpoint_side=side
                )
            )
            source_rows = build_gas_tables._constant_cp_rows_through(
                source_rows, t_max
            )
            temperatures = (
                [
                    temperature
                    for temperature in sorted(source_rows)
                    if t_min <= temperature <= t_max
                ]
                if table_id == "P677-Re-g"
                else np.arange(t_min, t_max + 50.0, 100.0)
            )
            row = _gas_row_for_interval(
                pack, species_name.removesuffix("(g)"), interval
            )
            residuals = []
            log_residuals = []
            for temperature in temperatures:
                source = source_rows[float(temperature)]
                source_g = (
                    reference + source["enthalpy_increment"]
                ) * 1000.0 - float(temperature) * source["entropy"]
                residual = _janaf_gibbs(float(temperature), row) - source_g
                residuals.append(abs(residual))
                log_residuals.append(
                    abs(residual)
                    / (R_J_MOL_K * float(temperature) * math.log(10.0))
                )
            provenance_row = rows[(species_name, interval)]
            assert max(residuals) == pytest.approx(
                _fit_residual_metric(provenance_row, "max_residual_J_per_mol"), abs=1.0e-7
            ), f"published {species_name} interval {interval}"
            assert max(log_residuals) == pytest.approx(
                _fit_residual_metric(provenance_row, "max_residual_log10_K"), abs=1.0e-10
            )


def test_trace_continuation_bands_are_truncated_at_each_source_limit() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    nasa_cards = sorted(
        path
        for path in (ROOT / "data-src" / "nasa-glenn").glob("NG-*.json")
        if path.stem not in {
            # NG-0074/0085/0086 are the Ag atom/ion cards; the other listed
            # records are the Mo/W channel cards. These added channels are not
            # inputs to the frozen envelope made from the original 44 cards.
            "NG-0074", "NG-0085", "NG-0086",
            "NG-0824", "NG-0825", "NG-0826", "NG-0827", "NG-0828",
            "NG-0829", "NG-0831", "NG-0832", "NG-0833", "NG-0834",
            "NG-1245", "NG-1246", "NG-1247", "NG-1249", "NG-1251",
            "NG-1253", "NG-1255", "NG-1256", "NG-1257", "NG-1258",
            "NG-1701", "NG-2013",
            "NG-0165", "NG-0166", "NG-0178", "NG-1168", "NG-1169",
            "NG-1181", "NG-1263", "NG-1264", "NG-1267", "NG-1269",
            "NG-1325", "NG-1917", "NG-2029",
            "NG-0926",
            "NG-1087", "NG-1088", "NG-1090", "NG-1092", "NG-1206",
            "NG-1224", "NG-1230", "NG-1235", "NG-1856", "NG-1857",
            "NG-1976", "NG-1977",
            "NG-0893", "NG-0901", "NG-0904",
            "NG-0494", "NG-0567",
            "NG-0185", "NG-0200", "NG-0205", "NG-0208", "NG-BeO-L-1352",
            "NG-0210", "NG-0211", "NG-0212",
            # The additional halide and elemental comparison cards are audited
            # by the dedicated channel band checks, outside this frozen set.
            "NG-0224", "NG-0467", "NG-0469", "NG-0470", "NG-0472",
            "NG-0511", "NG-0515", "NG-0524", "NG-0528", "NG-0704",
            "NG-0804", "NG-0806", "NG-0807", "NG-0809", "NG-0821",
            "NG-0937", "NG-1018", "NG-1019", "NG-1020", "NG-1022",
            "NG-1030", "NG-1031", "NG-1032", "NG-1033",
        }
    )
    expected_by_limit = {}
    for limit in (629.839, 1000.0, 1200.0, 1500.0, 1860.0, 2000.0):
        maximum = {}
        counts = {}
        for card_path in nasa_cards:
            record = build_gas_tables._load_record(card_path)
            try:
                at_limit = build_gas_tables._nasa7_properties(record, limit)
            except (KeyError, ValueError):
                continue
            cp = R_J_MOL_K * at_limit["cp_R"]
            enthalpy = R_J_MOL_K * limit * at_limit["h_rt"]
            entropy = R_J_MOL_K * at_limit["s_R"]
            for temperature in (1200, 1500, 1800, 2000, 2500, 3000):
                if temperature <= limit:
                    continue
                try:
                    actual = build_gas_tables._nasa7_properties(record, temperature)
                except (KeyError, ValueError):
                    continue
                if at_limit.get("region") != actual.get("region"):
                    continue
                held_g = (
                    enthalpy
                    + cp * (temperature - limit)
                    - temperature
                    * (entropy + cp * math.log(temperature / limit))
                )
                actual_g = R_J_MOL_K * temperature * (
                    actual["h_rt"] - actual["s_R"]
                )
                maximum[temperature] = max(
                    maximum.get(temperature, 0.0), abs(held_g - actual_g)
                )
                counts[temperature] = counts.get(temperature, 0) + 1
        assert all(count == 44 for count in counts.values())
        expected_by_limit[limit] = maximum

    nasa_continuation_keys = set()
    # Truncate each published card's Cp function at the row's own source
    # limit, hold Cp there, and compare G(T). Zero belongs only at the limit.
    for row in provenance["rows"]:
        band = _accuracy_band_value(row)
        if (
            row["table"] not in {"gas", "condensate"}
            or band is None
            or (
                band.get("kind") != "held_Cp_continuation_envelope"
                and "44 published NASA Glenn cards" not in band.get("method", "")
            )
        ):
            continue
        limit = float(row["extrapolation_source_limit_K"])
        if row["species_name"] in {"Tl(g)", "Tl2O(g)", "Rh(g)"}:
            nasa_continuation_keys.add(
                (row["species_name"], tuple(row["T_range_K"]))
            )
        assert limit in expected_by_limit
        values = band["values_J_per_mol"]
        limit_key = next(key for key in values if float(key) == limit)
        assert values[limit_key] == pytest.approx(0.0, rel=1.0e-13, abs=0.0)
        assert {float(key) for key in values} == {limit, *expected_by_limit[limit]}
        for temperature, expected in expected_by_limit[limit].items():
            value_key = next(key for key in values if float(key) == temperature)
            assert values[value_key] == pytest.approx(expected, abs=0.002)

    assert nasa_continuation_keys == {
        ("Tl(g)", (2000, 3000)),
        ("Tl2O(g)", (1200, 1500)),
        ("Tl2O(g)", (1500, 3000)),
        ("Rh(g)", (2000.0, 3000.0)),
    }

    liquid_tables = (
        "Na-013", "Mg-009", "Ca-028", "Al-100", "O-038",
        "Fe-019", "O-044", "Cr-015", "O-063",
    )
    liquid_continuations = {"BeO(l)", "Tl2O(l)"}
    liquid_continuation_keys = set()
    for row in provenance["rows"]:
        band = _accuracy_band_value(row) or {}
        method = band.get("method", "")
        if (
            row["table"] != "condensate"
            or row["species_name"] not in liquid_continuations
            or "nine JANAF parent-liquid tables" not in method
        ):
            continue
        limit = float(row["extrapolation_source_limit_K"])
        liquid_continuation_keys.add(
            (row["species_name"], tuple(row["T_range_K"]))
        )
        values = band["values_J_per_mol"]
        assert values[int(limit)] == pytest.approx(0.0, rel=1.0e-13, abs=0.0)
        expected = {}
        for temperature in values:
            temperature = float(temperature)
            errors = []
            for table_id in liquid_tables:
                table = build_gas_tables._load_record(
                    ROOT / "data-src" / "janaf" / f"{table_id}.yaml"
                )["table"]
                source = {
                    float(item["temperature"]["value"]): item
                    for item in table["values"]
                    if item["temperature"]["value"] is not None
                }

                def source_at(target: float) -> tuple[float, float, float]:
                    if target in source:
                        cells = source[target]
                    else:
                        lower = max(t for t in source if t < target)
                        upper = min(t for t in source if t > target)
                        fraction = (target - lower) / (upper - lower)
                        cells = {
                            key: {
                                "value": source[lower][key]["value"]
                                + fraction
                                * (
                                    source[upper][key]["value"]
                                    - source[lower][key]["value"]
                                )
                            }
                            for key in (
                                "heat_capacity", "entropy", "enthalpy_increment"
                            )
                        }
                    return (
                        float(cells["heat_capacity"]["value"]),
                        float(cells["entropy"]["value"]),
                        float(cells["enthalpy_increment"]["value"]) * 1000.0,
                    )

                cp_limit, entropy_limit, enthalpy_limit = source_at(limit)
                _cp_actual, entropy_actual, enthalpy_actual = source_at(temperature)
                held_g = (
                    enthalpy_limit
                    + cp_limit * (temperature - limit)
                    - temperature
                    * (
                        entropy_limit
                        + cp_limit * math.log(temperature / limit)
                    )
                )
                actual_g = enthalpy_actual - temperature * entropy_actual
                errors.append(abs(held_g - actual_g))
            expected[int(temperature)] = max(errors)
        assert set(values) == set(expected)
        for temperature, error in expected.items():
            assert values[temperature] == pytest.approx(error, abs=0.002)
    assert liquid_continuation_keys == {
        ("BeO(l)", (1200, 1500)),
        ("BeO(l)", (1500, 2000)),
        ("BeO(l)", (2000, 2500)),
        ("BeO(l)", (2500, 2851)),
        ("Tl2O(l)", (1200, 1600)),
        ("Tl2O(l)", (1600, 1650)),
        ("Tl2O(l)", (1650, 3000)),
    }


def test_published_source_data_flags_follow_source_limits() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    for row in provenance["rows"]:
        limit = row.get("extrapolation_source_limit_K")
        bounds = row.get("T_range_K")
        if (
            not row.get("source_path", "").startswith("data-src/published-thermo/")
            or limit is None
            or bounds is None
            or float(bounds[0]) < float(limit)
        ):
            continue
        assert row["source_data"] is False, (
            f"{row['species_name']} interval {bounds} starts at {bounds[0]} K, "
            f"at or above its {limit} K source limit"
        )


def test_burcat_metal_rows_keep_elemental_anchors_and_phase_steps(
    packaged_gas_pack,
) -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    rows = provenance["rows"]
    for element, gas_id, source_file, marker, expected_parent in (
        ("Hg", "BU-2587", "burcat-hg.json", 629.839, "Hg(l)"),
        ("Au", "BU-0056", "burcat-au.json", 1337.0, "Au(l)"),
        ("Pd", "BU-3112", "burcat-pd.json", 1827.0, "Pd(l)"),
        ("Pt", "BU-3122", "burcat-pt.json", 2042.0, "Pt(l)"),
        ("Ir", "BU-2613", "burcat-ir.json", 2720.0, "Ir(l)"),
        ("Os", "BURCAT-OS-G", "burcat-os.json", 3300.0, "Os(cr)"),
    ):
        source_path = ROOT / "data-src" / "published-thermo" / source_file
        digest = hashlib.sha256(source_path.read_bytes()).hexdigest()
        source = json.loads(source_path.read_text(encoding="utf-8"))
        gas_record = source["records"][f"{element}(g)"]
        anchor = float(gas_record["delta_f_H_298_15_kJ_mol"])
        card_h298 = build_gas_tables._burcat7_properties(
            gas_record["low_coefficients"], 298.15
        )["h_J_mol"]
        assert abs(card_h298 - anchor * 1000.0) <= 5.0
        metal_rows = [
            row for row in rows
            if row.get("source_path") == f"data-src/published-thermo/{source_file}"
        ]
        assert metal_rows
        assert all(row["source_sha256"] == digest for row in metal_rows)
        assert all(row["source"]["citation"].startswith("Burcat and Ruscic") for row in metal_rows)
        phase_rows = [row for row in metal_rows if row["table"] == "condensate"]
        assert any(row["species_name"] == expected_parent for row in phase_rows)
        if element == "Hg":
            continuation = next(row for row in phase_rows if row["species_name"] == "Hg(l)")
            assert continuation["extrapolation_source_limit_K"] == pytest.approx(marker)
            assert continuation["source_data"] is False
            assert _accuracy_band_value(continuation)["values_J_per_mol"]["3000"] == pytest.approx(25958.952)
        else:
            crystal = next(row for row in phase_rows if row["species_name"] == f"{element}(cr)")
            if element == "Os":
                assert crystal["T_range_K"] == [1200.0, 3000.0]
                assert "fit_step_at_K" not in crystal
            else:
                assert crystal["fit_step_at_K"] == pytest.approx(marker)
            assert crystal["source_data"] is True
    os_pressure = evaluate_gas(
        {"Os": 1.0}, 1500.0, 1e-10, packaged_gas_pack, gas_species=("Os",)
    )["Os"]
    assert math.isfinite(os_pressure) and os_pressure > 0.0


def test_pankratz_b677_re_rows_and_constructed_re2o7_are_flagged(
    packaged_gas_pack,
) -> None:
    source_path = PUBLISHED_DATA / "pankratz-bulletin-677-re.json"
    source_bytes = source_path.read_bytes()
    digest = hashlib.sha256(source_bytes).hexdigest()
    source = json.loads(source_bytes)
    assert digest == "eef8111d1c3611487c667c000434986851b2f237f278dd30e0e4365012364251"
    assert {
        "P677-Re-g", "P677-Re-cr", "P677-ReO2-c", "P677-ReO3-c", "P677-Re2O7-l"
    } <= set(source["tables"])
    assert source["vapor_pressure_sources"]["Smith_Line_Bell_1952"][
        "measured_points_temperature_C_pressure_mmHg"
    ]
    battles = source["vapor_pressure_sources"]["Battles_Gundersen_Edwards_1968"]
    assert battles["runtime_construction_equilibrium"]["temperature_range_K"] == [961, 1087]
    assert "only a <3-5% abundance upper bound" in source[
        "vapor_pressure_sources"]["constructed_Re2O7_gas"]["declined_ReO3_g"]

    source_manifest = yaml.safe_load(
        (ROOT / "data-src/published-thermo/PROVENANCE.yaml").read_text(encoding="utf-8")
    )
    manifest_row = next(
        row for row in source_manifest["records"]
        if row["record_id"] == "Pankratz-B677-Re-and-oxides"
    )
    assert manifest_row["source_sha256"] == digest

    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    rows = [row for row in provenance["rows"] if row.get("source_path") == str(
        source_path.relative_to(ROOT)
    )]
    assert rows
    assert all(row["source_sha256"] == digest for row in rows)
    re2o7_provenance = [row for row in rows if row["species_name"] == "Re2O7(g)"]
    assert {tuple(row["T_range_K"]) for row in re2o7_provenance} == {
        (504, 598), (614, 633), (961.0, 1087.0), (1087.0, 3000.0)
    }
    assert all(row["source_data"] is False for row in re2o7_provenance)
    smith_ranges = {
        tuple(row["source_fit_range_K"])
        for row in re2o7_provenance
        if "SMITH" in row["runtime_ref"]
    }
    assert smith_ranges == {(503.15, 598.15), (613.15, 633.15)}
    assert all(
        tuple(row["source_fit_range_K"]) == tuple(row["T_range_K"])
        for row in re2o7_provenance
        if "SMITH" not in row["runtime_ref"]
    )
    smith_rows = [row for row in re2o7_provenance if "SMITH" in row["runtime_ref"]]
    battles_rows = [row for row in re2o7_provenance if "BATTLES" in row["runtime_ref"]]
    continuation_rows = [row for row in re2o7_provenance if "CONT" in row["runtime_ref"]]
    assert len(smith_rows) == 2
    assert len(battles_rows) == len(continuation_rows) == 1
    assert all(
        row["accuracy_band"]["value"]["kind"] == "Smith_pressure_fit_scatter"
        and max(row["accuracy_band"]["value"]["values_J_per_mol"].values())
        < 2300
        for row in smith_rows
    )
    assert smith_rows[0]["accuracy_band"]["value"]["values_J_per_mol"][598.15] == pytest.approx(
        1505.634
    )
    assert smith_rows[1]["accuracy_band"]["value"]["values_J_per_mol"][633.15] == pytest.approx(
        1593.734
    )
    assert battles_rows[0]["accuracy_band"]["value"]["values_J_per_mol"][
        1087
    ] == pytest.approx(5755.201)
    assert continuation_rows[0]["accuracy_band"]["value"]["values_J_per_mol"][
        3000
    ] == pytest.approx(11065.670)
    assert {source["doi"] for source in smith_rows[0]["additional_sources"]} == {
        "10.1021/ja01139a522"
    }
    assert {source["doi"] for source in battles_rows[0]["additional_sources"]} == {
        "10.1021/j100858a005"
    }

    constructed = build_gas_tables._fit_re2o7_constructed_gas_rows(PUBLISHED_DATA)
    assert [row["T_interval"] for row in constructed] == ["1", "2", "3", "4"]
    assert float(constructed[0]["_max_log10_pressure_residual"]) == pytest.approx(
        0.1314799
    )
    assert max(float(row["_max_residual_J_per_mol"]) for row in constructed) < 1e-3

    pack = packaged_gas_pack
    re_rows = pack.gas_df.loc["Re(g)"]
    assert set(re_rows["Ref"]) == {"P677-Re-g", "P677-Re-g-CONT-2000"}
    re_parent_rows = pack.oxide_df.loc["Re(cr)"]
    assert set(re_parent_rows["Ref"]) == {
        "P677-Re-cr-LOW-1200", "P677-Re-cr", "P677-Re-cr-CONT-2000"
    }
    assert set(pack.gas_df.loc["Re2O7(g)"]["Ref"]) == {
        "P677-Re2O7-g-SMITH-EST-598",
        "P677-Re2O7-g-SMITH-EST-633",
        "P677-Re2O7-g-BATTLES-EST-961-1087",
        "P677-Re2O7-g-EST-CONT-1087",
    }

    re = evaluate_gas({"Re": 1.0}, 2500.0, 1e-10, pack, gas_species=("Re",))
    assert re["Re"] > 0.0
    assert "flagged g-phase continuation above the 2000 K source limit" in re.domain_flags["Re"]
    re2o7 = evaluate_gas({"Re": 1.0}, 1500.0, 1e-10, pack, gas_species=("Re2O7",))
    assert re2o7["Re2O7"] > 0.0
    assert "constructed Re2O7(g)" in re2o7.domain_flags["Re2O7"]
    assert "961-1087 K" in re2o7.domain_flags["Re2O7"]
    assert "±6.9 kJ/mol" in re2o7.domain_flags["Re2O7"]
    smith_re2o7 = evaluate_gas(
        {"Re": 1.0}, 550.0, 1e-10, pack, gas_species=("Re2O7",)
    )
    assert smith_re2o7["Re2O7"] > 0.0
    assert "Smith 1952 measured vapor pressure" in smith_re2o7.domain_flags["Re2O7"]
    assert "±1.4 kJ/mol" in smith_re2o7.domain_flags["Re2O7"]
    assert "outside declared G(T) interval for 'Re(cr)'" not in (
        smith_re2o7.domain_flags["Re2O7"]
    )
    battles_re2o7 = evaluate_gas(
        {"Re": 1.0}, 1000.0, 1e-10, pack, gas_species=("Re2O7",)
    )
    assert battles_re2o7["Re2O7"] > 0.0
    assert "Battles vapor-pressure equilibrium measured at 961-1087 K" in (
        battles_re2o7.domain_flags["Re2O7"]
    )
    re2o7_lower_f_o2 = evaluate_gas(
        {"Re": 1.0}, 1500.0, 1e-12, pack, gas_species=("Re2O7",)
    )["Re2O7"]
    assert re2o7["Re2O7"] / re2o7_lower_f_o2 == pytest.approx(1e7)
    parent, n_gas, n_o2 = _SF04_REACTIONS["Re2O7"]
    parent_atoms = _formula_atoms(parent)
    assert parent == "Re"
    gas_atoms = _formula_atoms("Re2O7")
    assert parent_atoms["Re"] == pytest.approx(n_gas * gas_atoms["Re"])
    assert parent_atoms.get("O", 0) == pytest.approx(
        n_gas * gas_atoms.get("O", 0) + 2.0 * n_o2, rel=1e-6, abs=0
    )


@pytest.mark.parametrize(
    ("element", "marker", "temperatures"),
    (
        ("Hg", 629.839, (629.88, 1200.0, 1800.0, 3000.0)),
        ("Au", 1337.0, (1200.0, 1336.999, 1337.0, 1800.0, 3000.0)),
        ("Pd", 1827.0, (1200.0, 1800.0, 1826.999, 1827.0, 3000.0)),
        ("Pt", 2042.0, (1200.0, 1800.0, 2041.999, 2042.0, 2500.0, 3000.0)),
        ("Ir", 2720.0, (1200.0, 1800.0, 2719.999, 2720.0, 2500.0, 3000.0)),
        ("Os", 3300.0, (1200.0, 1800.0, 2999.0, 3000.0)),
    ),
)
def test_burcat_metal_absolute_k_matches_runtime_and_is_continuous(
    element: str,
    marker: float,
    temperatures: tuple[float, ...],
    packaged_gas_pack,
) -> None:
    """Compare runtime p(a=1) with raw Burcat G on the elemental scale.

    Premise: K=exp(-(Ggas-Gmetal)/(RT)) and each selected Burcat block has
    absolute H,S functions. Algebra: independently calculate G=H-T*S from
    the block valid at T, without block-local H(298.15) subtraction. Units:
    G is J/mol, R is J/(mol K), and K and p/p° are dimensionless. Sanity:
    raw crystal/liquid K agrees across each printed melting marker.
    """
    source_path = PUBLISHED_DATA / f"burcat-{element.lower()}.json"
    source = json.loads(source_path.read_text(encoding="utf-8"))["records"]
    pack = packaged_gas_pack

    def gibbs(record: dict[str, object], temperature: float, *, gas: bool) -> float:
        if gas:
            coefficients = (
                record["high_coefficients"]
                if temperature >= 1000.0
                else record["low_coefficients"]
            )
        elif temperature >= 1000.0 and "high_coefficients" in record:
            coefficients = record["high_coefficients"]
        else:
            coefficients = record["coefficients"]
        properties = build_gas_tables._burcat7_properties(coefficients, temperature)
        return properties["h_J_mol"] - temperature * properties["s_J_molK"]

    gas_record = source[f"{element}(g)"]
    for temperature in temperatures:
        phase = "l" if element == "Hg" or temperature >= marker else "cr"
        parent_record = source[f"{element}({phase})"]
        absolute_k = math.exp(
            -(
                gibbs(gas_record, temperature, gas=True)
                - gibbs(parent_record, temperature, gas=False)
            )
            / (R_J_MOL_K * temperature)
        )
        runtime = evaluate_gas(
            {element: 1.0}, temperature, 1.0, pack, gas_species=(element,)
        )[element]
        assert runtime == pytest.approx(absolute_k, rel=0.02, abs=0)
        if element == "Au" and temperature < marker:
            assert species_thermo("Au", "cr", temperature, pack).Cp_J_molK > 0.0

    if element != "Hg":
        gas_g = gibbs(gas_record, marker, gas=True)
        crystal_g = gibbs(source[f"{element}(cr)"], marker, gas=False)
        liquid_g = gibbs(source[f"{element}(l)"], marker, gas=False)
        k_crystal = math.exp(-(gas_g - crystal_g) / (R_J_MOL_K * marker))
        k_liquid = math.exp(-(gas_g - liquid_g) / (R_J_MOL_K * marker))
        assert k_crystal == pytest.approx(k_liquid, rel=5.0e-5)


@pytest.mark.parametrize(
    ("element", "temperature", "relative_tolerance"),
    (("Hg", 629.88, 0.02), ("Au", 3129.0, 0.5), ("Pd", 3236.0, 0.05), ("Pt", 4098.0, 0.3), ("Ir", 4800.0, 0.4)),
)
def test_burcat_metal_boiling_pressure_is_near_one_bar(
    element: str,
    temperature: float,
    relative_tolerance: float,
    packaged_gas_pack,
) -> None:
    """Boiling-point check: unit metal activity gives p near the 1-bar scale."""
    pressure = evaluate_gas(
        {element: 1.0}, temperature, 1.0, packaged_gas_pack, gas_species=(element,)
    )[element]
    assert pressure == pytest.approx(1.0, rel=relative_tolerance)


def test_pto2_absolute_k_uses_elemental_pt_and_o2_references(packaged_gas_pack) -> None:
    """PtO2's exponent is +1 and its K uses Pt(cr/l) plus O2(g) references."""
    source = json.loads(
        (PUBLISHED_DATA / "burcat-pt.json").read_text(encoding="utf-8")
    )["records"]
    pack = packaged_gas_pack

    def gibbs(record: dict[str, object], temperature: float) -> float:
        coefficients = (
            record["high_coefficients"]
            if temperature >= 1000.0 and "high_coefficients" in record
            else record.get("coefficients", record.get("low_coefficients"))
        )
        properties = build_gas_tables._burcat7_properties(coefficients, temperature)
        return properties["h_J_mol"] - temperature * properties["s_J_molK"]

    for temperature in (1500.0, 1800.0, 2000.0, 2041.999, 2042.0, 2500.0, 3000.0):
        parent_key = "Pt(cr)" if temperature < 2042.0 else "Pt(l)"
        delta_g = (
            gibbs(source["PtO2(g)"], temperature)
            - gibbs(source[parent_key], temperature)
            - species_thermo("O2", "g", temperature, pack).G_J_mol
        )
        absolute_k = math.exp(-delta_g / (R_J_MOL_K * temperature))
        pressure = evaluate_gas(
            {"Pt": 1.0}, temperature, 1.0, pack, gas_species=("PtO2",)
        )["PtO2"]
        assert pressure == pytest.approx(absolute_k, rel=0.02)

    marker = 2042.0
    crystal_k = math.exp(-(
        gibbs(source["PtO2(g)"], marker)
        - gibbs(source["Pt(cr)"], marker)
        - species_thermo("O2", "g", marker, pack).G_J_mol
    ) / (R_J_MOL_K * marker))
    liquid_k = math.exp(-(
        gibbs(source["PtO2(g)"], marker)
        - gibbs(source["Pt(l)"], marker)
        - species_thermo("O2", "g", marker, pack).G_J_mol
    ) / (R_J_MOL_K * marker))
    assert crystal_k == pytest.approx(liquid_k, rel=5.0e-5)


def test_pto2_continuation_band_recomputes_from_its_2000_k_limit(
    packaged_gas_pack,
) -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    row = next(
        item for item in provenance["rows"]
        if item["table"] == "gas" and item["species_name"] == "PtO2(g)"
        and item.get("T_interval") == 3
    )
    assert row["source_data"] is True
    assert row["extrapolation_source_limit_K"] == 2000.0
    continuation = evaluate_gas(
        {"Pt": 1.0}, 2500.0, 1.0e-10, packaged_gas_pack,
        gas_species=("PtO2",), allow_extrapolation=True,
    )
    assert "flagged g-phase continuation above the 2000 K source limit" in (
        continuation.domain_flags["PtO2"]
    )
    band = _accuracy_band_value(row)
    assert band["kind"] == "constant_Cp_alternative_continuation_envelope"
    source = json.loads(
        (PUBLISHED_DATA / "burcat-pt.json").read_text(encoding="utf-8")
    )["records"]["PtO2(g)"]
    coefficients = source["high_coefficients"]
    limit = 2000.0
    at_limit = build_gas_tables._burcat7_properties(coefficients, limit)
    cp = R_J_MOL_K * at_limit["cp_R"]
    values = {float(T): float(value) for T, value in band["values_J_per_mol"].items()}
    assert values[limit] == pytest.approx(0.0, rel=1.0e-13, abs=0.0)
    assert set(values) == set(map(float, range(2000, 3001, 100)))
    for temperature, actual_band in values.items():
        properties = build_gas_tables._burcat7_properties(coefficients, temperature)
        held_h = at_limit["h_J_mol"] + cp * (temperature - limit)
        held_s = at_limit["s_J_molK"] + cp * math.log(temperature / limit)
        expected = abs(
            properties["h_J_mol"] - temperature * properties["s_J_molK"]
            - held_h + temperature * held_s
        )
        assert actual_band == pytest.approx(expected, abs=0.001)


def test_pto2_mixed_oxygen_reference_band_recomputes_from_source_cards() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    rows = [
        row for row in provenance["rows"]
        if row["table"] == "gas" and row["species_name"] == "PtO2(g)"
    ]
    source = json.loads(
        (PUBLISHED_DATA / "burcat-o2-reference.json").read_text(encoding="utf-8")
    )["records"]["O2(g)"]
    by_interval = {row["T_interval"]: row for row in rows}
    assert set(by_interval) == {1, 2, 3}
    for interval, row in by_interval.items():
        band = next(
            item for item in _accuracy_band_values(row)
            if item.get("kind") == "mixed_source_parent_scale_inconsistency"
        )
        values = {
            int(temperature): float(value)
            for temperature, value in band["values_J_per_mol"].items()
        }
        low, high = map(int, row["T_range_K"])
        assert set(values) == set(range(low, high + 1, 100))
        for temperature, actual in values.items():
            coefficients = source[
                "high_coefficients" if temperature >= 1000.0 else "low_coefficients"
            ]
            properties = build_gas_tables._burcat7_properties(
                coefficients, float(temperature)
            )
            burcat_g = properties["h_J_mol"] - temperature * properties["s_J_molK"]
            janaf_g = _janaf_apparent_gibbs("O-029", float(temperature))
            assert actual == pytest.approx(abs(burcat_g - janaf_g), abs=0.001)


def test_pankratz_ru_absolute_k_and_printed_reaction_cells_close(
    packaged_gas_pack,
) -> None:
    source = json.loads(
        (PUBLISHED_DATA / "pankratz-ru.json").read_text(encoding="utf-8")
    )["tables"]
    pack = packaged_gas_pack

    def gibbs(record: dict[str, object], temperature: float) -> float:
        node = next(row for row in record["nodes"] if row[0] == temperature)
        return (
            float(record["formation_enthalpy_298_kcal_mol"]) * 4184.0
            + float(node[3]) * 4184.0
            - temperature * float(node[2]) * 4.184
        )

    gas_record = source["P672-Ru-g"]
    parent_crystal = source["P672-Ru-cr"]
    parent_liquid = source["P672-Ru-l"]
    for temperature, parent in (
        (1500.0, parent_crystal), (1800.0, parent_crystal),
        (2607.0, parent_liquid), (2700.0, parent_liquid), (3000.0, parent_liquid),
    ):
        absolute_k = math.exp(
            -(gibbs(gas_record, temperature) - gibbs(parent, temperature))
            / (R_J_MOL_K * temperature)
        )
        pressure = evaluate_gas(
            {"Ru": 1.0}, temperature, 1.0, pack, gas_species=("Ru",)
        )["Ru"]
        assert pressure == pytest.approx(absolute_k, rel=0.02, abs=0)

    marker = 2607.0
    gas_g = gibbs(gas_record, marker)
    crystal_k = math.exp(
        -(gas_g - gibbs(parent_crystal, marker)) / (R_J_MOL_K * marker)
    )
    liquid_k = math.exp(
        -(gas_g - gibbs(parent_liquid, marker)) / (R_J_MOL_K * marker)
    )
    assert crystal_k == pytest.approx(liquid_k, rel=5.0e-5)

    for temperature, printed_log_k in gas_record["reaction_log10_Kf_nodes"]:
        parent = parent_crystal if temperature < marker else parent_liquid
        calculated_log_k = math.log10(math.exp(
            -(gibbs(gas_record, temperature) - gibbs(parent, temperature))
            / (R_J_MOL_K * temperature)
        ))
        assert calculated_log_k == pytest.approx(printed_log_k, abs=0.001)


def test_pankratz_ru_vapor_pressure_matches_measured_source_range(
    packaged_gas_pack,
) -> None:
    """Compare inside the measured range instead of extrapolating to boiling."""
    pack = packaged_gas_pack
    for temperature in (2000.0, 2377.0):
        pressure_bar = evaluate_gas(
            {"Ru": 1.0}, temperature, 1.0, pack, gas_species=("Ru",)
        )["Ru"]
        measured_atm = 10.0 ** (7.500 - 32769.0 / temperature)
        assert pressure_bar == pytest.approx(measured_atm * 1.01325, rel=0.6)


def test_pankratz_rh_absolute_k_and_printed_reaction_cells_close(
    packaged_gas_pack,
) -> None:
    source = json.loads(
        (PUBLISHED_DATA / "pankratz-rh.json").read_text(encoding="utf-8")
    )["tables"]
    pack = packaged_gas_pack

    def gibbs(record: dict[str, object], temperature: float) -> float:
        node = next(row for row in record["nodes"] if row[0] == temperature)
        return (
            float(record["formation_enthalpy_298_kcal_mol"]) * 4184.0
            + float(node[3]) * 4184.0
            - temperature * float(node[2]) * 4.184
        )

    gas_record = source["P672-Rh-g"]
    gas_nodes = {
        float(row[0]): {
            "heat_capacity": float(row[1]) * 4.184,
            "entropy": float(row[2]) * 4.184,
            "enthalpy_increment": float(row[3]) * 4.184,
        }
        for row in gas_record["nodes"]
    }
    gas_nodes = build_gas_tables._constant_cp_rows_through(gas_nodes, 3000.0)
    parent_crystal = source["P672-Rh-cr"]
    parent_liquid = source["P672-Rh-l"]
    liquid_nodes = {
        float(row[0]): {
            "heat_capacity": float(row[1]) * 4.184,
            "entropy": float(row[2]) * 4.184,
            "enthalpy_increment": float(row[3]) * 4.184,
        }
        for row in parent_liquid["nodes"]
    }
    liquid_nodes = build_gas_tables._constant_cp_rows_through(liquid_nodes, 3000.0)

    for temperature in (1200.0, 1500.0, 1800.0, 2000.0, 2500.0, 3000.0):
        gas_g = (
            float(gas_record["formation_enthalpy_298_kcal_mol"]) * 4184.0
            + gas_nodes[temperature]["enthalpy_increment"] * 1000.0
            - temperature * gas_nodes[temperature]["entropy"]
        )
        parent = parent_crystal if temperature < 2237.0 else parent_liquid
        if temperature <= 2237.0:
            parent_g = gibbs(parent, temperature)
        else:
            source_node = liquid_nodes[temperature]
            parent_g = (
                float(parent["formation_enthalpy_298_kcal_mol"]) * 4184.0
                + source_node["enthalpy_increment"] * 1000.0
                - temperature * source_node["entropy"]
            )
        absolute_k = math.exp(-(gas_g - parent_g) / (R_J_MOL_K * temperature))
        pressure = evaluate_gas(
            {"Rh": 1.0}, temperature, 1.0, pack, gas_species=("Rh",),
            allow_extrapolation=True,
        )["Rh"]
        assert pressure == pytest.approx(absolute_k, rel=0.03, abs=0)

    marker = 2237.0
    limit_node = gas_nodes[2000.0]
    held_cp = limit_node["heat_capacity"]
    gas_g = (
        float(gas_record["formation_enthalpy_298_kcal_mol"]) * 4184.0
        + limit_node["enthalpy_increment"] * 1000.0
        + held_cp * (marker - 2000.0)
        - marker * (limit_node["entropy"] + held_cp * math.log(marker / 2000.0))
    )
    crystal_k = math.exp(-(gas_g - gibbs(parent_crystal, marker)) / (R_J_MOL_K * marker))
    liquid_k = math.exp(-(gas_g - gibbs(parent_liquid, marker)) / (R_J_MOL_K * marker))
    assert crystal_k == pytest.approx(liquid_k, rel=2.0e-4)

    for temperature, printed_log_k in gas_record["reaction_log10_Kf_nodes"]:
        parent = parent_crystal if temperature < marker else parent_liquid
        calculated = math.log10(math.exp(
            -(gibbs(gas_record, temperature) - gibbs(parent, temperature))
            / (R_J_MOL_K * temperature)
        ))
        assert calculated == pytest.approx(printed_log_k, abs=0.001)


def test_pankratz_rh_vapor_pressure_matches_measured_source_range(
    packaged_gas_pack,
) -> None:
    pressure_bar = evaluate_gas(
        {"Rh": 1.0}, 2000.0, 1.0, packaged_gas_pack, gas_species=("Rh",)
    )["Rh"]
    measured_atm = 10.0 ** (6.894 - 27276.0 / 2000.0)
    assert pressure_bar == pytest.approx(measured_atm * 1.01325, rel=0.15)


def test_burcat_ir_vapor_pressure_matches_measured_source_range(
    packaged_gas_pack,
) -> None:
    pressure_bar = evaluate_gas(
        {"Ir": 1.0}, 2200.0, 1.0, packaged_gas_pack, gas_species=("Ir",)
    )["Ir"]
    measured_atm = 10.0 ** (7.139 - 33337.0 / 2200.0)
    assert pressure_bar == pytest.approx(measured_atm * 1.01325, rel=0.15)


def test_pankratz_rh_liquid_continuation_band_recomputes_from_source_limit(
    packaged_gas_pack,
) -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    rows = provenance["rows"]
    source = json.loads(
        (PUBLISHED_DATA / "pankratz-rh.json").read_text(encoding="utf-8")
    )["tables"]
    liquid_band = next(
        _accuracy_band_value(row) for row in rows
        if row.get("species_name") == "Rh(l)"
        and row.get("extrapolation_source_limit_K") == 2500.0
    )
    assert liquid_band["kind"] == "printed_Cp_rounding_envelope"
    liquid_values = {
        float(T): float(value)
        for T, value in liquid_band["values_J_per_mol"].items()
    }
    assert set(liquid_values) == set(map(float, range(2500, 3001, 100)))
    for temperature, actual in liquid_values.items():
        expected = abs(
            0.0005 * 4.184
            * ((temperature - 2500.0) - temperature * math.log(temperature / 2500.0))
        )
        assert actual == pytest.approx(expected, abs=0.001)

    gas_continuation = evaluate_gas(
        {"Rh": 1.0}, 2500.0, 1.0, packaged_gas_pack, gas_species=("Rh",),
        allow_extrapolation=True,
    )
    parent_continuation = evaluate_gas(
        {"Rh": 1.0}, 2700.0, 1.0, packaged_gas_pack, gas_species=("Rh",),
        allow_extrapolation=True,
    )
    assert "flagged g-phase continuation" in gas_continuation.domain_flags["Rh"]
    assert "flagged l-phase continuation" in parent_continuation.domain_flags["Rh"]


def test_trace_nasa_card_thermal_increments_are_zero_at_the_formation_anchor() -> None:
    for _species_name, table_id, *_ in build_gas_tables.TRACE_NASA_GAS_SOURCES:
        record = _nasa_record(table_id)
        thermal = build_gas_tables._nasa_card_thermal_rows(record, [298.15])
        assert thermal[0]["enthalpy_increment"] == pytest.approx(0.0, abs=1.0e-12)


def test_beryllium_nasa_formation_anchors_and_liquid_source_limit() -> None:
    expected_j_per_mol = {
        "NG-0185": 324000.0,
        "NG-0200": 128940.304,
        "NG-0205": 637543.318,
        "NG-0208": -37033.803,
        "NG-0210": -411635.309,
        "NG-0211": -1023720.628,
        "NG-0212": -1649294.582,
    }
    for table_id, expected in expected_j_per_mol.items():
        record = _nasa_record(table_id)
        assert record["delta_f_H_298_15"]["value"] == pytest.approx(expected)
        thermal = build_gas_tables._nasa_card_thermal_rows(record, [298.15])
        assert thermal[0]["enthalpy_increment"] == pytest.approx(0.0, abs=1e-12)

    liquid = build_gas_tables._nasa_liquid_record(
        NASA_DATA, "BeO(l)", "NG-BeO-L-1352"
    )
    assert liquid["record_id"] == "NG-BeO-L-1352"
    assert liquid["phase"] == "L"
    assert liquid["delta_f_H_298_15"]["value"] == pytest.approx(-609400.0)
    assert liquid["intervals"][0]["T_min_K"]["value"] == 2851.0
    assert liquid["citation_as_published"].startswith("Liquid. Gurvich,1996a")
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    parent_rows = [
        row for row in provenance["rows"]
        if row["table"] == "condensate" and row["species_name"] == "BeO(l)"
    ]
    assert [row["T_range_K"] for row in parent_rows] == [
        [1200, 1500], [1500, 2000], [2000, 2500], [2500, 2851], [2851, 3000],
    ]
    assert all(
        row["source_data"] is False
        and row["extrapolation_source_limit_K"] == 2851
        for row in parent_rows[:-1]
    )
    assert parent_rows[-1]["source_data"] is True


def test_thallium_pankratz_anchors_closure_and_printed_limits() -> None:
    bundle = json.loads(
        (PUBLISHED_DATA / "pankratz-bulletin-672.json").read_text(
            encoding="utf-8"
        )
    )["tables"]
    expected = {
        "P672-Tl-g": ("Printed p. 439", 43.250, 2000.0),
        "P672-Tl2O-g": ("Printed p. 441", 1.500, 1000.0),
        "P672-Tl2O-l": ("Printed p. 440", -40.400, 1000.0),
    }
    gas_constant_kcal = R_J_MOL_K / 4184.0
    for table_id, (page, anchor, source_limit) in expected.items():
        record = bundle[table_id]
        assert page in record["source_note"]
        if table_id == "P672-Tl-g":
            # The 900-1746 K constant-Cp note is on the metal table (p. 438),
            # not the gas page, whose printed Cp rises over that span.
            assert "printed on p. 438" in record["source_note"]
            assert "The source states" not in record["source_note"]
        assert record["formation_enthalpy_298_kcal_mol"] == pytest.approx(anchor)
        assert record["source_limit_K"] == source_limit
        assert max(node[0] for node in record["nodes"]) == source_limit
        assert record["nodes"][0][0] == pytest.approx(298.15)
        assert record["nodes"][0][3] == pytest.approx(0.0, rel=1e-6, abs=0)
        for temperature, _delta_h, delta_g, log_k in record["formation_nodes"]:
            assert delta_g + 2.303 * gas_constant_kcal * temperature * log_k == pytest.approx(
                0.0, abs=0.01
            )

    gas_rows = [
        row for row in yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))["rows"]
        if row.get("source_path") == "data-src/published-thermo/pankratz-bulletin-672.json"
        and row["species_name"] in {"Tl(g)", "Tl2O(g)"}
    ]
    assert gas_rows
    for row in gas_rows:
        limit = 2000 if row["species_name"] == "Tl(g)" else 1000
        if row["T_range_K"][0] >= limit:
            assert row["extrapolation_source_limit_K"] == limit
            assert row["source_data"] is False
        else:
            assert row["source_data"] is True
    parent_rows = [
        row for row in yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))["rows"]
        if row["table"] == "condensate" and row["species_name"] == "Tl2O(l)"
    ]
    assert [row["T_range_K"] for row in parent_rows] == [
        [1200, 1600], [1600, 1650], [1650, 3000],
    ]
    assert all(
        row["source_data"] is False
        and row["extrapolation_source_limit_K"] == 1000
        for row in parent_rows
    )


def test_trace_condensate_fits_match_janaf_and_nasa_source_nodes(
    packaged_gas_pack,
) -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    rows = [row for row in provenance["rows"] if row["table"] == "condensate"]
    pack = packaged_gas_pack

    def fitted_row(species_name: str, t_min: float) -> pd.Series:
        matches = pack.oxide_df.loc[
            (pack.oxide_df.index == species_name)
            & (pack.oxide_df["T_min"].astype(float) == t_min)
        ]
        assert len(matches) == 1
        return matches.iloc[0]

    def source_janaf_g(table_id: str, temperature: float) -> float:
        if (JANAF_DATA / f"{table_id}.yaml").is_file():
            return _janaf_apparent_gibbs(table_id, temperature)
        source_rows = build_gas_tables._janaf_text_source_rows(JANAF_DATA, table_id)
        reference = source_rows[298.15]["formation_enthalpy"]
        source = source_rows[temperature]
        return (
            (reference + source["enthalpy_increment"]) * 1000.0
            - temperature * source["entropy"]
        )

    def assert_residuals(
        species_name: str,
        row: pd.Series,
        source_nodes: list[tuple[float, float]],
    ) -> float:
        residual = max(
            abs(_lamor_gibbs(temperature, row) - source_g)
            for temperature, source_g in source_nodes
        )
        provenance_row = next(
            item
            for item in rows
            if item["species_name"] == species_name
            and item["T_range_K"]
            == [int(float(row["T_min"])), int(float(row["T_max"]))]
        )
        assert residual == pytest.approx(
            _fit_residual_metric(provenance_row, "max_residual_J_per_mol"), abs=1.0e-6
        )
        return residual

    li_source = {row["temperature"]: row for row in _complete_rows("Li-015")}
    for t_min, t_max in (
        (1200.0, 1400.0),
        (1400.0, 1980.0),
        (1980.0, 2000.0),
        (2000.0, 3000.0),
    ):
        li_nodes = [
            (temperature, source_janaf_g("Li-015", temperature))
            for temperature in li_source
            if max(700.0, t_min) <= temperature <= t_max
        ]
        assert_residuals("Li2O(l)", fitted_row("Li2O(l)", t_min), li_nodes)

    b_source = {row["temperature"]: row for row in _complete_rows("B-096")}
    for t_min, t_max, source_min in (
        (1200.0, 1500.0, 800.0),
        (1500.0, 3000.0, 1500.0),
    ):
        nodes = [
            (temperature, source_janaf_g("B-096", temperature))
            for temperature in b_source
            if source_min <= temperature <= t_max
        ]
        assert_residuals("B2O3(l)", fitted_row("B2O3(l)", t_min), nodes)

    te_source, te_reference, _te_limit = build_gas_tables._published_gas_source_rows(
        PUBLISHED_DATA, "P672-TeO2-l"
    )
    te_source = build_gas_tables._constant_cp_rows_through(te_source, 3000.0)
    for t_min, t_max in ((1200.0, 1500.0), (1500.0, 3000.0)):
        nodes = []
        for temperature, source in te_source.items():
            if t_min <= temperature <= t_max:
                source_g = (
                    te_reference + source["enthalpy_increment"]
                ) * 1000.0 - temperature * source["entropy"]
                nodes.append((temperature, source_g))
        assert assert_residuals(
            "TeO2(l)", fitted_row("TeO2(l)", t_min), nodes
        ) < 10.0

    se_config = json.loads(
        (ROOT / "data-src" / "liquid-from-solid-inputs.json").read_text(
            encoding="utf-8"
        )
    )["rows"]["SeO2"]
    _se_rows, se_construction, _se_alternate = (
        build_gas_tables._fit_liquid_from_solid_parent(
            PUBLISHED_DATA, "SeO2", se_config
        )
    )
    for t_min, t_max in ((1200.0, 1600.0), (1600.0, 1650.0), (1650.0, 3000.0)):
        nodes = [
            (float(t), se_construction.at(float(t)).gibbs_kj_mol * 1000.0)
            for t in np.arange(1200.0, 3000.0 + 1.0, 100.0)
            if t_min <= float(t) <= t_max
        ]
        assert assert_residuals(
            "SeO2(l)", fitted_row("SeO2(l)", t_min), nodes
        ) < 10.0

    as_config = json.loads(
        (ROOT / "data-src" / "liquid-from-solid-inputs.json").read_text(
            encoding="utf-8"
        )
    )["rows"]["As2O3"]
    _as_rows, as_construction, _as_alternate = (
        build_gas_tables._fit_liquid_from_solid_parent(
            PUBLISHED_DATA, "As2O3", as_config
        )
    )
    for t_min, t_max in ((1200.0, 1600.0), (1600.0, 1650.0), (1650.0, 3000.0)):
        nodes = [
            (float(t), as_construction.at(float(t)).gibbs_kj_mol * 1000.0)
            for t in np.arange(1200.0, 3000.0 + 1.0, 100.0)
            if t_min <= float(t) <= t_max
        ]
        assert assert_residuals(
            "As2O3(l)", fitted_row("As2O3(l)", t_min), nodes
        ) < 10.0

    rb_record = _nasa_record("NG-1841")
    for t_min, t_max in (
        (1200.0, 1500.0),
        (1500.0, 2000.0),
        (2000.0, 2030.0),
        (2030.0, 3000.0),
    ):
        card_nodes = []
        for temperature in np.arange(1200.0, 3000.0 + 1.0, 100.0):
            if not t_min <= float(temperature) <= t_max:
                continue
            properties = build_gas_tables._nasa7_properties(
                rb_record, float(temperature)
            )
            source_g = R_J_MOL_K * float(temperature) * (
                properties["h_rt"] - properties["s_R"]
            )
            card_nodes.append((float(temperature), source_g))
        assert_residuals(
            "Rb2O(l)", fitted_row("Rb2O(l)", t_min), card_nodes
        )

    pb_low_nodes = [
        (temperature, source_janaf_g("O-007", temperature))
        for temperature in {
            row["temperature"] for row in _complete_rows("O-007")
        }
        if 1200.0 <= temperature <= 1500.0
    ]
    assert_residuals("PbO(l)", fitted_row("PbO(l)", 1200.0), pb_low_nodes)

    pb_high_nodes = [
        (temperature, source_janaf_g("O-007", temperature))
        for temperature in {
            row["temperature"] for row in _complete_rows("O-007")
        }
        if 1500.0 <= temperature <= 2500.0
    ]
    pb_record = _nasa_record("NG-1801")
    janaf_rows = build_gas_tables._janaf_text_source_rows(JANAF_DATA, "O-007")
    anchor = janaf_rows[2500.0]
    nasa_anchor = build_gas_tables._nasa7_properties(pb_record, 2500.0)
    for temperature in np.arange(2600.0, 3000.0 + 50.0, 100.0):
        properties = build_gas_tables._nasa7_properties(
            pb_record, float(temperature)
        )
        enthalpy_increment = anchor["enthalpy_increment"] + (
            R_J_MOL_K
            * (
                float(temperature) * properties["h_rt"]
                - 2500.0 * nasa_anchor["h_rt"]
            )
            / 1000.0
        )
        entropy = anchor["entropy"] + R_J_MOL_K * (
            properties["s_R"] - nasa_anchor["s_R"]
        )
        reference = janaf_rows[298.15]["formation_enthalpy"]
        source_g = (
            (reference + enthalpy_increment) * 1000.0
            - float(temperature) * entropy
        )
        pb_high_nodes.append((float(temperature), source_g))
    pb_tail_rows = pack.oxide_df.loc[["PbO(l)"]]
    pb_tail_rows = pb_tail_rows.loc[pb_tail_rows["T_min"].astype(float) >= 1500.0]
    for _, row in pb_tail_rows.iterrows():
        t_min = float(row["T_min"])
        t_max = float(row["T_max"])
        nodes = [
            item for item in pb_high_nodes if t_min <= item[0] <= t_max
        ]
        assert nodes, (t_min, t_max)
        assert_residuals("PbO(l)", row, nodes)

    for table_id, species_name in (("Mo-015", "MoO3(l)"), ("O-066", "WO3(l)")):
        source_values = _record(table_id)["table"]["values"]
        complete_source = {
            row["temperature"]: row for row in _complete_rows(table_id)
        }
        if table_id == "Mo-015":
            complete_source = build_gas_tables._constant_cp_rows_through(
                complete_source, 3000.0
            )
        source_anchor = next(
            float(value["formation_enthalpy"]["value"])
            for value in source_values
            if float(value["temperature"]["value"]) == 298.15
        )
        condensate_rows = packaged_gas_pack.oxide_df
        assert all(
            float(row["dH298_R"]) * R_J_MOL_K
            == pytest.approx(source_anchor, abs=1.0e-12)
            for _, row in condensate_rows.loc[
                condensate_rows.index == species_name
            ].iterrows()
        )
        for provenance_row in rows:
            if provenance_row["species_name"] != species_name:
                continue
            t_min, t_max = map(float, provenance_row["T_range_K"])
            nodes = [
                (
                    temperature,
                    (source_anchor + value["enthalpy_increment"]) * 1000.0
                    - temperature * value["entropy"],
                )
                for temperature, value in complete_source.items()
                if t_min <= temperature <= t_max
            ]
            assert assert_residuals(
                species_name, fitted_row(species_name, t_min), nodes
            ) < 10.0

    for (
        species_name,
        table_id,
        _formula,
        _cation,
        _cat_num,
        _oxy_num,
        _source_t_min,
        _continuation_intervals,
        fit_intervals,
    ) in build_gas_tables.TRACE_NASA_CONDENSATE_SOURCES:
        record = build_gas_tables._nasa_liquid_record(
            NASA_DATA, species_name, table_id
        )
        species_rows = pack.oxide_df.loc[[species_name]]
        for t_min, t_max in fit_intervals:
            step = 1.0 if species_name == "BeO(l)" else 100.0
            card_nodes = []
            for temperature in np.arange(t_min, t_max + step / 2.0, step):
                if float(temperature) > t_max + 1.0e-6:
                    continue
                properties = build_gas_tables._nasa7_properties(
                    record, float(temperature)
                )
                card_gibbs = R_J_MOL_K * float(temperature) * (
                    properties["h_rt"] - properties["s_R"]
                )
                card_nodes.append((float(temperature), card_gibbs))
            pieces = species_rows.loc[
                (species_rows["T_min"].astype(float) + 1.0e-6 >= t_min)
                & (species_rows["T_max"].astype(float) <= t_max + 1.0e-6)
            ]
            assert abs(float(pieces["T_min"].astype(float).min()) - t_min) <= 1.0e-6
            assert abs(float(pieces["T_max"].astype(float).max()) - t_max) <= 1.0e-6
            for _, piece in pieces.iterrows():
                piece_min = float(piece["T_min"])
                piece_max = float(piece["T_max"])
                piece_nodes = [
                    item for item in card_nodes
                    if piece_min <= item[0] <= piece_max
                ]
                assert piece_nodes, (species_name, piece_min, piece_max)
                assert_residuals(species_name, piece, piece_nodes)
    sn_record = _nasa_record("NG-1848")
    sn_nodes = []
    for temperature in np.arange(1250.0, 2000.0, 100.0):
        properties = build_gas_tables._nasa7_properties(
            sn_record, float(temperature)
        )
        source_g = R_J_MOL_K * float(temperature) * (
            properties["h_rt"] - properties["s_R"]
        )
        sn_nodes.append((float(temperature), source_g))
    assert_residuals("SnO(l)", fitted_row("SnO(l)", 1250.0), sn_nodes)


def test_pankratz_liquid_construction_inputs_and_band_are_independent() -> None:
    inputs = json.loads(
        (ROOT / "data-src" / "liquid-from-solid-inputs.json").read_text(
            encoding="utf-8"
        )
    )["rows"]
    source = build_gas_tables._published_table_record(
        PUBLISHED_DATA, "P672-SeO2-c"
    )
    se = inputs["SeO2"]
    fusion_t = se["inputs"]["fusion_temperature"]["value"]
    fusion_h = se["inputs"]["fusion_entropy"]["value"] * fusion_t
    assert fusion_t == 660.0
    assert fusion_h == pytest.approx(22000.0, abs=1e-9)
    assert se["inputs"]["fusion_entropy"]["spread"] == pytest.approx(
        5000.0 / 660.0
    )
    assert "calculated triple point" in se["inputs"]["fusion_temperature"]["source"]
    assert "662.5 +/- 0.5 K" in se["inputs"]["fusion_temperature"]["source"]
    assert source["formation_enthalpy_298_kcal_mol"] == -53.860
    source_602 = next(row for row in source["nodes"] if row[0] == 602)
    assert source_602 == [602, 18.776, 27.358, 5.030]
    cp_equation = source["cp_equation_cal_mol_K"]
    cp_660 = (
        cp_equation["a"]
        + cp_equation["b_per_K"] * 660.0
        - cp_equation["c_K2"] / 660.0**2
    )
    assert cp_660 * 4.184 == pytest.approx(
        se["inputs"]["liquid_heat_capacity"]["value"], abs=1e-9
    )

    arsenic = inputs["As2O3"]
    as_source = build_gas_tables._published_table_record(
        PUBLISHED_DATA, "P672-As2O3-c"
    )
    assert as_source["formation_enthalpy_298_kcal_mol"] == -157.020
    as_melt = next(row for row in as_source["nodes"] if row[0] == 551)
    assert as_melt == [551, 29.732, 41.902, 6.766]
    as_cp = as_source["cp_equation_cal_mol_K"]
    as_equation_cp = (
        as_cp["a"]
        + as_cp["b_per_K"] * 551.0
        - as_cp["c_K2"] / 551.0**2
    )
    assert as_equation_cp == pytest.approx(29.716220235, abs=1e-9)
    assert arsenic["inputs"]["fusion_temperature"]["value"] == 551.0
    assert arsenic["inputs"]["liquid_heat_capacity"]["value"] == pytest.approx(
        as_equation_cp * 4.184, abs=1e-9
    )

    _rows, construction, held_cp = build_gas_tables._fit_liquid_from_solid_parent(
        PUBLISHED_DATA, "SeO2", se
    )
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    band = next(
        _accuracy_band_value(row)["values_J_per_mol"]
        for row in provenance["rows"]
        if row["table"] == "condensate"
        and row["species_name"] == "SeO2(l)"
    )
    for temperature, expected in band.items():
        temperature = float(temperature)
        # At 2000 K the entropy term is |(660-2000) K| *
        # (5000 J/mol / 660 K) = 10151.515 J/mol. The heat-capacity term is
        # zero because the fallback has no stated Cp spread. The bounded
        # fusion-temperature endpoint term is 341.553 J/mol, evaluated from
        # the source crystal state. Finally the 602->660 K crystal-Cp model
        # spread contributes |G(source Cp)-G(held Cp)| = 234.011 J/mol.
        # Sum: 10151.515 + 341.553 + 234.011 = 10727.080 J/mol at 2000 K.
        propagated = construction.input_spread_kj_mol(temperature) * 1000.0
        crystal_extension = abs(
            construction.at(temperature).gibbs_kj_mol
            - held_cp.at(temperature).gibbs_kj_mol
        ) * 1000.0
        assert propagated + crystal_extension == pytest.approx(
            expected, abs=0.002
        )
    assert band[1200] > 0.0
    assert band[2000] == pytest.approx(10727.079668, abs=0.002)


def test_tho2_parent_fit_uses_reviewed_inputs_and_meets_node_gate() -> None:
    inputs_path = ROOT / "data-src" / "liquid-from-solid-inputs.json"
    inputs = json.loads(inputs_path.read_text(encoding="utf-8"))["rows"]["ThO2"]
    source = build_gas_tables._published_table_record(PUBLISHED_DATA, "P672-ThO2-c")
    assert source["table"] == "Thorium dioxide formation table"
    assert source["cp_equation_cal_mol_K"] == {
        "a": 17.058,
        "b_per_K": 0.001808,
        "c_K2": 251300,
        "equation": "Cp = a + b*T - c/T^2",
        "published_range_K": [298.15, 2500.0],
    }
    assert inputs["inputs"]["fusion_temperature"]["value"] == 3650.0
    assert inputs["inputs"]["fusion_entropy"]["value"] == pytest.approx(
        61500.0 / 3650.0
    )
    lower_corner = 51500.0 / 3670.0
    upper_corner = 71500.0 / 3630.0
    assert inputs["inputs"]["fusion_entropy"]["spread"] == pytest.approx(
        max(abs(lower_corner - 61500.0 / 3650.0), abs(upper_corner - 61500.0 / 3650.0)),
        abs=1.0e-9,
    )
    rows, construction, alternate = build_gas_tables._fit_liquid_from_solid_parent(
        PUBLISHED_DATA, "ThO2", inputs
    )
    assert alternate is not None
    from tools.liquid_from_solid import liquid_from_solid
    alternate_construction = liquid_from_solid("ThO2", alternate, inputs["inputs"])
    assert [(int(row["T_min"]), int(row["T_max"])) for row in rows] == [
        (1200, 1600), (1600, 2000), (2000, 2400), (2400, 3000),
    ]
    assert max(float(row["_max_residual_J_per_mol"]) for row in rows) < 10.0
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    band = next(
        _accuracy_band_value(row)["values_J_per_mol"]
        for row in provenance["rows"]
        if row["table"] == "condensate" and row["species_name"] == "ThO2(l)"
    )
    for temperature, value in band.items():
        propagated = construction.input_spread_kj_mol(float(temperature)) * 1000.0
        crystal_extension = abs(
            construction.at(float(temperature)).gibbs_kj_mol
            - alternate_construction.at(float(temperature)).gibbs_kj_mol
        ) * 1000.0
        assert value == pytest.approx(propagated + crystal_extension, abs=0.002)


def test_hfo2_parent_fit_uses_reviewed_inputs_and_meets_node_gate() -> None:
    inputs_path = ROOT / "data-src" / "liquid-from-solid-inputs.json"
    inputs = json.loads(inputs_path.read_text(encoding="utf-8"))["rows"]["HfO2"]
    source = build_gas_tables._published_table_record(PUBLISHED_DATA, "P672-HfO2-c")
    assert source["formation_enthalpy_298_kcal_mol"] == -267.12
    assert source["cp_equation_cal_mol_K"]["published_range_K"] == [298.15, 1800.0]
    assert inputs["inputs"]["fusion_temperature"]["value"] == 3073.15
    assert inputs["inputs"]["fusion_entropy"]["value"] == pytest.approx(61000 / 3073.15)
    assert inputs["inputs"]["fusion_entropy"]["tier"] == 2
    assert inputs["inputs"]["fusion_entropy"]["spread"] == pytest.approx(10000 / 3073.15)
    assert inputs["inputs"]["liquid_heat_capacity"]["value"] == pytest.approx(20.961 * 4.184)
    rows, construction, alternate = build_gas_tables._fit_liquid_from_solid_parent(
        PUBLISHED_DATA, "HfO2", inputs
    )
    assert alternate is not None
    from tools.liquid_from_solid import liquid_from_solid
    alternate_construction = liquid_from_solid("HfO2", alternate, inputs["inputs"])
    assert [(int(row["T_min"]), int(row["T_max"])) for row in rows] == [
        (1200, 1600), (1600, 2000), (2000, 2400), (2400, 3000),
    ]
    assert max(float(row["_max_residual_J_per_mol"]) for row in rows) < 10.0
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    band = next(
        _accuracy_band_value(row)["values_J_per_mol"]
        for row in provenance["rows"]
        if row["table"] == "condensate" and row["species_name"] == "HfO2(l)"
    )
    for temperature, value in band.items():
        propagated = construction.input_spread_kj_mol(float(temperature)) * 1000.0
        crystal_extension = abs(
            construction.at(float(temperature)).gibbs_kj_mol
            - alternate_construction.at(float(temperature)).gibbs_kj_mol
        ) * 1000.0
        assert value == pytest.approx(propagated + crystal_extension, abs=0.002)


def test_hf_mixed_source_band_matches_pankratz_apparent_gibbs_nodes() -> None:
    comparison = build_gas_tables._published_table_record(PUBLISHED_DATA, "P672-Hf-g")
    pankratz = {
        int(row[0]): (148.0 + float(row[3])) * 4184.0
        - int(row[0]) * float(row[2]) * 4.184
        for row in comparison["thermal_nodes"]
    }
    janaf = build_gas_tables._janaf_text_source_rows(JANAF_DATA, "Hf-006")
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    rows = [
        row for row in provenance["rows"]
        if row["table"] == "gas" and row["species_name"] == "Hf(g)"
    ]
    assert len(rows) == 2
    for row in rows:
        band = _accuracy_band_value(row)
        for temperature, value in band["values_J_per_mol"].items():
            temperature = int(temperature)
            if temperature == 3000:
                cp, entropy_2500, h_2500 = map(float, comparison["thermal_nodes"][-1][1:])
                entropy = entropy_2500 + cp * math.log(3000.0 / 2500.0)
                enthalpy = h_2500 + cp * (3000.0 - 2500.0) / 1000.0
                pank_g = (148.0 + enthalpy) * 4184.0 - 3000.0 * entropy * 4.184
                jan_g = (janaf[298.15]["formation_enthalpy"] + janaf[3000]["enthalpy_increment"]) * 1000.0 - 3000.0 * janaf[3000]["entropy"]
                gap = abs(jan_g - pank_g)
            else:
                source = janaf[temperature]
                jan_g = (janaf[298.15]["formation_enthalpy"] + source["enthalpy_increment"]) * 1000.0 - temperature * source["entropy"]
                gap = abs(jan_g - pankratz[temperature])
            assert value == pytest.approx(gap, abs=0.001)


@pytest.mark.slow
def test_constructed_parent_fit_nodes_are_only_self_fit_checks() -> None:
    rows = build_gas_tables.build_condensate_rows(JANAF_DATA)
    selected = [
        row
        for row in rows
        if row["species_name"] in {
            "Li2O(l)", "Rb2O(l)", "PbO(l)", "B2O3(l)",
            "Ga2O3(l)", "GeO2(l)", "In2O3(l)",
            "Li2O(l)", "Rb2O(l)", "PbO(l)",
            "Cs2O(l)", "Cu2O(l)", "SnO(l)", "K2O(l)",
            "ZnO(l)", "CdO(l)", "Bi2O3(l)",
            "MnO(l)", "TeO2(l)", "Sb2O3(l)", "Ag2O(l)", "ThO2(l)", "HfO2(l)",
        }
    ]
    direct_fits = [
        row for row in selected
        if not row["Ref"].endswith(build_gas_tables.SUPERCOOLED_LIQUID_REF_SUFFIX)
    ]
    assert direct_fits
    assert all(float(row["_max_residual_J_per_mol"]) < 10.0 for row in direct_fits)


def test_mno_liquid_fit_matches_the_redox_construction_and_band(
    packaged_gas_pack,
    check_fit_pins: bool,
) -> None:
    inputs_path = ROOT / "data-src" / "liquid-from-solid-inputs.json"
    inputs = json.loads(inputs_path.read_text(encoding="utf-8"))
    redox_path = ROOT / "src" / "openimcc" / "data" / "packs" / (
        "openimcc-redox-v3.json"
    )
    redox = json.loads(redox_path.read_text(encoding="utf-8"))
    config = inputs["rows"]["MnO"]
    rows, construction, alternate = build_gas_tables._fit_liquid_from_solid_parent(
        ROOT / "data-src" / "published-thermo", "MnO", config
    )
    redox_species = redox["thermo_species"]["MnO(l)"]
    redox_intervals = redox_species["intervals"]
    redox_construction = redox_species["construction"]
    middle_index = next(
        index
        for index, row in enumerate(rows)
        if (float(row["T_min"]), float(row["T_max"])) == (1600.0, 2200.0)
    )
    middle_gas_row = rows[middle_index]
    middle_redox_row = redox_intervals[middle_index]["row"]
    residual = float(middle_gas_row["_max_residual_J_per_mol"])

    assert alternate is None
    assert construction.inputs == config["inputs"]
    assert redox_construction["crystal_source_table"] == config["crystal_table_id"]
    assert redox_construction["fusion_temperature_K"] == config["inputs"][
        "fusion_temperature"
    ]["value"]
    assert redox_construction["fusion_temperature_spread_K"] == config["inputs"][
        "fusion_temperature"
    ]["spread"]
    assert redox_construction["fusion_entropy_j_mol_K"] == config["inputs"][
        "fusion_entropy"
    ]["value"]
    assert redox_construction[
        "fusion_entropy_spread_j_mol_K"
    ] == config["inputs"]["fusion_entropy"]["spread"]
    assert redox_construction["liquid_heat_capacity_j_mol_K"] == config["inputs"][
        "liquid_heat_capacity"
    ]["value"]
    assert redox_construction[
        "liquid_heat_capacity_spread_j_mol_K"
    ] == config["inputs"]["liquid_heat_capacity"]["spread"]
    assert [(float(row["T_min"]), float(row["T_max"])) for row in rows] == [
        (1200.0, 1600.0), (1600.0, 2200.0), (2200.0, 3000.0),
    ]
    assert [tuple(interval["T_domain_K"]) for interval in redox_intervals] == [
        (1200, 1600), (1600, 2200), (2200, 3000),
    ]
    assert all(row["species_name"] == "MnO(l)" for row in rows)
    assert all(row["Ref"] == "LFS[MnO-IVTAN-1435;Tf=2120]" for row in rows)
    if check_fit_pins:
        assert residual == pytest.approx(0.159810816519894, abs=1e-12)
    assert max(float(row["_max_residual_J_per_mol"]) for row in rows) < 10.0
    if check_fit_pins:
        for gas_row, redox_interval in zip(rows, redox_intervals):
            assert all(
                float(gas_row[key]) == pytest.approx(
                    float(redox_interval["row"][key]), abs=1e-12
                )
                for key in ("dH298_R", "dG_A", "dG_B", "dG_C", "dG_D", "dG_E")
            )
    assert config["inputs"]["condensate_fit"] == {
        "fit_t_min": 1600.0,
        "fit_t_max": 2200.0,
        "runtime_t_min": 1673.0,
        "runtime_t_max": 2000.0,
        "table_id": "MnO-liquid-construction",
        "cation": "Mn",
        "cat_num": 1,
        "oxy_num": 1,
        "ref": "MnO crystal function plus systematic liquid construction",
    }
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    condensate_provenance = next(
        item
        for item in provenance["rows"]
        if item["table"] == "condensate" and item["species_name"] == "MnO(l)"
    )
    inputs_digest = hashlib.sha256(inputs_path.read_bytes()).hexdigest()
    assert condensate_provenance["construction_inputs_path"] == (
        "data-src/liquid-from-solid-inputs.json"
    )
    assert condensate_provenance["construction_inputs_sha256"] == inputs_digest
    assert [
        row["T_range_K"] for row in provenance["rows"]
        if row["table"] == "condensate" and row["species_name"] == "MnO(l)"
    ] == [[1200, 1600], [1600, 2200], [2200, 3000]]
    assert condensate_provenance["source_fit_range_K"] == [1200, 3000]
    assert condensate_provenance["fit_intervals_K"] == [
        [1200, 1600], [1600, 2200], [2200, 3000],
    ]
    assert condensate_provenance["source"]["construction_input_record"] == (
        "data-src/liquid-from-solid-inputs.json rows.MnO"
    )
    assert "tier-4 liquid_from_solid construction" in condensate_provenance["flags"]
    assert any("supercooled-liquid" in flag for flag in condensate_provenance["flags"])
    assert any("tier-3" in flag for flag in condensate_provenance["flags"])
    expected_band = {
        temperature: construction.below_fusion_band_kj_mol(
            temperature,
            inputs["tier_error_bands"]["fusion_entropy_tier3"]["max"][0],
        )
        + residual / 1000.0
        for temperature in (1673.0, 2000.0)
    }
    for temperature, value in expected_band.items():
        assert _accuracy_band_value(condensate_provenance)["values_J_per_mol"][
            int(temperature)
        ] == pytest.approx(value * 1000.0, abs=1e-6)

    source_manifest = yaml.safe_load(
        (ROOT / "data-src" / "published-thermo" / "PROVENANCE.yaml").read_text(
            encoding="utf-8"
        )
    )
    source_records = {
        record["record_id"]: record for record in source_manifest["records"]
    }
    mno_source = json.loads(
        (ROOT / "data-src" / "published-thermo" / "tsiv-table-1436.json").read_text(
            encoding="utf-8"
        )
    )
    assert mno_source["accuracy_class"] == "4-E"
    assert mno_source["formation_enthalpy_298_kj_mol"] == 155.620
    assert mno_source["formation_enthalpy_0_kj_mol"] == 156.096
    assert mno_source["dissociation_enthalpy_kj_mol"] == {"value": 374.0}
    assert "not quantify a numeric uncertainty band" in mno_source["table_note"]
    for source_id, source_path in (
        ("TSIV-1435", ROOT / "data-src" / "crystal-thermochemistry.json"),
        ("TSIV-1436", ROOT / "data-src" / "published-thermo" / "tsiv-table-1436.json"),
    ):
        assert source_records[source_id]["source_sha256"] == hashlib.sha256(
            source_path.read_bytes()
        ).hexdigest()

    mn_gas_provenance = [
        item
        for item in provenance["rows"]
        if item["table"] == "gas" and item["species_name"] in {"MnO(g)", "Mn+(g)"}
    ]
    assert {(item["species_name"], item["T_interval"]) for item in mn_gas_provenance} == {
        ("MnO(g)", 1), ("MnO(g)", 2), ("Mn+(g)", 1), ("Mn+(g)", 2),
    }
    for item in mn_gas_provenance:
        if item["species_name"] == "MnO(g)":
            assert item["table_id"] == "TSIV-1436"
            assert item["tier"] == 3
            assert item["accuracy_band"] is None
            assert item["band_basis"]["kind"] == "none"
            assert item["band_basis"]["explanation"] == (
                "Table 1436 prints accuracy class 4-E; numeric uncertainty band is "
                "not quantified by the cited page"
            )
        else:
            assert item["table_id"] == "Mn-006"
            assert item["tier"] == 1

    pack = packaged_gas_pack
    from openimcc.gas import _oxide_row_for_T
    from openimcc.redox_pack import load_redox_pack, species_gibbs_j_mol

    redox_pack = load_redox_pack(redox_path)
    assert len(pack.oxide_df.loc["MnO(l)"]) == 3
    for temperature in range(1200, 3001, 100):
        gas_row = _oxide_row_for_T(pack.oxide_df, "MnO(l)", float(temperature))
        gas_gibbs = _condensate_gibbs(gas_row, float(temperature))
        redox_gibbs = species_gibbs_j_mol(
            redox_pack, "MnO(l)", float(temperature)
        )
        constructed_gibbs = construction.at(
            float(temperature)
        ).gibbs_kj_mol * 1000.0
        assert gas_gibbs == pytest.approx(redox_gibbs, abs=1e-9)
        assert abs(gas_gibbs - constructed_gibbs) <= 10.0


def test_constructed_condensate_bands_match_liquid_construction_inputs() -> None:
    inputs_path = ROOT / "data-src" / "liquid-from-solid-inputs.json"
    inputs = json.loads(inputs_path.read_text(encoding="utf-8"))
    digest = hashlib.sha256(inputs_path.read_bytes()).hexdigest()
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    constructed = [
        row
        for row in provenance["rows"]
        if row.get("table") == "condensate"
        and row.get("method") == "liquid_from_solid_construction"
        and row.get("construction_inputs_path")
        == "data-src/liquid-from-solid-inputs.json"
    ]
    assert constructed
    # These rows store source parameters or a derived envelope, not a value table.
    other_input_forms = {
        "MnO(l)": "fusion and fit-residual band checked by the MnO construction test",
        "SeO2(l)": "crystal-Cp extrapolation parameters",
        "CdO(l)": "crystal-Cp extrapolation parameters",
        "ZnO(l)": "TSIV uncertainties and crystal-Cp extension parameters",
        "ThO2(l)": "reviewed fusion inputs and crystal-Cp extension parameters",
        "HfO2(l)": "reviewed fusion inputs and crystal-Cp extension parameters",
        "Y2O3(l)": "measured fusion input and crystal-Cp extension parameters",
    }
    seen_other_forms: set[str] = set()
    for row in constructed:
        species = row["species_name"]
        input_row = inputs["rows"][species.removesuffix("(l)")]
        assert row["construction_inputs_sha256"] == digest, species
        band = _accuracy_band_value(input_row)
        if band and isinstance(band.get("values_J_per_mol"), dict):
            expected = band["values_J_per_mol"]
            actual = _accuracy_band_value(row)["values_J_per_mol"]
            actual_values = {str(key): value for key, value in actual.items()}
            assert set(actual_values) == {str(key) for key in expected}, species
            for temperature, value in expected.items():
                assert actual_values[str(temperature)] == pytest.approx(value, abs=0.002), (
                    f"{species} at {temperature} K"
                )
            continue
        assert species in other_input_forms, f"unhandled input band for {species}"
        seen_other_forms.add(species)
        assert _accuracy_band_value(row)["values_J_per_mol"], species
        if species in {"SeO2(l)", "CdO(l)"}:
            assert input_row["band_basis"]["provenance"]
        elif species == "ZnO(l)":
            assert input_row["band_basis"]["kind"] == "source_uncertainty"
        else:
            assert "fusion_entropy" in input_row["inputs"]
    assert seen_other_forms == set(other_input_forms), sorted(seen_other_forms)


@pytest.mark.slow
def test_k2o_from_solid_builder_fits_the_full_runtime_interval() -> None:
    rows = sorted(
        (
            row
            for row in build_gas_tables.build_condensate_rows(JANAF_DATA)
            if row["species_name"] == "K2O(l)"
        ),
        key=lambda row: float(row["T_min"]),
    )
    assert [(int(row["T_min"]), int(row["T_max"])) for row in rows] == [
        (1000, 1200),
        (1200, 2000),
        (2000, 3000),
    ]
    assert [row["Ref"] for row in rows] == [
        "LFS[K-012;Tf=1013]", "K-012", "K-012"
    ]
    assert all(float(row["_max_residual_J_per_mol"]) < 10.0 for row in rows)


def test_trace_parent_reactions_balance_every_element() -> None:
    trace_channels = {
        "Li", "LiO", "Li2O", "Li2O2",
        "Rb", "RbO", "Rb2O",
        "Pb", "PbO", "PbO2",
        "Ga", "GaO", "Ga2O", "Ge", "GeO", "GeO2",
        "B", "BO", "BO2", "B2O", "B2O2", "B2O3",
        "In", "InO", "In2O",
        "Cs", "CsO", "Cs2O",
        "Cu", "CuO", "Cu2",
        "Sn", "SnO", "SnO2",
        "Zn", "ZnO", "Cd", "CdO", "Bi", "Bi2", "BiO", "MnO",
        "Te", "Te2", "TeO", "TeO2", "Se", "Se2", "SeO", "SeO2",
        "As", "As2", "As4", "As4O6",
        "Sb", "Sb2", "Sb4", "SbO", "Sb4O6", "Ag",
        "Mo", "MoO", "MoO2", "MoO3", "(MoO3)2", "(MoO3)3",
        "(MoO3)4", "(MoO3)5", "W", "WO", "WO2", "WO3",
        "(WO3)2", "(WO3)3", "(WO3)4", "W3O8",
        "(WO3)5",
        "Ba", "BaO", "Sr", "SrO", "Zr", "ZrO", "ZrO2",
        "Ta", "TaO", "TaO2",
        "Ru", "Rh", "Re",
        "Be", "BeO", "Be2O", "(BeO)2", "(BeO)3", "(BeO)4", "Be2",
        "Tl", "Tl2O",
        "NiO", "CoO",
        "Sc", "ScO", "ScO2", "U", "UO", "UO2", "UO3", "Th", "ThO", "ThO2", "Hf",
        "Y", "YO",
    }
    assert trace_channels == (
        set(build_gas_tables.TRACE_GAS_SPECIES)
        - build_gas_tables.HALOGEN_GAS_SPECIES
        - {"H2", "H", "OH", "H2O", "C", "CO", "CO2", "N2", "N", "NO", "NO2"}
    )

    def atom_counts(formula: str) -> dict[str, int]:
        return _formula_atoms(formula)

    for species in trace_channels:
        parent, n_gas, n_o2 = _SF04_REACTIONS[species]
        parent_atoms = atom_counts(parent)
        gas_atoms = atom_counts(species)
        element = next(
            name for name in (
                "Li", "Rb", "Pb", "Cs", "Cu", "Sn", "Ga", "Ge", "B", "Y", "Ru", "Rh",
                "In", "Zn", "Cd", "Bi", "Mn", "Te", "Se", "As", "Sb", "Ag", "Re",
                "Mo", "W", "Ba", "Sr", "Zr", "Ta", "Be", "Tl", "Ni", "Co", "Sc", "U", "Th", "Hf",
            )
            if name in parent_atoms
        )
        assert parent_atoms[element] == pytest.approx(n_gas * gas_atoms[element])
        parent_oxygen = parent_atoms.get("O", 0)
        product_oxygen = n_gas * gas_atoms.get("O", 0) + 2.0 * n_o2
        assert parent_oxygen == pytest.approx(product_oxygen, rel=1e-6, abs=0)

    from openimcc.gas import _GAS_REACTIONS, _SIDE_REACTION_OXIDES

    for species, (side_parent, n_side, n_o2) in _SIDE_REACTION_OXIDES.items():
        parent, n_main, _main_n_o2 = _GAS_REACTIONS[species]
        parent_atoms = atom_counts(parent)
        side_atoms = atom_counts(side_parent)
        gas_atoms = atom_counts(species)
        elements = set(parent_atoms) | set(side_atoms) | set(gas_atoms) | {"O"}
        for element in elements:
            reactants = (
                parent_atoms.get(element, 0) * n_main
                + side_atoms.get(element, 0) * n_side
            )
            products = gas_atoms.get(element, 0) + (
                2.0 * n_o2 if element == "O" else 0.0
            )
            assert reactants == pytest.approx(products), (species, element)


def test_all_candidate_liquid_sources_cover_the_fit_interval() -> None:
    for species, table_id in CANDIDATE_LIQUID_TABLE_IDS.items():
        table = _record(table_id)["table"]
        assert table["index_entry"]["state"] == "l"
        temperatures = {
            row["temperature"]
            for row in _complete_rows(table_id)
            if 1500.0 <= row["temperature"] <= 3000.0
        }
        assert min(temperatures) == 1500.0
        assert max(temperatures) == 3000.0
        assert CANDIDATE_LIQUID_TRANSITIONS_K[species] in {
            float(str(ambiguity["raw_line"]).split("\t", 1)[0])
            for ambiguity in table.get("parse_ambiguities", [])
            if str(ambiguity.get("raw_line", "")).split("\t", 1)[0]
        }


# Reference solids vendored for solid-to-liquid standard-state conversion of
# oxide activities. They are not runtime inputs.
REFERENCE_SOLID_TABLE_IDS = {
    "Al2O3": ("Al-096", "Al-100"),
    "CaO": ("Ca-027", "Ca-028"),
    "SiO2": ("O-035", "O-038"),
}

def _printed_formation_gibbs_kj(table_id: str, temperature: float) -> float:
    for raw in _record(table_id)["table"]["values"]:
        if _value(raw, "temperature") == temperature:
            return float(_value(raw, "formation_gibbs_energy"))
    raise AssertionError(f"{table_id} has no complete {temperature} K row")


# NIST Atomic Spectra Database first ionisation energies:
# B https://physics.nist.gov/PhysRefData/Handbook/Tables/borontable1_a.htm
# Ga https://physics.nist.gov/PhysRefData/Handbook/Tables/galliumtable1_a.htm
# Ge https://physics.nist.gov/PhysRefData/Handbook/Tables/germaniumtable1_a.htm
# In https://physics.nist.gov/PhysRefData/Handbook/Tables/indiumtable1.htm
@pytest.mark.parametrize(
    ("oxide", "temperature", "expected_kj"),
    (
        ("Al2O3", 1900.0, 18.101),
        ("Al2O3", 2000.0, 14.299),
        ("CaO", 1900.0, 31.948),
        ("CaO", 2000.0, 29.537),
        ("CaO", 3200.0, 0.0),
        ("SiO2", 1900.0, 0.427),
        ("SiO2", 2000.0, -0.025),
    ),
)
def test_reference_solid_tables_give_printed_fusion_gibbs(
    oxide: str, temperature: float, expected_kj: float
) -> None:
    # Premise: the crystal and liquid tables of one oxide print formation
    # Gibbs energies from the same reference elements at the same T, so the
    # element terms cancel in the difference:
    #   dG_fus(T) = DfG(l, T) - DfG(cr, T)        [kJ/mol - kJ/mol = kJ/mol]
    # An activity on the solid standard state then follows from one on the
    # liquid standard state as
    #   log10 a(cr ref) = log10 a(l ref) + dG_fus(T) / (R T ln 10).
    # Sanity: dG_fus is positive below the melting point, zero at it (CaO,
    # 3200 K, where both tables print the same value) and negative above it
    # (SiO2 at 2000 K, above 1996 K).
    solid_id, liquid_id = REFERENCE_SOLID_TABLE_IDS[oxide]
    assert _record(solid_id)["table"]["index_entry"]["state"] == "cr"
    assert _record(liquid_id)["table"]["index_entry"]["state"] == "l"
    fusion = _printed_formation_gibbs_kj(
        liquid_id, temperature
    ) - _printed_formation_gibbs_kj(solid_id, temperature)
    assert fusion == pytest.approx(expected_kj, abs=5.0e-4)


@pytest.mark.slow
def test_condensate_builder_reproduces_shipped_gibbs_values(tmp_path: Path) -> None:
    shipped = GAS_DATA / "condensate.csv"
    rebuilt = tmp_path / "condensate.csv"
    rebuilt.write_bytes(shipped.read_bytes())
    rows = build_gas_tables.build_condensate_rows(JANAF_DATA, NASA_DATA)
    build_gas_tables.merge_condensate_csv(rows, rebuilt)

    shipped_rows = {
        (row["species_name"], row["T_min"], row["T_max"]): row
        for row in csv.DictReader(io.StringIO(shipped.read_text(encoding="utf-8")))
    }
    rebuilt_rows = {
        (row["species_name"], row["T_min"], row["T_max"]): row
        for row in csv.DictReader(io.StringIO(rebuilt.read_text(encoding="utf-8")))
    }
    assert shipped_rows.keys() == rebuilt_rows.keys()

    # Raw tau-basis coefficients are ill-conditioned: LAPACK roundoff can
    # move the coefficients while their fitted Gibbs values stay stable.
    # Compare the represented G(T), in J/mol, at every 100 K knot to 1e-6 J/mol.
    for key, expected in shipped_rows.items():
        actual = rebuilt_rows[key]
        for column in ("state", "cation", "cat_num", "oxy_num", "T_min", "T_max", "dH298_R", "Ref"):
            assert expected[column] == actual[column], (key, column)
        low, high = float(expected["T_min"]), float(expected["T_max"])
        temperatures = {low, high}
        temperatures.update(
            float(temperature)
            for temperature in np.arange(math.ceil(low / 100.0) * 100.0, high, 100.0)
        )
        for temperature in sorted(temperatures):
            tau = temperature / 1000.0
            def g(row: dict[str, str]) -> float:
                polynomial = sum(
                    float(row[f"dG_{letter}"]) * tau**power
                    for power, letter in enumerate("ABCDE")
                )
                return -R_J_MOL_K * temperature * polynomial + (
                    R_J_MOL_K * float(row["dH298_R"]) * 1000.0
                )
            assert g(actual) == pytest.approx(g(expected), abs=1.0e-6), (key, temperature)


def test_runtime_provenance_mirror_matches_yaml(packaged_gas_pack) -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    candidate_v2_path = GAS_DATA / "gas-shomate-hight-candidate-v2.csv"
    candidate_v2_sha256 = hashlib.sha256(candidate_v2_path.read_bytes()).hexdigest()
    assert provenance["high_temperature_candidate_v2"]["gas_file"]["sha256"] == (
        candidate_v2_sha256
    )
    assert next(
        row["sha256"] for row in provenance["candidate_gas_files"]
        if row["file"] == candidate_v2_path.name
    ) == candidate_v2_sha256
    expected_gas = {}
    expected_oxide = {}
    expected_table_ids = {}
    for row in provenance["rows"]:
        if row["table"] == "gas":
            if row["species_name"] in build_gas_tables.DECLINED_ION_GAS_SPECIES:
                continue
            expected_gas[row["species_name"].removesuffix("(g)")] = row["authority"]
        else:
            if (
                row.get("extrapolation") is True
                and row["species_name"] not in {
                    "ZnO(l)", "CdO(l)", "Bi2O3(l)", "MnO(l)", "TeO2(l)",
                    "SeO2(l)", "As2O3(l)", "Sb2O3(l)", "Ag2O(l)",
                    "UO2(l)", "ThO2(l)", "HfO2(l)", "CeO2(l)", "Y2O3(l)",
                    "Tl2O(l)",
                }
            ):
                continue
            name = row["species_name"]
            runtime_name = name.removesuffix("(l)")
            if runtime_name in {"Au(cr)", "Pd(cr)"}:
                runtime_name = runtime_name.removesuffix("(cr)")
            expected_oxide[runtime_name] = row["authority"]
            if name == "Os(cr)":
                expected_oxide["Os"] = row["authority"]
            if name == "Re(cr)":
                expected_oxide["Re"] = row["authority"]
            expected_table_ids[name] = row.get(
                "source_table_id",
                row.get("table_id", (row.get("source") or {}).get("table_id")),
            )

    # This is the deliberate source-of-truth boundary: the runtime remains
    # free of a YAML dependency, while this test compares every default gas
    # and oxide provenance row against the checked-in YAML. Candidate-only ion
    # rows have runtime authority entries but are absent from the default pack.
    # SiO2(cr) remains available for explicit solid-phase thermochemistry queries.
    # Runtime labels stay pinned to the legacy JANAF aliases; the sidecar
    # records the measured-Cp liquid construction and its underlying solid leg.
    expected_oxide["Na2O"] = "janaf_fitted"
    expected_oxide["SiO2"] = "janaf_fitted"
    expected_table_ids["Na2O(l)"] = "Na-013"
    expected_table_ids["SiO2(l)"] = "O-038"
    default_gas_rows = set(packaged_gas_pack.gas_df.index)
    public_runtime_gas = {
        species: authority
        for species, authority in _GAS_PROVENANCE_AUTHORITY.items()
        if f"{species}(g)" in default_gas_rows
    }
    public_runtime_oxide = {
        species: authority
        for species, authority in _OXIDE_PROVENANCE_AUTHORITY.items()
        if authority != "external_datapack"
    }
    assert public_runtime_gas == expected_gas
    assert public_runtime_oxide == expected_oxide
    assert _OXIDE_SOURCE_TABLE_IDS == {
        species.removesuffix("(l)").removesuffix("(cr)"): table_id
        for species, table_id in expected_table_ids.items()
        if species.endswith(("(l)", "(cr)"))
        and species.removesuffix("(l)").removesuffix("(cr)")
        in _OXIDE_SOURCE_TABLE_IDS
    }


@pytest.mark.bit_exact
def test_standard_state_candidate_converts_only_documented_rows_and_continues_hg(
    tmp_path: Path,
    packaged_gas_pack,
) -> None:
    gas_candidate_path = GAS_DATA / "gas-shomate-standard-state-candidate.csv"
    oxide_candidate_path = GAS_DATA / "condensate-standard-state-candidate.csv"
    gas_base_path = GAS_DATA / "gas-shomate.csv"
    oxide_base_path = GAS_DATA / "condensate.csv"
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    candidate_provenance = provenance["standard_state_candidate"]
    assert candidate_provenance["gas_file"]["sha256"] == hashlib.sha256(
        gas_candidate_path.read_bytes()
    ).hexdigest()
    assert candidate_provenance["oxide_file"]["sha256"] == hashlib.sha256(
        oxide_candidate_path.read_bytes()
    ).hexdigest()
    assert hashlib.sha256((GAS_DATA / "gas-shomate.csv").read_bytes()).hexdigest() == (
        "e01c363ac6bb526b5e8ee6df300963652e0771585e9348e6456afef5cacb8058"
    )
    assert hashlib.sha256((GAS_DATA / "condensate.csv").read_bytes()).hexdigest() == (
        "1b9149eb9d53ffd7d96872b25b27144bca902a71b963fcec9b6bf9cec37127a0"
    )

    rebuilt_gas = tmp_path / gas_candidate_path.name
    rebuilt_oxide = tmp_path / oxide_candidate_path.name
    counts = build_gas_tables.build_standard_state_candidate_tables(
        gas_base_path, oxide_base_path, rebuilt_gas, rebuilt_oxide,
    )
    assert counts == {
        "gas_rows": 54,
        "oxide_rows": 1,
        "oxide_metadata_rows": 2,
    }
    assert rebuilt_gas.read_bytes() == gas_candidate_path.read_bytes()
    assert rebuilt_oxide.read_bytes() == oxide_candidate_path.read_bytes()

    def row_key(row: dict[str, str]) -> tuple[str, str, str, str]:
        return row["species_name"], row["T_interval"], row["T_min"], row["T_max"]

    with gas_base_path.open(encoding="utf-8", newline="") as handle:
        base_rows = {row_key(row): row for row in csv.DictReader(handle)}
    with gas_candidate_path.open(encoding="utf-8", newline="") as handle:
        candidate_rows = {row_key(row): row for row in csv.DictReader(handle)}
    expected_changed: set[tuple[str, str, str, str]] = set()
    delta_s = R_J_MOL_K * math.log(1.01325)
    expected_delta_log10_p = build_gas_tables.ATM_TO_BAR_LOG10
    for source in build_gas_tables.TRACE_PUBLISHED_GAS_SOURCES:
        species_name, table_id = source[:2]
        if build_gas_tables._published_gas_standard_pressure_atm(table_id) != 1.0:
            continue
        for key, base_row in base_rows.items():
            if key[0] != species_name or not base_row["Ref"].startswith(table_id):
                continue
            expected_changed.add(key)
            candidate_row = candidate_rows[key]
            assert all(
                candidate_row[column] == value
                for column, value in base_row.items()
                if column != "G"
            )
            assert float(candidate_row["G"]) - float(base_row["G"]) == pytest.approx(
                delta_s, abs=1e-12
            )
            temperature = (
                float(base_row["T_min"]) + float(base_row["T_max"])
            ) / 2.0
            base_h, base_s = build_gas_tables._gas_row_h_s(base_row, temperature)
            candidate_h, candidate_s = build_gas_tables._gas_row_h_s(
                candidate_row, temperature
            )
            assert candidate_h == pytest.approx(base_h, abs=1e-9)
            assert candidate_s - base_s == pytest.approx(delta_s, abs=1e-10)
            # Undo the 1 atm -> 1 bar correction before comparing with the
            # printed 1 atm row values.
            assert candidate_s - delta_s == pytest.approx(base_s, abs=1e-10)
            base_g = base_h - temperature * base_s
            candidate_g = candidate_h - temperature * candidate_s
            delta_log10_p = (base_g - candidate_g) / (
                R_J_MOL_K * temperature * math.log(10.0)
            )
            assert delta_log10_p == pytest.approx(expected_delta_log10_p, abs=1e-12)
    changed_keys = {
        key for key in base_rows if base_rows[key] != candidate_rows[key]
    }
    assert candidate_rows.keys() == base_rows.keys()
    assert changed_keys == expected_changed
    assert len(expected_changed) == 54

    def oxide_row_key(row: dict[str, str]) -> tuple[str, str, str]:
        return row["species_name"], row["T_min"], row["T_max"]

    with oxide_base_path.open(encoding="utf-8", newline="") as handle:
        base_oxide_rows = {
            oxide_row_key(row): row for row in csv.DictReader(handle)
        }
    with oxide_candidate_path.open(encoding="utf-8", newline="") as handle:
        candidate_oxide_rows = {
            oxide_row_key(row): row for row in csv.DictReader(handle)
        }
    assert candidate_oxide_rows.keys() == base_oxide_rows.keys()
    changed_oxide_keys = {
        key for key in base_oxide_rows
        if base_oxide_rows[key] != candidate_oxide_rows[key]
    }
    alias_keys = {
        ("NiO(l)", "1200", "2228"),
        ("CoO(l)", "1200", "2090"),
    }
    assert changed_oxide_keys == {("Hg(l)", "1200", "3000")} | alias_keys
    for key in alias_keys:
        base_row = base_oxide_rows[key]
        candidate_row = candidate_oxide_rows[key]
        assert all(
            candidate_row[column] == value
            for column, value in base_row.items()
            if column not in {"Ref", "source_label"}
        )
        expected_table_id, endpoint = (
            ("TSIV-2026", "2228") if key[0] == "NiO(l)" else ("TSIV-1334", "2090")
        )
        assert candidate_row["Ref"] == expected_table_id
        assert candidate_row["source_label"] == (
            f"{expected_table_id} supercooled liquid through {endpoint} K"
        )

    default_pack = packaged_gas_pack
    candidate_pack = load_gas_datapack(str(gas_candidate_path), str(oxide_candidate_path))
    hg_row = candidate_pack.oxide_df.loc[["Hg(l)"]].iloc[0]
    hg_limit = float(hg_row["source_limit_K"])
    assert hg_limit == pytest.approx(629.839)
    assert hg_row["continuation_kind"] == "liquid_metal"
    assert "BU-2587-IDEAL-GAS-CONT" in hg_row["source_label"]

    coefficients = [float(hg_row[f"dG_{letter}"]) for letter in "ABCDE"]
    cp_critical = np.roots([
        80.0 * coefficients[4],
        36.0 * coefficients[3],
        12.0 * coefficients[2],
        2.0 * coefficients[1],
    ])
    cp_check_temperatures = [1200.0, 3000.0]
    cp_check_temperatures.extend(
        1000.0 * float(root.real)
        for root in cp_critical
        if abs(float(root.imag)) < 1e-10 and 1.2 <= float(root.real) <= 3.0
    )
    for temperature in cp_check_temperatures:
        tau = temperature / 1000.0
        p1 = sum(
            power * coefficients[power] * tau ** (power - 1)
            for power in range(1, 5)
        )
        p2 = sum(
            power * (power - 1) * coefficients[power] * tau ** (power - 2)
            for power in range(2, 5)
        )
        cp = R_J_MOL_K * (2.0 * tau * p1 + tau**2 * p2)
        assert cp >= 0.0

    expected_hg_pressures = {
        1200.0: (187.2952924726824, 0.999858909674184, -2.27258814091791),
        1800.0: (1121.2483929186608, 0.999888654447584, -3.04975019303121),
        2200.0: (2175.9420422498106, 1.00006502055445, -3.3376190862905),
        2473.0: (3203.730398642704, 1.00008008350888, -3.50562118362665),
    }
    for temperature, (expected_default, expected_candidate, expected_delta) in (
        expected_hg_pressures.items()
    ):
        default_pressure = evaluate_gas(
            {"Hg": 1.0}, temperature, 1e-10, default_pack, gas_species=("Hg",)
        )["Hg"]
        candidate_result = evaluate_gas(
            {"Hg": 1.0}, temperature, 1e-10, candidate_pack, gas_species=("Hg",)
        )
        candidate_pressure = candidate_result["Hg"]
        assert default_pressure == pytest.approx(expected_default, rel=1e-11)
        assert candidate_pressure == pytest.approx(expected_candidate, rel=1e-11)
        assert math.log10(candidate_pressure / default_pressure) == pytest.approx(
            expected_delta, abs=1e-11
        )
        flag = candidate_result.domain_flags["Hg"] or ""
        assert "liquid-metal continuation" in flag
        assert "629.839 K source limit" in flag


def test_fitted_gas_rows_reproduce_every_complete_janaf_g_app_row(
    packaged_gas_pack,
) -> None:
    pack = packaged_gas_pack
    maxima: dict[str, tuple[float, float]] = {}
    for species, table_id in GAS_TABLE_IDS.items():
        source_rows = _complete_rows(table_id)
        reference = next(
            row["formation_enthalpy"]
            for row in source_rows
            if row["temperature"] == 298.15
        )
        fitted_row = _gas_row_for_interval(pack, species, 1)
        residuals = []
        log_residuals = []
        for source_row in source_rows:
            temperature = source_row["temperature"]
            if (
                not 1500.0
                <= temperature
                <= build_gas_tables._FIT_T_MAX_BY_TABLE.get(
                    table_id, build_gas_tables.FIT_T_MAX
                )
                or temperature in _ambiguous_temperatures(table_id)
            ):
                continue
            # Premise: the source apparent Gibbs value uses the 298.15 K
            # formation enthalpy plus H-H(298) minus T*S. Algebra: this is the
            # independent value against which the fitted Shomate row is tested.
            # Unit check: kJ/mol is converted to J/mol before T(K)*S(J/mol/K).
            # Sanity: the maximum residual must stay far below 0.01 log10 K.
            source_g = (
                reference + source_row["enthalpy_increment"]
            ) * 1000.0 - temperature * source_row["entropy"]
            fitted_g = _janaf_gibbs(temperature, fitted_row)
            residual = abs(fitted_g - source_g)
            residuals.append(residual)
            log_residuals.append(
                residual / (R_J_MOL_K * temperature * math.log(10.0))
            )
        maxima[species] = (max(residuals), max(log_residuals))

    assert max(value[1] for value in maxima.values()) <= 0.01
    assert max(value[0] for value in maxima.values()) < 2.1


def test_low_gas_rows_reproduce_janaf_nodes_and_generated_coefficients(
    legacy_packaged_gas_pack,
) -> None:
    pack = legacy_packaged_gas_pack
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    low_provenance = {
        row["species_name"]: row
        for row in provenance["rows"]
        if row["table"] == "gas"
        and row.get("T_interval") == 2
        and row["species_name"] not in _GAS_PACK_V2_SPECIES
        and row["species_name"]
        not in {source[0] for source in build_gas_tables.TRACE_ION_NASA_SOURCES}
    }
    source_by_species = {
        source[0].removesuffix("(g)"): source
        for source in build_gas_tables.GAS_SOURCES
    }
    packaged_low_rows = {
        row["species_name"]: row
        for row in csv.DictReader(
            io.StringIO(
                (GAS_DATA / "gas-shomate.csv").read_text(encoding="utf-8")
            )
        )
        if row["T_interval"] == "2"
    }

    assert set(low_provenance) == {
        f"{species}(g)" for species in build_gas_tables.LOW_T_GAS_SPECIES
    } | {"Na2O(g)", "K2O(g)"} | {
        f"{species}(g)"
        for species in (
            build_gas_tables.TRACE_GAS_SPECIES
            - build_gas_tables.HALOGEN_GAS_SPECIES
        )
    } | {
        f"{species}(g)" for species in (
            "Y", "YO", "La", "LaO", "Ce", "CeO", "CeO2", "Pr", "PrO", "Nd", "NdO",
            "Sm", "SmO", "Eu", "EuO", "Gd", "GdO",
            "Tb", "TbO", "Dy", "DyO", "Ho", "HoO", "Er", "ErO",
            "Tm", "TmO", "Yb", "YbO", "Lu", "LuO",
        )
    } | {
        source[0] for source in build_gas_tables.TRACE_ION_GAS_NASA_SOURCES
    } | {
        source[0] for source in build_gas_tables.TRACE_ION_GAS_YAML_SOURCES
    } | {"Zn+(g)", "Zn-(g)", "Bi+(g)"} | {
        "Hg(g)", "Au(g)", "Pd(g)", "Pt(g)", "PtO2(g)", "Ir(g)",
        "Os(g)", "Re2O7(g)",
    } | {
        "HCl(g)", "HF(g)", "NaCl(g)", "(NaCl)2(g)", "KCl(g)",
        "(KCl)2(g)", "NaF(g)", "(NaF)2(g)", "KF(g)", "(KF)2(g)",
    } | {
        source[0] for source in build_gas_tables.CONSTRUCTED_SAHA_ION_SOURCES
    } | {"Si2O2(g)", "AlSiO(g)"}
    for species in build_gas_tables.LOW_T_GAS_SPECIES:
        table_id = GAS_TABLE_IDS[species]
        row = _gas_row_for_interval(pack, species, 2)
        high = build_gas_tables._fit_row(
            JANAF_DATA,
            *source_by_species[species],
        )
        low = build_gas_tables._fit_row(
            JANAF_DATA,
            *source_by_species[species],
            t_interval=2,
            fit_t_min=build_gas_tables.LOW_FIT_T_MIN,
            fit_t_max=build_gas_tables.LOW_FIT_T_MAX,
            minimum_rows=build_gas_tables.LOW_FIT_MINIMUM_ROWS,
        )
        # Same-Ref closure moves this low interval off the unconstrained fit.
        expected = next(
            pinned
            for pinned in build_gas_tables._pin_gas_same_ref_seams([high, low])
            if int(pinned["T_interval"]) == 2
        )
        assert int(row["T_interval"]) == 2
        assert float(row["T_min"]) == build_gas_tables.LOW_FIT_T_MIN
        assert float(row["T_max"]) == build_gas_tables.LOW_FIT_T_MAX
        assert row["Ref"] == table_id
        packaged_row = packaged_low_rows[f"{species}(g)"]
        assert packaged_row["species_name"] == expected["species_name"]
        assert packaged_row["T_interval"] == expected["T_interval"]
        assert packaged_row["T_min"] == expected["T_min"]
        assert packaged_row["T_max"] == expected["T_max"]
        assert packaged_row["Ref"] == expected["Ref"]
        _assert_fit_gibbs_matches(_shomate_g, packaged_row, expected)

        ambiguous = _ambiguous_temperatures(table_id)
        fit_rows = [
            source_row
            for source_row in _complete_rows(table_id)
            if (
                build_gas_tables.LOW_FIT_T_MIN
                <= source_row["temperature"]
                <= build_gas_tables.LOW_FIT_T_MAX
                and source_row["temperature"] not in ambiguous
            )
        ]
        assert len(fit_rows) >= build_gas_tables.LOW_FIT_MINIMUM_ROWS
        assert fit_rows[0]["temperature"] == build_gas_tables.LOW_FIT_T_MIN
        assert fit_rows[-1]["temperature"] == build_gas_tables.LOW_FIT_T_MAX
        residuals = []
        log_residuals = []
        for source_row in fit_rows:
            temperature = source_row["temperature"]
            residual = abs(
                _janaf_gibbs(temperature, row)
                - _janaf_apparent_gibbs(table_id, temperature)
            )
            residuals.append(residual)
            log_residuals.append(
                residual / (R_J_MOL_K * temperature * math.log(10.0))
            )

        recorded = low_provenance[f"{species}(g)"]
        assert max(residuals) == pytest.approx(
            _fit_residual_metric(recorded, "max_residual_J_per_mol"), abs=1.0e-8
        )
        assert max(log_residuals) == pytest.approx(
            _fit_residual_metric(recorded, "max_residual_log10_K"), abs=1.0e-12
        )
        assert max(residuals) < 2.1
        assert max(log_residuals) < 0.01


def test_low_and_high_gas_fits_are_continuous_at_1500_k(packaged_gas_pack) -> None:
    pack = packaged_gas_pack
    jumps = {}
    for species in build_gas_tables.LOW_T_GAS_SPECIES:
        low = _gas_row_for_interval(pack, species, 2)
        high = _gas_row_for_interval(pack, species, 1)
        jumps[species] = (
            abs(_janaf_gibbs(1500.0, low) - _janaf_gibbs(1500.0, high)),
            abs(_shomate_entropy(low, 1500.0) - _shomate_entropy(high, 1500.0)),
        )

    # Retain the measured-value gate used for the original low-temperature rows.
    assert max(g_jump for g_jump, _ in jumps.values()) < 1.0
    assert max(s_jump for _, s_jump in jumps.values()) < 0.01


def test_k_gas_apparent_gibbs_uses_its_298_k_anchor_across_1032_k(
    packaged_gas_pack,
) -> None:
    table_id = "K-005"
    source_rows = _complete_rows(table_id)
    reference = next(row for row in source_rows if row["temperature"] == 298.15)
    assert reference["formation_enthalpy"] == 89.0

    at_1000 = next(row for row in source_rows if row["temperature"] == 1000.0)
    at_1200 = next(row for row in source_rows if row["temperature"] == 1200.0)
    assert at_1200["formation_enthalpy"] == 0.0
    expected_1200 = (
        reference["formation_enthalpy"] + at_1200["enthalpy_increment"]
    ) * 1000.0 - 1200.0 * at_1200["entropy"]
    assert _janaf_apparent_gibbs(table_id, 1200.0) == pytest.approx(
        expected_1200, abs=1.0e-9
    )

    pack = packaged_gas_pack
    low = _gas_row_for_interval(pack, "K", 2)
    for source_row in (at_1000, at_1200):
        temperature = source_row["temperature"]
        assert _janaf_gibbs(temperature, low) == pytest.approx(
            _janaf_apparent_gibbs(table_id, temperature), abs=2.1
        )


def test_original_gas_interval_1_rows_match_52db3a9_bytes_and_order() -> None:
    lines = (GAS_DATA / "gas-shomate.csv").read_bytes().splitlines(keepends=True)
    header = next(csv.reader([lines[0].decode("utf-8")]))
    retained = [",".join(header[:17]).encode("utf-8") + b"\n"]
    intervals = []
    ion_species = {
        name.removesuffix("(g)") for name in _ION_GAS_PROVENANCE_SPECIES
    } | {
        source[0].removesuffix("(g)")
        for source in build_gas_tables.TRACE_ION_GAS_TEXT_SOURCES
    }
    ps_table_ids = {GAS_TABLE_IDS[species] for species in (
        "P", "P2", "P4", "PO", "PO2", "P4O6", "P4O10", "PS",
        "S", "S2", "S3", "S4", "S5", "S6", "S7", "S8",
        "SO", "SSO", "SO2", "SO3",
    )}
    for line in lines[1:]:
        values = next(csv.reader([line.decode("utf-8")]))
        species = values[0].removesuffix("(g)")
        if (
            species in ion_species
            or species in build_gas_tables.TRACE_GAS_SPECIES
            or species in {
                "Hg", "Au", "Pd", "Pt", "PtO2", "Ir", "Os", "Re2O7",
                "Y", "YO",
                "La", "LaO", "Ce", "CeO", "CeO2", "Pr", "PrO", "Nd", "NdO",
                "Sm", "SmO", "Eu", "EuO", "Gd", "GdO",
                "Tb", "TbO", "Dy", "DyO", "Ho", "HoO", "Er", "ErO",
                "Tm", "TmO", "Yb", "YbO", "Lu", "LuO",
            }
        ):
            continue
        interval = values[2]
        intervals.append(interval)
        if interval == "1" and values[16] not in ps_table_ids:
            if values[0] == "Cr(g)":
                values[7] = "2900"
                retained.append(",".join(values[:17]).encode("utf-8") + b"\n")
                continue
            retained.append(",".join(values[:17]).encode("utf-8") + b"\n")

    assert intervals[: intervals.index("2")] == ["1"] * 63
    assert all(interval == "2" for interval in intervals[intervals.index("2") :])
    assert hashlib.sha256(b"".join(retained)).hexdigest() == _BASE_INTERVAL_1_SHA256


def _meets_same_ref_neighbour(row: dict[str, str], rows: list[dict[str, str]]) -> bool:
    """True when another row of the same species, state, and Ref shares an endpoint."""
    t_min = float(row["T_min"])
    t_max = float(row["T_max"])
    for other in rows:
        if other is row:
            continue
        if (
            other["species_name"] != row["species_name"]
            or other["state"] != row["state"]
            or other["Ref"] != row["Ref"]
        ):
            continue
        if (
            abs(float(other["T_max"]) - t_min) <= 1.0e-6
            or abs(float(other["T_min"]) - t_max) <= 1.0e-6
        ):
            return True
    return False


def _load_current_gas_tables() -> dict[str, list[dict[str, str]]]:
    current_by_table = {}
    for filename in ("gas-shomate.csv", "condensate.csv"):
        current_by_table[filename] = list(
            csv.DictReader(
                io.StringIO((GAS_DATA / filename).read_text(encoding="utf-8"))
            )
        )
    return current_by_table


def test_existing_table_rows_are_bit_identical_to_base() -> None:
    current_by_table = _load_current_gas_tables()
    baseline_tables = {
        filename: list(
            csv.DictReader(
                io.StringIO(
                    subprocess.run(
                        ["git", "show", f"ec31045:src/openimcc/data/gas/{filename}"],
                        cwd=ROOT,
                        check=True,
                        capture_output=True,
                        text=True,
                    ).stdout
                )
            )
        )
        for filename in current_by_table
    }
    promoted_condensate_rows = [
        row
        for row in current_by_table["condensate.csv"]
        if row["species_name"] in {"SiO2(l)", "Na2O(l)"}
    ]
    promoted_rows_csv = io.StringIO(newline="")
    promoted_rows_writer = csv.DictWriter(
        promoted_rows_csv,
        fieldnames=current_by_table["condensate.csv"][0].keys(),
        lineterminator="\n",
    )
    promoted_rows_writer.writeheader()
    promoted_rows_writer.writerows(promoted_condensate_rows)
    assert len(promoted_condensate_rows) == _PROMOTED_CONDENSATE_ROW_COUNT
    assert hashlib.sha256(promoted_rows_csv.getvalue().encode("utf-8")).hexdigest() == (
        _PROMOTED_CONDENSATE_ROWS_SHA256
    ), "reviewed condensate promotion rows changed"

    changed_minima = {
        "H2O(g)": 1000.0,
        "Zn(g)": 1000.0,
        "Cd(g)": 1000.0,
        "Pb(g)": 1000.0,
        "PbO(g)": 1000.0,
        "PbO2(g)": 1000.0,
    }

    for filename, old_rows in baseline_tables.items():
        current_rows = current_by_table[filename]
        for old in old_rows:
            if filename == "condensate.csv" and tuple(
                old.get(column)
                for column in (
                    "species_name", "state", "T_min", "T_max", "Ref", "T_interval"
                )
            ) in _PROMOTED_CONDENSATE_BASELINE_ROW_KEYS:
                continue
            matching = [
                row
                for row in current_rows
                if row["species_name"] == old["species_name"]
                and row["state"] == old["state"]
                and row["T_max"] == old["T_max"]
                and row["Ref"] == old["Ref"]
                and row.get("T_interval") == old.get("T_interval")
            ]
            assert len(matching) == 1, (filename, old, matching)
            current = matching[0]
            expected = dict(old)
            if (
                filename == "gas-shomate.csv"
                and old["T_max"] == "1500"
                and old["species_name"] in changed_minima
            ):
                expected["T_min"] = str(
                    int(changed_minima.get(old["species_name"], float(old["T_min"])))
                )
            elif old["species_name"] == "Na2O(l)" and old["T_max"] == "1500":
                expected["T_min"] = "1000"
            if filename == "gas-shomate.csv" and old["species_name"] == "Cr(g)" and old["T_interval"] == "1":
                expected["T_max"] = current["T_max"]
            if {column: current[column] for column in expected} != expected:
                # A same-Ref seam refit may change coefficients. Rows that do
                # not meet another row of the same Ref stay bitwise identical.
                assert _meets_same_ref_neighbour(current, current_rows), (
                    filename,
                    old["species_name"],
                    old["state"],
                    old["T_min"],
                    old["T_max"],
                    old["Ref"],
                    old.get("T_interval"),
                )
                continue

            # The only old-row change is its runtime lower bound. Identical
            # coefficients therefore preserve its evaluated G and Cp bitwise.
            lower = float(old["T_min"])
            upper = float(old["T_max"])
            for temperature in (lower, (lower + upper) / 2.0, upper):
                if filename == "gas-shomate.csv":
                    old_g, new_g = _shomate_g(old, temperature), _shomate_g(current, temperature)
                    t = temperature / 1000.0
                    old_cp = sum(
                        float(old[key]) * term
                        for key, term in (
                            ("A", 1.0), ("B", t), ("C", t**2),
                            ("D", t**3), ("E", 1.0 / t**2),
                        )
                    )
                    new_cp = sum(
                        float(current[key]) * term
                        for key, term in (
                            ("A", 1.0), ("B", t), ("C", t**2),
                            ("D", t**3), ("E", 1.0 / t**2),
                        )
                    )
                else:
                    old_g = _condensate_gibbs(old, temperature)
                    new_g = _condensate_gibbs(current, temperature)
                    t = temperature / 1000.0
                    old_cp = R_J_MOL_K * sum(
                        float(old[f"dG_{key}"]) * term
                        for key, term in (
                            ("B", 2.0 * t), ("C", 6.0 * t**2),
                            ("D", 12.0 * t**3), ("E", 20.0 * t**4),
                        )
                    )
                    new_cp = R_J_MOL_K * sum(
                        float(current[f"dG_{key}"]) * term
                        for key, term in (
                            ("B", 2.0 * t), ("C", 6.0 * t**2),
                            ("D", 12.0 * t**3), ("E", 20.0 * t**4),
                        )
                    )
                assert struct.pack(">d", old_g) == struct.pack(">d", new_g)
                assert struct.pack(">d", old_cp) == struct.pack(">d", new_cp)


def test_promoted_condensate_coefficient_mutation_fails_bit_identity_gate(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    current_by_table = _load_current_gas_tables()
    promoted_row = next(
        row
        for row in current_by_table["condensate.csv"]
        if row["species_name"] == "SiO2(l)"
        and row["T_min"] == "1996"
        and row["Ref"] == "O-038"
    )
    promoted_row["dG_A"] = str(float(promoted_row["dG_A"]) + 1.0)
    monkeypatch.setattr(
        sys.modules[__name__],
        "_load_current_gas_tables",
        lambda: current_by_table,
    )

    with pytest.raises(AssertionError, match="reviewed condensate promotion rows changed"):
        test_existing_table_rows_are_bit_identical_to_base()


def _condensate_entropy(row: dict, temperature: float) -> float:
    tau = temperature / 1000.0
    return R_J_MOL_K * sum(
        (power + 1) * float(row[f"dG_{name}"]) * tau**power
        for power, name in enumerate("ABCDE")
    )


def _same_ref_join_failures(
    rows: list[dict[str, str]], *, phase: str
) -> list[tuple[str, str, float, float, float, float]]:
    """Open same-Ref joins as (species, ref, T, |dG|, |dS|, |dH|)."""
    failures: list[tuple[str, str, float, float, float, float]] = []
    groups: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    for row in rows:
        groups.setdefault(
            (row["species_name"], row["state"], row["Ref"]), []
        ).append(row)
    for key, members in groups.items():
        members.sort(key=lambda item: float(item["T_min"]))
        for left, right in zip(members, members[1:]):
            if abs(float(left["T_max"]) - float(right["T_min"])) > 1.0e-6:
                continue
            temperature = float(left["T_max"])
            if phase == "gas":
                left_numbers = {name: float(left[name]) for name in "ABCDEFGH"}
                right_numbers = {name: float(right[name]) for name in "ABCDEFGH"}
                g_left, g_right = (
                    _shomate_g(left_numbers, temperature),
                    _shomate_g(right_numbers, temperature),
                )
                s_left = _shomate_entropy(left_numbers, temperature)
                s_right = _shomate_entropy(right_numbers, temperature)
            else:
                g_left = _condensate_gibbs(left, temperature)
                g_right = _condensate_gibbs(right, temperature)
                s_left = _condensate_entropy(left, temperature)
                s_right = _condensate_entropy(right, temperature)
            g_jump = abs(g_left - g_right)
            s_jump = abs(s_left - s_right)
            h_jump = abs((g_left + temperature * s_left) - (g_right + temperature * s_right))
            if (
                g_jump >= 1.0e-3
                or s_jump >= 1.0e-5
                or h_jump >= 1.0e-3 + temperature * 1.0e-5
            ):
                failures.append((key[0], key[2], temperature, g_jump, s_jump, h_jump))
    return failures


def _format_open_joins(
    failures: list[tuple[str, str, float, float, float, float]], *, phase: str
) -> str:
    return "\n".join(
        f"{phase} {species} {reference} at {temperature:g} K: "
        f"|dG|={g_jump:.6g} J/mol |dS|={s_jump:.6g} J/mol/K "
        f"|dH|={h_jump:.6g} J/mol"
        for species, reference, temperature, g_jump, s_jump, h_jump in failures
    )


def _assert_same_ref_joins_continuous(rows: list[dict[str, str]], *, phase: str) -> None:
    """Adjacent same-Ref segments share G, S, and therefore H at the join."""
    failures = _same_ref_join_failures(rows, phase=phase)
    assert not failures, "open same-Ref joins:\n" + _format_open_joins(
        failures, phase=phase
    )


def _default_condensate_join_deltas() -> list[tuple[str, float, float, float, float]]:
    """Return right-minus-left G, S, and H at every packaged default join."""
    pack = load_gas_datapack()
    deltas = []
    for species, members in pack.oxide_df.groupby(level=0, sort=True):
        rows = members.sort_values("T_min")
        for index in range(1, len(rows)):
            left, right = rows.iloc[index - 1], rows.iloc[index]
            temperature = float(right["T_min"])
            if not math.isclose(
                float(left["T_max"]), temperature, rel_tol=0.0, abs_tol=1.0e-8
            ):
                continue
            left_row, right_row = left.to_dict(), right.to_dict()
            left_g = _condensate_gibbs(left_row, temperature)
            right_g = _condensate_gibbs(right_row, temperature)
            left_s = _condensate_entropy(left_row, temperature)
            right_s = _condensate_entropy(right_row, temperature)
            left_h = left_g + temperature * left_s
            right_h = right_g + temperature * right_s
            deltas.append((
                str(species), temperature,
                right_g - left_g, right_s - left_s, right_h - left_h,
            ))
    return deltas


def test_packaged_default_condensate_gibbs_is_continuous_at_every_join() -> None:
    deltas = _default_condensate_join_deltas()
    assert deltas
    discontinuities = [
        (species, temperature, delta_g)
        for species, temperature, delta_g, _delta_s, _delta_h in deltas
        if abs(delta_g) > 10.0
    ]
    assert not discontinuities, (
        "packaged default condensate G° discontinuities exceed 10 J/mol: "
        f"{discontinuities}"
    )


def test_packaged_default_condensate_derivative_jumps_are_bounded() -> None:
    entropy_limit = 5.0  # J/(mol K); covers the existing fitted joins below.
    enthalpy_limit = 5000.0  # J/mol; retains the two documented v1 exceptions.
    deltas = _default_condensate_join_deltas()
    failures = [
        (species, temperature, delta_s, delta_h)
        for species, temperature, _delta_g, delta_s, delta_h in deltas
        if abs(delta_s) > entropy_limit or abs(delta_h) > enthalpy_limit
    ]
    assert not failures, (
        "packaged default condensate derivative jumps exceed bounds "
        f"(|ΔS|≤{entropy_limit:g} J/(mol K), "
        f"|ΔH|≤{enthalpy_limit / 1000:g} kJ/mol): {failures}"
    )

    # Known v1 joins remain within these bounds and are outside this change's scope.
    known = {
        ("Re(cr)", 1200.0): (-3.233869640374081, -3873.531245462924),
        ("ZrO2(l)", 1500.0): (2.1849550598791154, 3277.464486093726),
    }
    for key, expected in known.items():
        actual = next(
            (delta_s, delta_h)
            for species, temperature, _delta_g, delta_s, delta_h in deltas
            if (species, temperature) == key
        )
        assert actual == pytest.approx(expected, abs=0.02)

    # These are the derivative jumps computed from the rejected default v2
    # artifact. Applying the same bounds rejects that table while
    # the restored v1 table passes; no v2 table is retained in the package.
    rejected_v2_join_deltas = (
        ("Ga2O3(l)", 1550.0, -182.2322309099, -282459.957910),
        ("Ga2O3(l)", 1740.0, 99.8075134205, 173665.073352),
        ("Ga2O3(l)", 2080.0, 89.3349636063, 185816.330230),
        ("In2O3(l)", 1550.0, -78.0684555094, -121006.106040),
        ("In2O3(l)", 1740.0, -115.7090680926, -201333.778481),
        ("In2O3(l)", 2186.0, 199.5771224424, 436275.415614),
    )
    rejected = [
        (species, temperature, delta_s, delta_h)
        for species, temperature, delta_s, delta_h in rejected_v2_join_deltas
        if abs(delta_s) > entropy_limit or abs(delta_h) > enthalpy_limit
    ]
    assert len(rejected) == len(rejected_v2_join_deltas)


# Joins the condensate builder could not close inside the donor residual and
# the donor Cp band, plus reference liquids a shipped pack still uses.
# K2O(l) K-012 at 2000 K is the pack-reference seam: |dG| = 1.85546 J/mol,
# |dS| = 0.107941 J/(mol K). Closing it would move every D066 pack.
# K(g) K-005 at 1500 K (|dG| = 0.0301251 J/mol, |dS| = 9.53606e-05 J/(mol K))
# and O(g) O-001 at 1500 K (|dG| = 0.350575 J/mol, |dS| = 0.000219927 J/(mol K))
# stay open because the FC87 reference is built from those gas rows.
# Al2O3(l) Al-100-SC-CP at 1500 K (|dG| = 0.34719 J/mol,
# |dS| = 0.00118767 J/(mol K)) and at 2000 K (|dG| = 0.0431311 J/mol,
# |dS| = 0.000101609 J/(mol K)), and MnO(l) at 1600 K
# (|dG| = 0.0268662 J/mol, |dS| = 0.00257461 J/(mol K)) and at 2200 K
# (|dG| = 0.107096 J/mol, |dS| = 0.00265833 J/(mol K)), stay open because
# shipped redox packs copy those rows.
_OPEN_GAS_JOINS = frozenset({
    ("K(g)", "K-005", 1500.0),
    ("O(g)", "O-001", 1500.0),
})
_OPEN_CONDENSATE_JOINS = frozenset({
    ("Al2O3(l)", "Al-100-SC-CP", 1500.0),
    ("Al2O3(l)", "Al-100-SC-CP", 2000.0),
    ("Ag2O(l)", "P672-Ag2O-LFS", 1600.0),
    ("Ag2O(l)", "P672-Ag2O-LFS", 2000.0),
    ("B2O3(l)", "B-096", 1500.0),
    ("Ce2O3(l)", "Konings-Table88-Tf2512", 1900.0),
    ("Cs2O(l)", "NG-1842", 1500.0),
    ("Cu2O(l)", "Cu-020", 1500.0),
    ("Cu2O(l)", "Cu-020", 2000.0),
    ("Eu2O3(l)", "Konings-Table88-Tf2622", 1900.0),
    ("Gd2O3(l)", "Konings-Table88-Tf2693", 1900.0),
    ("GeO2(l)", "NG-12434", 2400.0),
    ("HfO2(l)", "LFS[P672-HfO2-c;Tf=3073.15]-CP-EXT-1800", 1600.0),
    ("HfO2(l)", "LFS[P672-HfO2-c;Tf=3073.15]-CP-EXT-1800", 2000.0),
    ("Ho2O3(l)", "Konings-Table88-Tf2686", 1900.0),
    ("K2O(l)", "K-012", 2000.0),
    ("La2O3(l)", "Konings-Table88-Tf2577", 1900.0),
    ("Li2O(l)", "Li-015", 1400.0),
    ("Lu2O3(l)", "Konings-Table88-Tf2762", 2000.0),
    ("MnO(l)", "LFS[MnO-IVTAN-1435;Tf=2120]", 1600.0),
    ("MnO(l)", "LFS[MnO-IVTAN-1435;Tf=2120]", 2200.0),
    ("MoO3(l)", "Mo-015", 1600.0),
    ("Nd2O3(l)", "Konings-Table88-Tf2577", 1900.0),
    ("Pr2O3(l)", "Konings-Table88-Tf2583", 1900.0),
    ("Rb2O(l)", "NG-1841", 1500.0),
    ("Sb2O3(l)", "P672-Sb2O3-LFS", 1600.0),
    ("Sb2O3(l)", "P672-Sb2O3-LFS", 2000.0),
    ("Sm2O3(l)", "Konings-Table88-Tf2613", 1900.0),
    ("SnO(l)", "NG-1848", 2000.0),
    ("SrO(l)", "O-014", 1500.0),
    ("Tb2O3(l)", "Konings-Table88-Tf2682", 1900.0),
    ("ThO2(l)", "LFS[P672-ThO2-c;Tf=3650]-CP-EXT-2500", 1600.0),
    ("ThO2(l)", "LFS[P672-ThO2-c;Tf=3650]-CP-EXT-2500", 2000.0),
    ("UO2(l)", "NG-1977-SC-CP", 1500.0),
    ("WO3(l)", "O-066", 1500.0),
    ("WO3(l)", "O-066", 2000.0),
    ("WO3(l)", "O-066", 2500.0),
    ("Y2O3(l)", "LFS[P672-Y2O3-c;Tf=2712]-CP-EXT-2000", 1600.0),
    ("Y2O3(l)", "LFS[P672-Y2O3-c;Tf=2712]-CP-EXT-2000", 2000.0),
    ("Yb2O3(l)", "Konings-Table88-Tf2707", 2000.0),
    ("ZrO2(l)", "O-053", 1500.0),
})


def test_condensate_transition_refuses_a_window_outside_the_donor_residual() -> None:
    """A Hermite window whose Gibbs move exceeds the donor residual is not inserted."""

    def row(shift: float, residual: float, t_min: float, t_max: float) -> dict[str, str]:
        return {
            "species_name": "GeO2(l)",
            "state": "l",
            "Ref": "NG-12434",
            "T_min": format(t_min, ".15g"),
            "T_max": format(t_max, ".15g"),
            "dH298_R": "0",
            "dG_A": format(shift, ".15g"),
            "dG_B": "0",
            "dG_C": "0",
            "dG_D": "0",
            "dG_E": "0",
            "_max_residual_J_per_mol": format(residual, ".15g"),
        }

    left = row(0.0, 0.05, 1200.0, 1500.0)
    right = row(1.0, 0.05, 1500.0, 3000.0)
    rows = [left, right]
    inserted = build_gas_tables._insert_condensate_transition(rows, [left, right], left, right)
    assert inserted is False
    assert [float(item["T_min"]) for item in rows] == [1200.0, 1500.0]


def test_gas_transition_refuses_a_window_outside_the_donor_residual() -> None:
    def row(a: float, t_min: float, t_max: float) -> dict[str, str]:
        return {
            "species_name": "A(g)",
            "state": "g",
            "Ref": "example",
            "T_min": format(t_min, ".15g"),
            "T_max": format(t_max, ".15g"),
            "dH298_R": "0",
            "A": format(a, ".15g"),
            "B": "0",
            "C": "0",
            "D": "0",
            "E": "0",
            "F": "0",
            "G": "0",
            "H": "0",
            "_max_residual_J_per_mol": "0.01",
        }

    left = row(0.0, 1000.0, 1500.0)
    right = row(20.0, 1500.0, 3000.0)
    rows = [left, right]
    before = [dict(item) for item in rows]

    with pytest.raises(ValueError, match=r"A\(g\).*1500 K.*Gibbs move.*donor budget"):
        build_gas_tables._insert_gas_transition(rows, [left, right], left, right)

    assert rows == before


def test_gas_seam_pin_propagates_an_out_of_residual_window_error() -> None:
    def row(a: float, t_min: float, t_max: float) -> dict[str, str]:
        return {
            "species_name": "A(g)",
            "state": "g",
            "Ref": "example",
            "T_min": format(t_min, ".15g"),
            "T_max": format(t_max, ".15g"),
            "dH298_R": "0",
            "A": format(a, ".15g"),
            "B": "0",
            "C": "0",
            "D": "0",
            "E": "0",
            "F": "0",
            "G": "0",
            "H": "0",
            "_max_residual_J_per_mol": "0.01",
            "_source_rows": [],
        }

    left = row(0.0, 1000.0, 1500.0)
    right = row(20.0, 1500.0, 3000.0)
    rows = [left, right]

    with pytest.raises(ValueError, match=r"gas transition at 1500 K.*donor budget"):
        build_gas_tables._pin_gas_same_ref_seams(rows)


def test_condensate_transition_inserts_when_g_and_cp_stay_inside_the_donor() -> None:
    """A small join closes with a window that stays on the donor polynomial."""

    def row(shift: float, t_min: float, t_max: float) -> dict[str, str]:
        return {
            "species_name": "ZnO(l)",
            "state": "l",
            "Ref": "example",
            "T_min": format(t_min, ".15g"),
            "T_max": format(t_max, ".15g"),
            "dH298_R": "0",
            "dG_A": format(shift, ".15g"),
            "dG_B": "10",
            "dG_C": "0",
            "dG_D": "0",
            "dG_E": "0",
            "_max_residual_J_per_mol": "10",
        }

    left = row(0.0, 1200.0, 1500.0)
    right = row(1.0e-4, 1500.0, 3000.0)
    rows = [left, right]
    inserted = build_gas_tables._insert_condensate_transition(rows, [left, right], left, right)
    assert inserted is True
    assert len(rows) == 3
    _assert_same_ref_joins_continuous(rows, phase="condensate")


def test_same_ref_interval_joins_are_continuous_in_g_s_and_h() -> None:
    gas_rows = list(csv.DictReader(
        io.StringIO((GAS_DATA / "gas-shomate.csv").read_text(encoding="utf-8"))
    ))
    condensate_rows = list(csv.DictReader(
        io.StringIO((GAS_DATA / "condensate.csv").read_text(encoding="utf-8"))
    ))
    gas_failures = _same_ref_join_failures(gas_rows, phase="gas")
    gas_actual = {
        (species, reference, temperature)
        for species, reference, temperature, *_ in gas_failures
    }
    assert gas_actual == _OPEN_GAS_JOINS, _format_open_joins(
        gas_failures, phase="gas"
    )
    failures = _same_ref_join_failures(condensate_rows, phase="condensate")
    actual = {(species, reference, temperature) for species, reference, temperature, *_ in failures}
    assert actual == _OPEN_CONDENSATE_JOINS, _format_open_joins(
        failures, phase="condensate"
    )


def test_planted_entropy_jump_fails_same_ref_continuity() -> None:
    """A 0.1 J/(mol K) entropy step at a closed join must fail the gate.

    Raising dG_A by 0.1/R raises condensate S by 0.1 J/(mol K) at every
    temperature, including the shared endpoint. The plant is applied on a
    join the packaged table already closes, so the new failure is the plant.
    """
    condensate_rows = list(csv.DictReader(
        io.StringIO((GAS_DATA / "condensate.csv").read_text(encoding="utf-8"))
    ))
    before = {
        (species, reference, temperature)
        for species, reference, temperature, *_ in _same_ref_join_failures(
            condensate_rows, phase="condensate"
        )
    }
    groups: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    for row in condensate_rows:
        groups.setdefault(
            (row["species_name"], row["state"], row["Ref"]), []
        ).append(row)
    planted = None
    planted_key = None
    for members in groups.values():
        members.sort(key=lambda item: float(item["T_min"]))
        for left, right in zip(members, members[1:]):
            if abs(float(left["T_max"]) - float(right["T_min"])) > 1.0e-6:
                continue
            key = (right["species_name"], right["Ref"], float(left["T_max"]))
            if key not in before:
                planted = right
                planted_key = key
                break
        if planted is not None:
            break
    assert planted is not None and planted_key is not None
    planted["dG_A"] = format(float(planted["dG_A"]) + 0.1 / R_J_MOL_K, ".16g")
    after = _same_ref_join_failures(condensate_rows, phase="condensate")
    planted_failure = next(
        item for item in after
        if (item[0], item[1], item[2]) == planted_key
    )
    assert planted_failure[4] == pytest.approx(0.1, abs=1.0e-6)


def test_new_low_gas_rows_have_source_fits_and_continuous_seams(
    packaged_gas_pack,
) -> None:
    gas_pack = packaged_gas_pack
    seam_species = (
        "HCl", "HF", "NaCl", "(NaCl)2", "KCl", "(KCl)2",
        "NaF", "(NaF)2", "KF", "(KF)2", "Hg",
    )
    janaf_sources = {
        source[0].removesuffix("(g)"): source
        for source in build_gas_tables.TRACE_JANAF_YAML_GAS_SOURCES
    }
    for species in seam_species:
        rows = gas_pack.gas_df.loc[gas_pack.gas_df.index == f"{species}(g)"]
        low = rows.loc[
            (rows["T_min"].astype(float) == 1000.0)
            & (rows["T_max"].astype(float) == 1200.0)
        ].iloc[0]
        upper = rows.loc[rows["T_min"].astype(float) == 1200.0].iloc[0]
        delta_g = abs(_shomate_g(low, 1200.0) - _shomate_g(upper, 1200.0))
        t = 1.2
        low_cp = sum(
            float(low[key]) * term
            for key, term in (("A", 1.0), ("B", t), ("C", t**2), ("D", t**3), ("E", 1.0 / t**2))
        )
        upper_cp = sum(
            float(upper[key]) * term
            for key, term in (("A", 1.0), ("B", t), ("C", t**2), ("D", t**3), ("E", 1.0 / t**2))
        )
        assert delta_g < 1.0
        assert abs(low_cp - upper_cp) < 0.01

        if species == "Hg":
            fitted = build_gas_tables._fit_burcat_metal_gas_row(
                "Hg(g)", "burcat-hg.json", "Hg(g)", "Hg", 1, 0,
                interval=3, fit_t_min=1000.0, fit_t_max=1500.0,
            )
        else:
            fitted = build_gas_tables._fit_row(
                JANAF_DATA,
                *janaf_sources[species],
                t_interval=2,
                fit_t_min=1000.0,
                fit_t_max=1500.0,
                minimum_rows=6,
            )
        fitted["T_max"] = "1200"
        assert float(fitted["_max_residual_J_per_mol"]) < 10.0
        _assert_fit_gibbs_matches(_shomate_g, low.to_dict(), fitted)


@pytest.mark.slow
def test_low_oxide_condensate_rows_fit_source_and_close_gibbs_cp_seams() -> None:
    gas_pack = load_gas_datapack(oxide_path=LEGACY_JANAF_CONDENSATE)
    species_names = ("K2O(l)", "SiO2(l)", "Al2O3(l)", "MgO(l)", "CaO(l)")
    generated = build_gas_tables.build_condensate_rows(JANAF_DATA)

    def entropy(row: dict, temperature: float) -> float:
        tau = temperature / 1000.0
        coefficients = [float(row[f"dG_{key}"]) for key in "ABCDE"]
        polynomial = sum(value * tau**power for power, value in enumerate(coefficients))
        derivative = sum(
            power * coefficients[power] * tau ** (power - 1)
            for power in range(1, 5)
        )
        return R_J_MOL_K * (polynomial + tau * derivative)

    for species in species_names:
        rows = gas_pack.oxide_df.loc[gas_pack.oxide_df.index == species]
        low = rows.loc[
            (rows["T_min"].astype(float) == 1000.0)
            & (rows["T_max"].astype(float) == 1200.0)
        ].iloc[0]
        upper = rows.loc[rows["T_min"].astype(float) == 1200.0].iloc[0]
        generated_row = next(
            row for row in generated
            if row["species_name"] == species
            and float(row["T_min"]) == 1000.0
            and float(row["T_max"]) == 1200.0
        )
        assert float(generated_row["_max_residual_J_per_mol"]) < 10.0
        assert abs(
            _condensate_gibbs(low.to_dict(), 1200.0)
            - _condensate_gibbs(upper.to_dict(), 1200.0)
        ) < 1.0e-5
        assert abs(entropy(low.to_dict(), 1200.0) - entropy(upper.to_dict(), 1200.0)) < 1.0e-5

        t = 1.2
        low_cp = R_J_MOL_K * sum(
            float(low[f"dG_{key}"]) * term
            for key, term in (
                ("B", 2.0 * t), ("C", 6.0 * t**2),
                ("D", 12.0 * t**3), ("E", 20.0 * t**4),
            )
        )
        upper_cp = R_J_MOL_K * sum(
            float(upper[f"dG_{key}"]) * term
            for key, term in (
                ("B", 2.0 * t), ("C", 6.0 * t**2),
                ("D", 12.0 * t**3), ("E", 20.0 * t**4),
            )
        )
        assert abs(low_cp - upper_cp) < 1.0e-5

    # The K2O liquid entropy at its selected fusion anchor includes the
    # measured crystal entropy and the selected 33.74 J/(mol K) fusion jump.
    from tools.liquid_from_solid import liquid_from_solid

    inputs = json.loads((ROOT / "data-src/liquid-from-solid-inputs.json").read_text())[
        "rows"
    ]["K2O"]
    crystal = build_gas_tables._load_record(
        JANAF_DATA / f"{inputs['crystal_table_id']}.yaml"
    )
    construction = liquid_from_solid("K2O", crystal, inputs["inputs"])
    k2o_low = gas_pack.oxide_df.loc["K2O(l)"]
    k2o_low = k2o_low.loc[
        (k2o_low["T_min"].astype(float) == 1000.0)
        & (k2o_low["T_max"].astype(float) == 1200.0)
    ].iloc[0].to_dict()
    fusion_temperature = construction.fusion_temperature_k
    assert abs(
        entropy(k2o_low, fusion_temperature)
        - (construction.crystal_entropy_at_fusion_j_mol_k + 33.74)
    ) < 1.0e-5
    assert abs(
        _condensate_gibbs(k2o_low, fusion_temperature)
        - construction.at(fusion_temperature).gibbs_kj_mol * 1000.0
    ) < 1.0e-5


def _hand_nasa7_properties(record: dict, temperature: float) -> tuple[float, float, float]:
    interval = next(
        (
            item
            for item in record["intervals"]
            if item["T_min_K"]["value"] <= temperature <= item["T_max_K"]["value"]
        ),
        None,
    )
    if interval is None and temperature < record["intervals"][0]["T_min_K"]["value"]:
        interval = record["intervals"][0]
    assert interval is not None
    a = [float(item["value"]) for item in interval["a_coefficients"]]
    a1, a2, a3, a4, a5, a6, a7 = a
    cp_R = (
        a1 / temperature**2
        + a2 / temperature
        + a3
        + a4 * temperature
        + a5 * temperature**2
        + a6 * temperature**3
        + a7 * temperature**4
    )
    h_rt = (
        -a1 / temperature**2
        + a2 * math.log(temperature) / temperature
        + a3
        + a4 * temperature / 2.0
        + a5 * temperature**2 / 3.0
        + a6 * temperature**3 / 4.0
        + a7 * temperature**4 / 5.0
        + float(interval["b1"]["value"]) / temperature
    )
    s_R = (
        -a1 / (2.0 * temperature**2)
        - a2 / temperature
        + a3 * math.log(temperature)
        + a4 * temperature
        + a5 * temperature**2 / 2.0
        + a6 * temperature**3 / 3.0
        + a7 * temperature**4 / 4.0
        + float(interval["b2"]["value"])
    )
    return cp_R, h_rt, s_R


def test_nasa_rows_match_anchored_card_evaluation_and_2000_k_hand_check(
    packaged_gas_pack,
) -> None:
    pack = packaged_gas_pack
    lh84 = yaml.safe_load((LH84_DATA / "lh84.yaml").read_text(encoding="utf-8"))
    lh84_rows = {row["species_name"]: row for row in lh84["rows"]}
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    recorded = {
        (row["species_name"], int(row.get("T_interval", 1))): row
        for row in provenance["rows"]
        if row["species_name"] in {"Na2O(g)", "K2O(g)"}
    }

    for species, table_id in NASA_TABLE_IDS.items():
        cation_table_id = "Na-005" if species == "Na2O" else "K-005"
        rows, checks = build_gas_tables._nasa_source_rows(
            _nasa_record(table_id),
            lh84_rows[species + "(g)"],
            {cation_table_id: _record(cation_table_id), "O-029": _record("O-029")},
            cation_table_id,
        )
        assert [row["temperature"] for row in rows] == list(
            np.arange(1500.0, 3000.1, 100.0)
        )

        fitted = _gas_row_for_interval(pack, species, 1)
        residuals = [
            abs(
                _janaf_gibbs(row["temperature"], fitted)
                - row["formation_gibbs_energy"] * 1000.0
            )
            for row in rows
        ]
        assert max(residuals) == pytest.approx(
            _fit_residual_metric(recorded[(species + "(g)", 1)], "max_residual_J_per_mol"),
            abs=1e-9,
        )
        assert max(residuals) < 1e-3

        card = _nasa_record(table_id)
        cp_R, h_rt, s_R = _hand_nasa7_properties(card, 2000.0)
        assert cp_R == pytest.approx(
            build_gas_tables._nasa7_properties(card, 2000.0)["cp_R"]
        )
        hand_card_g = R_J_MOL_K * 2000.0 * (h_rt - s_R)
        assert hand_card_g == pytest.approx(
            checks["card_gibbs_check_J_per_mol"], abs=1e-8
        )

        lh = lh84_rows[species + "(g)"]
        dfh_over_R = float(lh["dfH_over_R_kK"]["value"]) * 1000.0
        hinc_over_R = float(lh["Hinc_over_R_kK"]["value"]) * 1000.0
        card_298 = _hand_nasa7_properties(card, 298.15)
        h_over_R = (
            dfh_over_R
            - hinc_over_R
            + hinc_over_R
            + 2000.0 * h_rt
            - 298.15 * card_298[1]
        )
        # LH84's 1 atm S° to the 1 bar runtime standard state: +ln(1.01325).
        entropy = R_J_MOL_K * (
            float(lh["S_over_R"]["value"]) + math.log(1.01325) + s_R - card_298[2]
        )
        hand_anchored_g = R_J_MOL_K * h_over_R - 2000.0 * entropy
        assert hand_anchored_g == pytest.approx(
            checks["anchored_card_gibbs_check_J_per_mol"], abs=1e-8
        )


def test_nasa_low_rows_use_piecewise_cards_and_lh84_anchors(packaged_gas_pack) -> None:
    pack = packaged_gas_pack
    lh84 = yaml.safe_load((LH84_DATA / "lh84.yaml").read_text(encoding="utf-8"))
    lh84_rows = {row["species_name"]: row for row in lh84["rows"]}
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    recorded = {
        row["species_name"]: row
        for row in provenance["rows"]
        if row["table"] == "gas"
        and row["species_name"] in {"Na2O(g)", "K2O(g)"}
        and int(row.get("T_interval", 1)) == 2
    }

    for species, table_id in NASA_TABLE_IDS.items():
        cation_table_id = "Na-005" if species == "Na2O" else "K-005"
        source_rows, checks = build_gas_tables._nasa_source_rows(
            _nasa_record(table_id),
            lh84_rows[species + "(g)"],
            {cation_table_id: _record(cation_table_id), "O-029": _record("O-029")},
            cation_table_id,
            fit_t_min=500.0,
            fit_t_max=1500.0,
        )
        assert [row["temperature"] for row in source_rows] == list(
            np.arange(500.0, 1500.1, 100.0)
        )
        low = _gas_row_for_interval(pack, species, 2)
        assert (int(low["T_min"]), int(low["T_max"])) == (500, 1500)
        residuals = [
            abs(
                _janaf_gibbs(source["temperature"], low)
                - source["formation_gibbs_energy"] * 1000.0
            )
            for source in source_rows
        ]
        assert max(residuals) == pytest.approx(
            _fit_residual_metric(recorded[species + "(g)"], "max_residual_J_per_mol"), abs=1e-9
        )
        assert max(residuals) < 2.0e-2
        assert checks["check_temperature_K"] == 1500.0
        assert checks["card_gibbs_check_J_per_mol"] is not None
        assert checks["breakpoint_checks"]
        assert checks["breakpoint_checks"][0]["temperature_K"] == 1000.0
        assert abs(checks["breakpoint_checks"][0]["delta_H_J_per_mol"]) < 1.0e-3
        assert abs(checks["breakpoint_checks"][0]["delta_S_J_per_mol_K"]) < 1.0e-6


def test_na2o_liquid_to_gas_reaction_uses_new_gas_row_and_existing_condensate(
    packaged_gas_pack,
) -> None:
    from openimcc.gas import _oxide_row_for_T

    pack = packaged_gas_pack
    gas_row = _gas_row_for_interval(pack, "Na2O", 1)
    temperature = 2000.0
    oxide_row = _oxide_row_for_T(pack.oxide_df, "Na2O(l)", temperature)
    tau = temperature / 1000.0
    oxide_poly = sum(
        float(oxide_row[column]) * tau**power
        for power, column in enumerate(("dG_A", "dG_B", "dG_C", "dG_D", "dG_E"))
    )
    hand_liquid_g = (
        -R_J_MOL_K * temperature * oxide_poly
        + R_J_MOL_K * float(oxide_row["dH298_R"]) * 1000.0
    )
    assert hand_liquid_g == pytest.approx(_lamor_gibbs(temperature, oxide_row))

    lh84 = yaml.safe_load((LH84_DATA / "lh84.yaml").read_text(encoding="utf-8"))
    lh84_na = next(row for row in lh84["rows"] if row["species_name"] == "Na2O(g)")
    source_rows, _ = build_gas_tables._nasa_source_rows(
        _nasa_record("NG-0905"),
        lh84_na,
        {"Na-005": _record("Na-005"), "O-029": _record("O-029")},
        "Na-005",
    )
    source_2000 = next(row for row in source_rows if row["temperature"] == temperature)
    gas_g = _janaf_gibbs(temperature, gas_row)
    hand_reaction_g = source_2000["formation_gibbs_energy"] * 1000.0 - hand_liquid_g
    assert gas_g - hand_liquid_g == pytest.approx(hand_reaction_g, abs=1e-3)


def test_na_supercooled_parent_liquid_covers_low_gas_and_melt_activity(
    packaged_gas_pack,
) -> None:
    from openimcc import evaluate as evaluate_imcc

    composition = {
        "SiO2": 51.85068,
        "MgO": 4.78527,
        "FeO": 13.77307,
        "CaO": 9.02862,
        "Al2O3": 14.80572,
        "TiO2": 1.73824,
        "Na2O": 3.23108,
        "K2O": 0.78732,
    }
    melt = evaluate_imcc(composition, 1800.0, basis_type="wt")
    assert melt.activity("Na2O") > 0.0

    gas = evaluate_gas(
        {"Na2O": melt.activity("Na2O")},
        1200.0,
        1.0e-10,
        packaged_gas_pack,
        gas_species=("Na2O",),
    )
    assert gas["Na2O"] > 0.0
    assert "1405.2 K" in gas.domain_flags["Na2O"]


def test_p2o5_liquid_rows_reproduce_jung_hudon_on_janaf_1bar_gas_references(
    packaged_gas_pack,
) -> None:
    pack = packaged_gas_pack
    source = json.loads(
        (PUBLISHED_DATA / "jung-hudon-p2o5.json").read_text(encoding="utf-8")
    )
    source_manifest = yaml.safe_load(
        (PUBLISHED_DATA / "PROVENANCE.yaml").read_text(encoding="utf-8")
    )
    source_record = next(
        record
        for record in source_manifest["records"]
        if record["record_id"] == "Jung-Hudon-2012"
    )
    assert source_record["tier"] == 2
    assert source_record["source_sha256"] == hashlib.sha256(
        (PUBLISHED_DATA / "jung-hudon-p2o5.json").read_bytes()
    ).hexdigest()
    assert source["equation_verification"]["source_locator"].endswith(
        "Equation (3), reproducing the P2O5(l) assessment from Jung and Hudon (2012)."
    )

    liquid_rows = pack.oxide_df.loc[
        pack.oxide_df.index == "P2O5(l)"
    ].sort_values("T_min")
    assert list(zip(liquid_rows["T_min"], liquid_rows["T_max"])) == [
        (1200.0, 1500.0),
        (1500.0, 3000.0),
    ]
    reaction = source["delta_g_standard_j_mol"]
    pressure_slope = float(reaction["slope"]) + (
        3.5 * R_J_MOL_K * math.log(1.01325)
    )

    for temperature in (1200.0, 1500.0, 1873.0, 2000.0, 3000.0):
        p2o5 = species_thermo("P2O5", "l", temperature, pack)
        p2 = species_thermo("P2", "g", temperature, pack)
        oxygen = species_thermo("O2", "g", temperature, pack)
        reaction_g = p2o5.G_J_mol - p2.G_J_mol - 2.5 * oxygen.G_J_mol
        expected = float(reaction["intercept"]) + pressure_slope * temperature
        assert reaction_g == pytest.approx(expected, abs=25.0)
        assert p2o5.source_table_id == "Jung-Hudon-2012"


def test_fitted_condensate_rows_reproduce_every_complete_janaf_g_app_row(
    packaged_gas_pack,
) -> None:
    """Fitted liquid rows reproduce their JANAF source, not just their fit.

    Premise: the runtime condensate form ``1000*R*dH298_R - R*T*P(T/1000)``
    must equal the source apparent Gibbs energy
    ``(dfH(298) + H - H(298))*1000 - T*S`` at every complete source node in
    each row's declared fit interval. Unit check: both sides are J/mol.
    Sanity: the quartic in T/1000 cannot carry the exact constant-Cp ``ln T``
    and ``1/T`` terms, so every fitted liquid stays below the residual gate.
    """
    from openimcc.gas import _lamor_gibbs

    pack = packaged_gas_pack
    legacy_pack = load_gas_datapack(oxide_path=LEGACY_JANAF_CONDENSATE)
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    recorded = {
        (row["species_name"], tuple(row["T_range_K"])): row
        for row in provenance["rows"]
        if row["table"] == "condensate"
    }
    for species, table_id in FITTED_CONDENSATE_TABLE_IDS.items():
        fit_t_min = build_gas_tables._FIT_T_MIN_BY_TABLE.get(
            table_id, build_gas_tables.FIT_T_MIN
        )
        runtime_t_min = 1500.0 if species == "Na2O(l)" else fit_t_min
        source_pack = (
            legacy_pack if species in {"SiO2(l)", "Na2O(l)"} else pack
        )
        fitted_rows = source_pack.oxide_df.loc[[species]]
        fitted_rows = fitted_rows.loc[
            fitted_rows["T_min"].astype(float) >= runtime_t_min
        ]
        # Seam windows split the old high interval. Each source node is scored
        # against the row that contains it.
        row = None
        maximum_j = 0.0
        maximum_log10 = 0.0
        nodes = 0
        source_rows = _complete_rows(table_id)
        if species == "Na2O(l)":
            source_rows = [
                row for row in source_rows if row["temperature"] != 1500.0
            ]
            source_rows.append({
                "temperature": 1500.0,
                "heat_capacity": 104.600,
                "entropy": 260.601,
                "enthalpy_increment": 125.714,
            })
        for source_row in source_rows:
            temperature = source_row["temperature"]
            if (
                not fit_t_min <= temperature <= 3000.0
                or (
                    temperature in _ambiguous_temperatures(table_id)
                    and not (species == "Na2O(l)" and temperature == 1500.0)
                )
            ):
                continue
            fitted_row = row
            if fitted_row is None:
                matching = fitted_rows.loc[
                    (fitted_rows["T_min"].astype(float) <= temperature)
                    & (fitted_rows["T_max"].astype(float) >= temperature)
                ]
                fitted_row = matching.iloc[0]
            residual = abs(
                _lamor_gibbs(temperature, fitted_row)
                - _source_g_app_from_row(table_id, source_row)
            )
            maximum_j = max(maximum_j, residual)
            maximum_log10 = max(
                maximum_log10,
                residual / (R_J_MOL_K * temperature * math.log(10.0)),
            )
            nodes += 1
        expected_nodes = {
            "TiO2(l)": 15,
            "Cr2O3(l)": 11,
            "V2O3(l)": 13,
            "NbO2(l)": 15,
            "Ta2O5(l)": 15,
            "Na2O(l)": 16,
        }[species]
        assert nodes == expected_nodes
        max_log10_limit = {
            "TiO2(l)": 0.001,
            "Cr2O3(l)": 0.001,
            "V2O3(l)": 0.001,
            "NbO2(l)": 0.001,
            "Ta2O5(l)": 0.001,
            "Na2O(l)": 0.001,
        }[species]
        max_j_limit = {
            "TiO2(l)": 10.0,
            "Cr2O3(l)": 10.0,
            "V2O3(l)": 10.0,
            "NbO2(l)": 10.0,
            "Ta2O5(l)": 10.0,
            "Na2O(l)": 10.0,
        }[species]
        assert maximum_log10 <= max_log10_limit
        assert maximum_j < max_j_limit
        selected_records = [
            item for (name, bounds), item in recorded.items()
            if name == species and bounds[0] >= runtime_t_min
        ]
        assert maximum_j == pytest.approx(
            max(_fit_residual_metric(item, "max_residual_J_per_mol") for item in selected_records),
            abs=1e-6,
        )
        assert maximum_log10 == pytest.approx(
            max(_fit_residual_metric(item, "max_residual_log10_K") for item in selected_records),
            abs=1e-9,
        )


def test_ba_sr_zr_janaf_liquids_fit_each_printed_node(packaged_gas_pack) -> None:
    """Direct liquid fits stay below the 10 J/mol gate on every source node."""
    from openimcc.gas import _lamor_gibbs

    pack = packaged_gas_pack
    source_by_parent = {
        "BaO(l)": "Ba-035",
        "SrO(l)": "O-014",
        "ZrO2(l)": "O-053",
    }
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    recorded = {
        (row["species_name"], tuple(row["T_range_K"])): row
        for row in provenance["rows"]
        if row["table"] == "condensate"
    }
    for species, table_id in source_by_parent.items():
        source_rows = _complete_rows(table_id)
        source_rows.extend(
            build_gas_tables._recover_thermal_transition_rows(
                _record(table_id)["table"]
            )
        )
        nodes = sorted({
            row["temperature"] for row in source_rows
            if 1200.0 <= row["temperature"] <= 3000.0
        })
        intervals = sorted(
            pack.oxide_df.loc[species, "T_min"].astype(float).unique().tolist()
        )
        expected_intervals = {
            "BaO(l)": [1200.0, 1500.0, 1560.0, 1970.0, 2000.0, 2500.0, 2520.0],
            "SrO(l)": [1200.0, 1500.0, 1980.0, 2000.0, 2470.0, 2500.0],
            "ZrO2(l)": [1200.0, 1500.0, 2000.0, 2030.0, 2500.0, 2520.0],
        }[species]
        assert intervals == expected_intervals
        for start in intervals:
            row = pack.oxide_df.loc[[species]]
            row = row.loc[row["T_min"].astype(float) == start].iloc[0]
            fit_end = float(row["T_max"])
            in_interval = [T for T in nodes if start <= T <= fit_end]
            assert in_interval
            residuals = [
                abs(_lamor_gibbs(T, row) - _janaf_apparent_gibbs(table_id, T))
                for T in in_interval
            ]
            assert max(residuals) < 10.0
            provenance_row = recorded[(species, (int(start), int(fit_end)))]
            assert _fit_residual_metric(provenance_row, "max_residual_J_per_mol") < 10.0
            assert _fit_residual_metric(provenance_row, "max_residual_J_per_mol") == pytest.approx(
                max(residuals), abs=1e-5
            )


def test_nickel_cobalt_tsiv_liquid_fits_each_printed_node(packaged_gas_pack) -> None:
    """TSIV liquid rows reproduce their tabulated nodes within 10 J/mol."""
    from openimcc.gas import _lamor_gibbs

    pack = packaged_gas_pack
    cases = (
        ("NiO(l)", "Ni", "TSIV-2026", -239.700, 2228.0),
        ("CoO(l)", "Co", "TSIV-1334", -238.000, 2090.0),
    )
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    recorded = {
        (row["species_name"], tuple(row["T_range_K"])): row
        for row in provenance["rows"]
        if row["table"] == "condensate"
    }
    for species, _element, table_id, anchor_kj, melt_k in cases:
        source_path = (
            ROOT / "data-src/published-thermo"
            / f"tsiv-table-{table_id.split('-')[1]}.json"
        )
        source = json.loads(source_path.read_text(encoding="utf-8"))
        assert source["formation_enthalpy_298_kj_mol"]["value"] == anchor_kj
        assert source["fusion_temperature_K"]["value"] == melt_k
        source_rows = build_gas_tables._tsiv_liquid_source_rows(source)
        for interval_start, interval_end in ((1200.0, melt_k), (melt_k, 3000.0)):
            csv_row = pack.oxide_df.loc[[species]]
            csv_row = csv_row.loc[
                csv_row["T_min"].astype(float) == interval_start
            ].iloc[0]
            assert float(csv_row["T_max"]) == interval_end
            nodes = [
                row for temperature, row in source_rows.items()
                if interval_start <= temperature <= interval_end
            ]
            residuals = [
                    abs(
                        _lamor_gibbs(temperature, csv_row)
                        - (
                            1000.0 * source_row["formation_enthalpy"]
                            + 1000.0 * source_row["enthalpy_increment"]
                            - temperature * source_row["entropy"]
                        )
                    )
                    for temperature, source_row in (
                        (row["temperature"], row) for row in nodes
                    )
            ]
            assert residuals
            assert max(residuals) < 10.0
            item = recorded[(species, (interval_start, interval_end))]
            assert item["tier"] == 3
            assert _fit_residual_metric(item, "max_residual_J_per_mol") == pytest.approx(
                max(residuals), abs=1e-5
            )
            assert item["source_data"] is (interval_start == melt_k)
            band = _accuracy_band_value(item)
            source_phi = source["phi_uncertainty_j_mol_k"]
            phi_knots = sorted(
                (float(t), float(value)) for t, value in source_phi.items()
            )
            band_values = {
                float(t): float(value)
                for t, value in band["values_J_per_mol"].items()
            }
            expected_knots = sorted(
                {
                    interval_start,
                    interval_end,
                    *(
                        t for t in (1500.0, 1800.0, 2000.0, 2500.0, 3000.0)
                        if interval_start < t < interval_end
                    ),
                }
            )
            assert sorted(band_values) == expected_knots
            for temperature in expected_knots:
                lower = max(t for t, _ in phi_knots if t <= temperature)
                upper = min(t for t, _ in phi_knots if t >= temperature)
                low_sigma = dict(phi_knots)[lower]
                high_sigma = dict(phi_knots)[upper]
                fraction = (
                    0.0 if lower == upper
                    else (temperature - lower) / (upper - lower)
                )
                sigma = low_sigma + fraction * (high_sigma - low_sigma)
                fusion_band = 0.0
                if species == "NiO(l)" and interval_start < melt_k:
                    fusion = source["fusion_enthalpy_kj_mol"]
                    assert fusion["uncertainty"] == 5.0
                    fusion_band = (
                        float(fusion["uncertainty"])
                        * 1000.0
                        * (1.0 - temperature / melt_k)
                    )
                    assert "maximum" in band["kind"]
                elif species == "CoO(l)":
                    assert "no stated numeric uncertainty" in band["kind"]
                assert band_values[temperature] == pytest.approx(
                    max(temperature * sigma, fusion_band), abs=0.001
                )


def test_nickel_cobalt_janaf_298_k_anchors_are_pinned() -> None:
    expected_kj_mol = {
        "Ni-005": 430.115, "Ni-006": 1179.003, "Ni-007": 311.764,
        "Co-005": 426.676, "Co-006": 1191.597, "Co-007": 356.649,
    }
    for table_id, expected in expected_kj_mol.items():
        anchor = next(
            row for row in _record(table_id)["table"]["values"]
            if _value(row, "temperature") == 298.15
        )
        assert _value(anchor, "formation_enthalpy") == pytest.approx(expected)


def test_tsiv_298_15_k_summary_anchors_match_printed_rows() -> None:
    """Keep each stored TSIV H-H(0)/S anchor tied to its printed 298 K cells."""
    for source_path in sorted(PUBLISHED_DATA.glob("tsiv-table-*.json")):
        record = json.loads(source_path.read_text(encoding="utf-8"))
        anchors = {
            "enthalpy_298_minus_H0_kj_mol": record.get(
                "enthalpy_298_minus_H0_kj_mol"
            ),
            "entropy_298_j_mol_k": record.get("entropy_298_j_mol_k"),
        }
        anchors = {key: value for key, value in anchors.items() if value is not None}
        if not anchors:
            continue

        printed = record.get("printed_298_15K_anchor_cells")
        if printed is None:
            table_rows = record.get("nodes", record.get("crystal_nodes", []))
            row = next((values for values in table_rows if values[0] == 298.15), None)
            assert row is not None, f"{record['record_id']} lacks its printed 298.15 K row"
            printed = {}
            if "enthalpy_298_minus_H0_kj_mol" in anchors:
                printed["enthalpy_298_minus_H0_kj_mol"] = row[-1]
            if "entropy_298_j_mol_k" in anchors:
                printed["entropy_298_j_mol_k"] = row[2]

        assert printed.keys() >= anchors.keys(), record["record_id"]
        for key, value in anchors.items():
            assert value == pytest.approx(printed[key]), (
                f"{record['record_id']} {key} differs from its printed 298.15 K row"
            )


def test_ba_sr_zr_janaf_298_k_formation_anchors_are_pinned() -> None:
    expected_kj_mol = {
        "Ba-005": 179.075, "Ba-006": 688.126, "Ba-037": -123.846,
        "Ba-035": -491.627, "Sr-006": 164.000, "Sr-007": 719.666,
        "O-016": -13.389, "O-014": -517.292, "Zr-006": 610.027,
        "Zr-007": 1277.880, "O-028": 58.576, "O-055": -286.186,
        "O-053": -1023.155,
        "Ta-005": 781.990, "O-017": 192.464, "O-041": -200.832,
        "O-078": -1957.171,
    }
    for table_id, expected in expected_kj_mol.items():
        anchor = next(
            row for row in _record(table_id)["table"]["values"]
            if _value(row, "temperature") == 298.15
        )
        assert _value(anchor, "formation_enthalpy") == pytest.approx(expected)


def test_no_fitted_row_consumes_a_parse_ambiguous_source_row() -> None:
    consumed_ambiguous_rows = set()
    for table_id in (*GAS_TABLE_IDS.values(), *FITTED_CONDENSATE_TABLE_IDS.values()):
        rows = build_gas_tables._usable_rows(_record(table_id)["table"], table_id)
        consumed_ambiguous_rows.update(
            (table_id, row["temperature"])
            for row in rows
            if row["temperature"] in _ambiguous_temperatures(table_id)
        )
    assert consumed_ambiguous_rows == set()


def test_na_condensate_recovers_1500_thermal_cells_for_both_intervals() -> None:
    from openimcc.gas import _lamor_gibbs, _oxide_row_for_T

    source = _record("Na-013")
    assert source["table"]["index_entry"]["state"] == "l"
    ambiguous = _ambiguous_temperatures("Na-013")
    assert ambiguous == {1405.2, 1500.0}
    low = build_gas_tables._usable_rows(
        source["table"], "Na-013", fit_t_min=1000.0, fit_t_max=1500.0,
        minimum_rows=6,
    )
    high = build_gas_tables._usable_rows(
        source["table"], "Na-013", fit_t_min=1500.0, fit_t_max=3000.0,
        minimum_rows=16,
    )
    assert [row["temperature"] for row in low] == [
        1000.0, 1100.0, 1200.0, 1300.0, 1400.0, 1500.0
    ]
    assert [row["temperature"] for row in high] == list(
        np.arange(1500.0, 3000.1, 100.0)
    )
    recovered = low[-1]
    raw_1500_line = next(
        ambiguity["raw_line"]
        for ambiguity in source["table"]["parse_ambiguities"]
        if ambiguity["raw_line"].startswith("1500\t")
    )
    raw_1500_cells = raw_1500_line.split("\t")
    assert recovered["heat_capacity"] == float(raw_1500_cells[1])
    assert recovered["entropy"] == float(raw_1500_cells[2])
    assert recovered["enthalpy_increment"] == float(raw_1500_cells[4])
    assert {row["heat_capacity"] for row in low + high} == {
        recovered["heat_capacity"]
    }
    assert "formation_enthalpy" not in recovered
    assert "formation_gibbs_energy" not in recovered

    # With constant Cp, S(T2)=S(T1)+Cp*ln(T2/T1) and
    # Hinc(T2)=Hinc(T1)+Cp*(T2-T1)/1000. Continue from each adjacent node,
    # then compare apparent G in J/mol to the recovered source row.
    complete = _complete_rows("Na-013")
    reference_h = next(
        row["formation_enthalpy"] for row in complete
        if row["temperature"] == 298.15
    )
    node_1400 = next(row for row in complete if row["temperature"] == 1400.0)
    node_1600 = next(row for row in complete if row["temperature"] == 1600.0)
    expected_g = (
        reference_h + recovered["enthalpy_increment"]
    ) * 1000.0 - 1500.0 * recovered["entropy"]
    for neighbor in (node_1400, node_1600):
        delta_t = 1500.0 - neighbor["temperature"]
        continued_h = neighbor["enthalpy_increment"] + recovered["heat_capacity"] * delta_t / 1000.0
        continued_s = neighbor["entropy"] + recovered["heat_capacity"] * np.log(
            1500.0 / neighbor["temperature"]
        )
        continued_g = (reference_h + continued_h) * 1000.0 - 1500.0 * continued_s
        assert abs(continued_g - expected_g) < 1.0

    pack = load_gas_datapack(oxide_path=LEGACY_JANAF_CONDENSATE)
    na_rows = pack.oxide_df.loc[["Na2O(l)"]]
    low_row = na_rows.loc[na_rows["T_min"].astype(float) == 1000.0].iloc[0]
    high_row = na_rows.loc[na_rows["T_min"].astype(float) == 1500.0].iloc[0]
    selected = _oxide_row_for_T(pack.oxide_df, "Na2O(l)", 1500.0)
    assert float(selected["T_min"]) == 1500.0
    assert species_thermo("Na2O", "l", 1500.0, pack).G_J_mol == pytest.approx(
        expected_g, abs=10.0
    )
    low_g = _lamor_gibbs(1500.0, low_row)
    high_g = _lamor_gibbs(1500.0, high_row)
    assert abs(low_g - expected_g) < 10.0
    assert abs(high_g - expected_g) < 10.0
    assert abs(low_g - high_g) == pytest.approx(2.779451693408191, abs=1e-9)


def _janaf_apparent_gibbs(table_id: str, T: float) -> float:
    """G_app = dfH(298) + [H(T) - H(298)] - T*S(T), in J/mol, from JANAF cells."""
    rows = _complete_rows(table_id)
    reference = next(row for row in rows if row["temperature"] == 298.15)
    row = next((row for row in rows if row["temperature"] == T), None)
    if row is None:
        # Some printed source rows have parse-ambiguous formation columns but
        # complete thermal cells. Keep their printed H/S nodes on the species'
        # independently parsed 298 K formation anchor.
        recovered = build_gas_tables._recover_thermal_transition_rows(
            _record(table_id)["table"]
        )
        source = next(row for row in recovered if row["temperature"] == T)
        return (
            reference["formation_enthalpy"] + source["enthalpy_increment"]
        ) * 1000.0 - T * source["entropy"]
    return (
        reference["formation_enthalpy"] + row["enthalpy_increment"]
    ) * 1000.0 - T * row["entropy"]


def test_trace_source_comparisons_use_apparent_gibbs() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    comparisons = provenance["source_comparisons"]
    assert comparisons["temperatures_K"] == [1800, 2000, 2500, 3000]
    compared_species = {row["species_name"] for row in comparisons["rows"]}
    assert {
        "Mo(g)", "Mo+(g)", "Mo-(g)", "MoO(g)", "MoO2(g)", "MoO3(g)",
        "MoO3(l)", "W(g)", "W+(g)", "W-(g)", "WO(g)", "WO2(g)",
        "WO3(g)", "WO3(l)", "(WO3)2(g)", "(WO3)3(g)", "(WO3)4(g)",
        "Ba(g)", "Ba+(g)", "BaO(g)", "BaO(l)", "Sr(g)", "Sr+(g)",
        "SrO(g)", "SrO(l)", "Zr(g)", "Zr+(g)", "ZrO(g)",
        "ZrO2(g)", "ZrO2(l)", "Sc(g)", "Sc2O3(cr)", "Sc2O3(l)", "U(g)", "UO2(cr)",
        "La(g)", "Nd(g)", "Sm(g)", "Eu(g)", "Gd(g)",
        "Tb(g)", "Dy(g)", "Ho(g)", "Er(g)", "Tm(g)", "Yb(g)", "Lu(g)",
    } <= compared_species
    expected_pankratz = {
        "La(g)": {
            "table": "Lanthanum gas formation table, printed p. 213 (PDF p. 221)",
            "formation_enthalpy_298_kcal_mol": 103.000,
            "nodes": [[1800, 7.658, 55.660, 10.616], [2000, 7.648, 56.467, 12.146]],
        },
        "Nd(g)": {
            "table": "Neodymium gas formation table, printed p. 267 (PDF p. 275)",
            "formation_enthalpy_298_kcal_mol": 78.300,
            "nodes": [[1800, 7.391, 56.836, 10.132], [2000, 7.480, 57.619, 11.619]],
        },
        "Sm(g)": {
            "table": "Samarium gas formation table, printed p. 393 (PDF p. 401)",
            "formation_enthalpy_298_kcal_mol": 49.400,
            "nodes": [[1800, 6.490, 56.687, 10.691], [2000, 6.323, 57.362, 11.972]],
        },
        "Eu(g)": {
            "table": "Europium gas formation table, printed p. 142 (PDF p. 150)",
            "formation_enthalpy_298_kcal_mol": 41.900,
            "nodes": [[1800, 5.019, 54.034, 7.469], [2000, 5.095, 54.568, 8.479]],
        },
        "Gd(g)": {
            "table": "Gadolinium gas formation table, printed p. 166 (PDF p. 174)",
            "formation_enthalpy_298_kcal_mol": 95.000,
            "nodes": [[1800, 6.108, 57.517, 9.087], [2000, 6.337, 58.172, 10.331]],
        },
        "Tb(g)": {"table": "Terbium gas formation table, printed p. 410 (PDF p. 418)", "formation_enthalpy_298_kcal_mol": 92.900, "nodes": [[1800, 6.997, 59.501, 9.421], [2000, 7.123, 60.244, 10.833]]},
        "Dy(g)": {"table": "Dysprosium gas formation table, printed p. 135 (PDF p. 143)", "formation_enthalpy_298_kcal_mol": 69.400, "nodes": [[1800, 5.822, 56.031, 7.887], [2000, 5.982, 56.653, 9.068]]},
        "Ho(g)": {"table": "Holmium gas formation table, printed p. 194 (PDF p. 202)", "formation_enthalpy_298_kcal_mol": 71.900, "nodes": [[1800, 5.466, 55.783, 7.657], [2000, 5.616, 56.367, 8.765]]},
        "Er(g)": {"table": "Erbium gas formation table, printed p. 139 (PDF p. 147)", "formation_enthalpy_298_kcal_mol": 75.800, "nodes": [[1800, 6.351, 55.583, 7.918], [2000, 6.971, 56.283, 9.249]]},
        "Tm(g)": {"table": "Thulium gas formation table, printed p. 444 (PDF p. 452)", "formation_enthalpy_298_kcal_mol": 55.500, "nodes": [[1800, 5.047, 54.356, 7.480], [2000, 5.112, 54.891, 8.496]]},
        "Yb(g)": {"table": "Ytterbium gas formation table, printed p. 477 (PDF p. 485)", "formation_enthalpy_298_kcal_mol": 36.350, "nodes": [[1800, 4.969, 50.284, 7.461], [2000, 4.973, 50.807, 8.455]]},
        "Lu(g)": {"table": "Lutetium gas formation table, printed p. 222 (PDF p. 230)", "formation_enthalpy_298_kcal_mol": 102.200, "nodes": [[1800, 6.209, 54.473, 8.976], [2000, 6.150, 55.124, 10.211]]},
    }
    for comparison in comparisons["rows"]:
        if "janaf_298K_element_reference_table" in comparison:
            assert comparison["janaf_298K_element_reference_table"] == (
                comparison["janaf_table_id"]
            )
        if comparison["species_name"] == "La(g)":
            source = json.loads(
                (ROOT / comparison["pankratz_source_path"]).read_text(
                    encoding="utf-8"
                )
            )["tables"][comparison["pankratz_table_id"]]
            assert source["table"] == expected_pankratz["La(g)"]["table"]
            assert source["formation_enthalpy_298_kcal_mol"] == expected_pankratz[
                "La(g)"
            ]["formation_enthalpy_298_kcal_mol"]
            assert source["nodes"] == expected_pankratz["La(g)"]["nodes"]
            for value in comparison["values"]:
                temperature = int(value["T_K"])
                nodes = {int(row[0]): row for row in source["nodes"]}
                if temperature <= 2000:
                    node = nodes[temperature]
                    entropy, enthalpy = float(node[2]), float(node[3])
                else:
                    cp, entropy_2000, enthalpy_2000 = map(
                        float, nodes[2000][1:]
                    )
                    entropy = entropy_2000 + cp * math.log(temperature / 2000)
                    enthalpy = enthalpy_2000 + cp * (temperature - 2000) / 1000
                pank_g = (
                    float(source["formation_enthalpy_298_kcal_mol"]) + enthalpy
                ) * 4184 - temperature * entropy * 4.184
                assert value["pankratz_G_app_J_mol"] == pytest.approx(
                    pank_g, abs=0.001
                )
            continue
        if comparison["species_name"] in {
            "Nd(g)", "Sm(g)", "Eu(g)", "Gd(g)",
            "Tb(g)", "Dy(g)", "Ho(g)", "Er(g)", "Tm(g)", "Yb(g)", "Lu(g)",
        }:
            source = json.loads(
                (ROOT / comparison["pankratz_source_path"]).read_text(
                    encoding="utf-8"
                )
            )["tables"][comparison["pankratz_table_id"]]
            expected = expected_pankratz[comparison["species_name"]]
            assert source["table"] == expected["table"]
            assert source["formation_enthalpy_298_kcal_mol"] == expected[
                "formation_enthalpy_298_kcal_mol"
            ]
            assert source["nodes"] == expected["nodes"]
            printed_cp_by_temperature = {
                int(node[0]): float(node[1]) for node in expected["nodes"]
            }
            for node in source["nodes"]:
                assert float(node[1]) == printed_cp_by_temperature[int(node[0])]
            assert source["continuation"]["Cp_cal_mol_K"] == source["nodes"][-1][1]
            konings = json.loads(
                (
                    ROOT / "data-src/konings/"
                    / f"{comparison['species_name'][:2].lower()}.json"
                ).read_text(
                    encoding="utf-8"
                )
            )
            species = comparison["species_name"]
            for value in comparison["values"]:
                temperature = int(value["T_K"])
                node = next(
                    row for row in source["nodes"]
                    if row[0] == min(temperature, 2000)
                )
                if temperature > 2000:
                    cp, entropy, enthalpy = map(float, node[1:])
                    entropy += cp * math.log(temperature / 2000)
                    enthalpy += cp * (temperature - 2000) / 1000
                else:
                    _, _, entropy, enthalpy = map(float, node)
                pank_g = (
                    float(source["formation_enthalpy_298_kcal_mol"]) + enthalpy
                ) * 4184 - temperature * entropy * 4.184
                rows, formation = build_gas_tables._konings_source_rows(
                    konings, species, [temperature]
                )
                konings_g = (
                    formation * 1000
                    + rows[0]["enthalpy_increment"] * 1000
                    - temperature * rows[0]["entropy"]
                )
                assert value["pankratz_G_app_J_mol"] == pytest.approx(
                    pank_g, abs=0.001
                )
                assert value["konings_G_app_J_mol"] == pytest.approx(
                    konings_g, abs=0.001
                )
                assert value["konings_minus_pankratz_J_mol"] == pytest.approx(
                    konings_g - pank_g, abs=0.001
                )
            continue
        if comparison["species_name"] == "NiO(g)":
            nasa = _nasa_record(comparison["selected_nasa_record_id"])
            bulletin = json.loads(
                (PUBLISHED_DATA / "nio-bulletin-672.json").read_text(
                    encoding="utf-8"
                )
            )
            nasa_h298 = R_J_MOL_K * 298.15 * build_gas_tables._nasa7_properties(
                nasa, 298.15
            )["h_rt"]
            for value in comparison["values"]:
                temperature = float(value["T_K"])
                node = next(row for row in bulletin["nodes"] if row[0] == temperature)
                bulletin_g = (
                    float(bulletin["formation_enthalpy_298_kcal_mol"]) * 4184.0
                    + float(node[3]) * 4184.0
                    - temperature * float(node[2]) * 4.184
                )
                nasa_properties = build_gas_tables._nasa7_properties(
                    nasa, temperature
                )
                nasa_g = float(nasa["delta_f_H_298_15"]["value"]) + (
                    R_J_MOL_K * temperature * nasa_properties["h_rt"] - nasa_h298
                ) - temperature * R_J_MOL_K * nasa_properties["s_R"]
                assert value["bulletin_672_G_app_J_mol"] == pytest.approx(
                    bulletin_g, abs=0.001
                )
                assert value["nasa_G_app_J_mol"] == pytest.approx(
                    nasa_g, abs=0.001
                )
                assert value["nasa_minus_bulletin_672_J_mol"] == pytest.approx(
                    nasa_g - bulletin_g, abs=0.001
                )
            continue
        if comparison.get("janaf_table_id") == "Hf-006":
            pankratz_record = json.loads(
                (ROOT / comparison["pankratz_source_path"]).read_text(
                    encoding="utf-8"
                )
            )["tables"][comparison["pankratz_table_id"]]
            pankratz_nodes = {
                int(row[0]): row for row in pankratz_record["thermal_nodes"]
            }
            janaf_nodes = build_gas_tables._janaf_text_source_rows(
                JANAF_DATA, comparison["janaf_table_id"]
            )
            for value in comparison["values"]:
                temperature = int(value["T_K"])
                source = janaf_nodes[float(temperature)]
                janaf_g = (
                    janaf_nodes[298.15]["formation_enthalpy"]
                    + source["enthalpy_increment"]
                ) * 1000.0 - temperature * source["entropy"]
                assert value["janaf_G_app_J_mol"] == pytest.approx(
                    janaf_g, abs=0.001
                )
                if temperature == 3000:
                    assert value["pankratz_G_app_J_mol"] == pytest.approx(
                        -43497.881, abs=0.001
                    )
                    assert value["janaf_minus_pankratz_J_mol"] == pytest.approx(
                        -1264.119, abs=0.001
                    )
                    continue
                node = pankratz_nodes[temperature]
                pankratz_g = (
                    pankratz_record["formation_enthalpy_298_kcal_mol"]
                    + node[3]
                ) * 4184.0 - temperature * node[2] * 4.184
                assert value["pankratz_G_app_J_mol"] == pytest.approx(
                    pankratz_g, abs=0.001
                )
                assert value["janaf_minus_pankratz_J_mol"] == pytest.approx(
                    janaf_g - pankratz_g, abs=0.001
                )
            continue
        nasa = _nasa_record(comparison["nasa_record_id"])
        if "pankratz_table_id" in comparison:
            source_path = ROOT / comparison.get(
                "pankratz_source_path",
                "data-src/published-thermo/pankratz-bulletin-672.json",
            )
            source = json.loads(source_path.read_text(encoding="utf-8"))["tables"][
                comparison["pankratz_table_id"]
            ]
            for value in comparison["values"]:
                temperature = float(value["T_K"])
                node = next(row for row in source["nodes"] if row[0] == temperature)
                if len(node) == 2:
                    pankratz_g = (
                        float(source["formation_enthalpy_298_kcal_mol"]) * 4184.0
                        - temperature * float(node[1]) * 4.184
                    )
                else:
                    pankratz_g = (
                        float(source["formation_enthalpy_298_kcal_mol"]) * 4184.0
                        + float(node[3]) * 4184.0
                        - temperature * float(node[2]) * 4.184
                    )
                formation_h = float(nasa["delta_f_H_298_15"]["value"])
                card_h298 = (
                    R_J_MOL_K * 298.15
                    * build_gas_tables._nasa7_properties(nasa, 298.15)["h_rt"]
                )
                nasa_properties = build_gas_tables._nasa7_properties(nasa, temperature)
                if nasa.get("phase") in {"liquid", "L"}:
                    nasa_g = R_J_MOL_K * temperature * (
                        nasa_properties["h_rt"] - nasa_properties["s_R"]
                    )
                elif comparison["nasa_record_id"] == "NG-0074":
                    nasa_g = R_J_MOL_K * temperature * nasa_properties["h_rt"] - (
                        temperature * R_J_MOL_K * nasa_properties["s_R"]
                    )
                else:
                    nasa_h = formation_h + (
                        R_J_MOL_K * temperature * nasa_properties["h_rt"] - card_h298
                    )
                    nasa_g = nasa_h - temperature * R_J_MOL_K * nasa_properties["s_R"]
                assert value["pankratz_G_app_J_mol"] == pytest.approx(pankratz_g, abs=0.001)
                assert value["nasa_G_app_J_mol"] == pytest.approx(nasa_g, abs=0.001)
                assert value["nasa_minus_pankratz_J_mol"] == pytest.approx(
                    nasa_g - pankratz_g, abs=0.001
                )
            continue
        if (JANAF_DATA / f"{comparison['janaf_table_id']}.yaml").is_file():
            janaf_gibbs = lambda temperature: _janaf_apparent_gibbs(
                comparison["janaf_table_id"], temperature
            )
        else:
            janaf = build_gas_tables._janaf_text_source_rows(
                JANAF_DATA, comparison["janaf_table_id"]
            )
            formation_h_298 = janaf[298.15]["formation_enthalpy"]
            janaf_gibbs = lambda temperature: (
                formation_h_298
                + janaf[temperature]["enthalpy_increment"]
            ) * 1000.0 - temperature * janaf[temperature]["entropy"]
        formation_h = float(nasa["delta_f_H_298_15"]["value"])
        card_h298 = (
            R_J_MOL_K
            * 298.15
            * build_gas_tables._nasa7_properties(nasa, 298.15)["h_rt"]
        )
        for value in comparison["values"]:
            temperature = float(value["T_K"])
            janaf_g = janaf_gibbs(temperature)
            nasa_properties = build_gas_tables._nasa7_properties(
                nasa, temperature
            )
            card_g = R_J_MOL_K * temperature * (
                nasa_properties["h_rt"] - nasa_properties["s_R"]
            )
            if comparison["nasa_record_id"] in {
                "NG-1701", "NG-2013", "NG-1325", "NG-1917", "NG-2029"
            }:
                nasa_g = card_g
                header_g = formation_h + (
                    R_J_MOL_K * temperature * nasa_properties["h_rt"]
                    - card_h298
                ) - temperature * R_J_MOL_K * nasa_properties["s_R"]
                assert value["nasa_header_anchored_G_app_J_mol"] == pytest.approx(
                    header_g, abs=0.001
                )
                assert value["nasa_card_G_app_J_mol"] == pytest.approx(
                    card_g, abs=0.001
                )
                assert value["card_G_nasa_minus_janaf_J_mol"] == pytest.approx(
                    card_g - janaf_g, abs=0.001
                )
            else:
                nasa_h = formation_h + (
                    R_J_MOL_K * temperature * nasa_properties["h_rt"] - card_h298
                )
                nasa_g = nasa_h - temperature * R_J_MOL_K * nasa_properties["s_R"]
            assert value["janaf_G_app_J_mol"] == pytest.approx(
                janaf_g, abs=0.001
            )
            comparison_g = (
                value["nasa_header_anchored_G_app_J_mol"]
                if comparison["nasa_record_id"] in {
                    "NG-1701", "NG-2013", "NG-1325", "NG-1917", "NG-2029"
                }
                else value["nasa_G_app_J_mol"]
            )
            assert comparison_g == pytest.approx(
                nasa_g
                if comparison["nasa_record_id"] not in {
                    "NG-1701", "NG-2013", "NG-1325", "NG-1917", "NG-2029"
                }
                else header_g,
                abs=0.001,
            )
            assert value["nasa_minus_janaf_J_mol"] == pytest.approx(
                comparison_g - janaf_g, abs=0.001
            )


def test_sc2o3_source_disagreement_bands_recompute_from_published_nodes() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    comparison = next(
        row for row in provenance["source_comparisons"]["rows"]
        if row["species_name"] == "Sc2O3(l)"
    )
    differences = {
        int(row["T_K"]): abs(float(row["nasa_minus_pankratz_J_mol"]))
        for row in comparison["values"]
    }
    rows = [
        row for row in provenance["rows"]
        if row["table"] == "condensate"
        and row["species_name"] == "Sc2O3(l)"
        and (_accuracy_band_value(row) or {}).get("kind")
        == "measured_G_app_difference_from_Pankratz_Bulletin_672"
    ]
    assert len(rows) == 1
    for row in rows:
        values = _accuracy_band_value(row)["values_J_per_mol"]
        low, high = map(int, row["T_range_K"])
        assert set(map(int, values)) == {
            temperature for temperature in differences
            if low <= temperature <= high
        }
        for temperature, value in values.items():
            assert float(value) == pytest.approx(differences[int(temperature)], abs=0.001)

    liquid = _nasa_record("NG-1857")
    crystal = _nasa_record("NG-1856")
    melt = 2762.0
    nasa_fusion = R_J_MOL_K * melt * (
        build_gas_tables._nasa7_properties(liquid, melt)["h_rt"]
        - build_gas_tables._nasa7_properties(crystal, melt)["h_rt"]
    )
    source = json.loads(
        (PUBLISHED_DATA / "pankratz-sc-u-comparison.json").read_text(encoding="utf-8")
    )["tables"]["P672-Sc2O3-l"]
    pankratz_fusion_kcal = float(
        re.search(r"fusion enthalpy ([0-9.]+) kcal/mol", source["source_note"])[1]
    )
    fusion = rows[0]["fusion_enthalpy_comparison"]
    assert fusion["temperature_K"] == melt
    assert fusion["nasa_card_pair_J_per_mol"] == pytest.approx(nasa_fusion, abs=0.5)
    assert fusion["pankratz_Bulletin_672_kcal_per_mol"] == pankratz_fusion_kcal
    assert fusion["pankratz_minus_nasa_J_per_mol"] == pytest.approx(
        pankratz_fusion_kcal * 4184.0 - nasa_fusion, abs=0.5
    )


def test_u_g_source_disagreement_band_recomputes_from_vendored_records() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    comparison = next(
        row for row in provenance["source_comparisons"]["rows"]
        if row["species_name"] == "U(g)"
    )
    source = json.loads(
        (PUBLISHED_DATA / "pankratz-sc-u-comparison.json").read_text(encoding="utf-8")
    )["tables"]["P672-U-g"]
    nasa = _nasa_record("NG-1206")
    nasa_h298 = R_J_MOL_K * 298.15 * build_gas_tables._nasa7_properties(
        nasa, 298.15
    )["h_rt"]
    band_rows = [
        row for row in provenance["rows"]
        if row["table"] == "gas" and row["species_name"] == "U(g)"
        and _accuracy_band_value(row) is not None
    ]
    assert len(band_rows) == 1
    band = _accuracy_band_value(band_rows[0])
    assert band["kind"] == "measured_G_app_difference_from_Pankratz_Bulletin_672"
    comparison_values = {int(row["T_K"]): row for row in comparison["values"]}
    recorded_band = {int(key): float(value) for key, value in band["values_J_per_mol"].items()}
    assert recorded_band.keys() == comparison_values.keys()
    for temperature, value in recorded_band.items():
        node = next(row for row in source["nodes"] if row[0] == temperature)
        pankratz_g = (
            float(source["formation_enthalpy_298_kcal_mol"]) * 4184.0
            - temperature * float(node[1]) * 4.184
        )
        properties = build_gas_tables._nasa7_properties(nasa, temperature)
        nasa_g = (
            float(nasa["delta_f_H_298_15"]["value"])
            + R_J_MOL_K * temperature * properties["h_rt"]
            - nasa_h298
            - R_J_MOL_K * temperature * properties["s_R"]
        )
        assert value == pytest.approx(abs(nasa_g - pankratz_g), abs=0.001)
        assert comparison_values[temperature]["nasa_minus_pankratz_J_mol"] == pytest.approx(
            nasa_g - pankratz_g, abs=0.001
        )


def test_sc2o3_liquid_crystal_comparison_recomputes_from_nasa_phase_cards() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    liquid = _nasa_record("NG-1857")
    crystal = _nasa_record("NG-1856")
    rows = [
        row for row in provenance["rows"]
        if row["table"] == "condensate"
        and row["species_name"] == "Sc2O3(l)"
        and row.get("extrapolation") is True
    ]
    assert len(rows) == 7
    comparisons = [
        row["liquid_crystal_G_comparison"]
        for row in rows
        if "liquid_crystal_G_comparison" in row
    ]
    # The 1200 K continuation was split, so the card comparison is copied onto
    # both pieces of that interval. Both copies are the same card difference.
    assert len(comparisons) == 2
    assert comparisons[0] == comparisons[1]
    comparison = comparisons[0]
    assert comparison["label"].startswith("COMPARISON")
    values = comparison["absolute_difference_J_per_mol"]
    assert set(map(int, values)) == {1200, 1500, 2000, 2500, 2762}
    for temperature, value in values.items():
        temperature = int(temperature)
        liquid_properties = build_gas_tables._nasa7_properties(liquid, temperature)
        crystal_properties = build_gas_tables._nasa7_properties(crystal, temperature)
        difference = abs(
            R_J_MOL_K * temperature
            * (
                liquid_properties["h_rt"] - liquid_properties["s_R"]
                - crystal_properties["h_rt"] + crystal_properties["s_R"]
            )
        )
        assert float(value) == pytest.approx(difference, abs=0.001)


def test_nio_gas_uncertainty_band_recomputes_from_bulletin_and_nasa() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    bulletin = json.loads(
        (PUBLISHED_DATA / "nio-bulletin-672.json").read_text(encoding="utf-8")
    )
    nasa = _nasa_record("NG-0926")
    nasa_h298 = R_J_MOL_K * 298.15 * build_gas_tables._nasa7_properties(
        nasa, 298.15
    )["h_rt"]
    records = {
        row["T_interval"]: row
        for row in provenance["rows"]
        if row["table"] == "gas" and row["species_name"] == "NiO(g)"
    }
    for interval, temperatures in {
        1: (1500, 1800, 2000, 2500, 3000),
        2: (1200, 1300, 1400, 1500),
    }.items():
        band = _accuracy_band_value(records[interval])["values_J_per_mol"]
        assert tuple(map(int, band)) == temperatures
        for temperature in temperatures:
            comparison_temperature = min(temperature, 2000)
            node = next(
                row for row in bulletin["nodes"]
                if row[0] == comparison_temperature
            )
            bulletin_g = (
                float(bulletin["formation_enthalpy_298_kcal_mol"]) * 4184.0
                + float(node[3]) * 4184.0
                - comparison_temperature * float(node[2]) * 4.184
            )
            nasa_properties = build_gas_tables._nasa7_properties(
                nasa, comparison_temperature
            )
            nasa_g = float(nasa["delta_f_H_298_15"]["value"]) + (
                R_J_MOL_K * comparison_temperature * nasa_properties["h_rt"]
                - nasa_h298
            ) - comparison_temperature * R_J_MOL_K * nasa_properties["s_R"]
            gap = abs(nasa_g - bulletin_g)
            assert band[temperature] == pytest.approx(gap, abs=0.001)


def test_ni_co_mixed_source_parent_bands_recompute_from_compilations() -> None:
    """The disclosure bands follow the independent gas compilation values.

    Premise: the same TSIV liquid parent appears on both sides of each source
    comparison and cancels, leaving the selected gas G_app minus its TSIV
    counterpart. JANAF/NASA use 1 bar; TSIV uses 1 atm, with no conversion in
    these stored bands because the runtime source values retain those printed
    conventions. Algebra: G_app = dfH298 + (H(T)-H(298.15))-T*S(T). The TSIV
    Phi equation is checked against each printed knot; its tabulated H/S nodes
    supply G_app. Unit check: all gaps are J/mol. Sanity: the 2000 K gaps are
    about 5.9, 9.5, and 2.5 kJ/mol for Ni, NiO, and Co respectively.
    """
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    gas_rows = [
        row for row in provenance["rows"]
        if row["table"] == "gas" and row["species_name"] in {
            "Ni(g)", "NiO(g)", "Co(g)"
        }
    ]
    source_rows = {
        "Ni(g)": ("tsiv-table-2023.json", "janaf", "Ni-005"),
        "Co(g)": ("tsiv-table-1332.json", "janaf", "Co-005"),
        "NiO(g)": ("tsiv-table-2027.json", "nasa", "NG-0926"),
    }
    knots = (1200, 1500, 1800, 2000, 2500, 3000)
    published_provenance = yaml.safe_load(
        (PUBLISHED_DATA / "PROVENANCE.yaml").read_text(encoding="utf-8")
    )

    for species, (tsiv_filename, selected_kind, selected_id) in source_rows.items():
        tsiv_path = PUBLISHED_DATA / tsiv_filename
        tsiv = json.loads(tsiv_path.read_text(encoding="utf-8"))
        source_metadata = next(
            item for item in published_provenance["records"]
            if item["record_id"] == tsiv["record_id"]
        )
        assert source_metadata["path"] == f"data-src/published-thermo/{tsiv_filename}"
        assert source_metadata["source_sha256"] == hashlib.sha256(
            tsiv_path.read_bytes()
        ).hexdigest()
        tsiv_nodes = {float(row[0]): row for row in tsiv["nodes"]}
        h298_h0 = float(tsiv_nodes[298.15][4])

        def tsiv_g(temperature: float) -> float:
            node = tsiv_nodes[float(temperature)]
            # TSIV tabulates H-H(0); subtract its 298 K value to get H-H(298).
            return (
                float(tsiv["formation_enthalpy_298_kj_mol"]["value"])
                + float(node[4]) - h298_h0
            ) * 1000.0 - temperature * float(node[3])

        def tsiv_phi(temperature: float) -> float:
            function = next(
                item for item in tsiv["phi_functions"]
                if float(item["T_range_K"][0]) <= temperature
                <= float(item["T_range_K"][1])
            )
            c = list(map(float, function["coefficients"]))
            x = temperature * 1.0e-4
            return (
                c[0] + c[1] * math.log(x) + c[2] / x**2 + c[3] / x
                + c[4] * x + c[5] * x**2 + c[6] * x**3
            )

        if selected_kind == "janaf":
            selected_g = lambda temperature: _janaf_apparent_gibbs(
                selected_id, temperature
            )
        else:
            card = _nasa_record(selected_id)
            card_h298 = R_J_MOL_K * 298.15 * build_gas_tables._nasa7_properties(
                card, 298.15
            )["h_rt"]

            def selected_g(temperature: float) -> float:
                properties = build_gas_tables._nasa7_properties(card, temperature)
                return float(card["delta_f_H_298_15"]["value"]) + (
                    R_J_MOL_K * temperature * properties["h_rt"] - card_h298
                ) - temperature * R_J_MOL_K * properties["s_R"]

        rows = [row for row in gas_rows if row["species_name"] == species]
        assert len(rows) == 2
        for row in rows:
            low, high = map(float, row["T_range_K"])
            row_knots = tuple(t for t in knots if low <= t <= high)
            bands = _accuracy_band_values(row)
            band = next(
                item for item in bands
                if item.get("kind") == "mixed_source_parent_scale_inconsistency"
            )
            assert band["comparison_record"] == tsiv["record_id"]
            assert set(map(int, band["values_J_per_mol"])) == set(row_knots)
            assert "1 bar" in band["standard_state_note"]
            assert "1 atm" in band["standard_state_note"]
            for temperature in row_knots:
                # Phi fits are printed to limited precision; the source table
                # H/S nodes remain the values used in the Gibbs comparison.
                assert tsiv_phi(temperature) == pytest.approx(
                    float(tsiv_nodes[float(temperature)][2]), abs=0.01
                )
                gap = abs(selected_g(temperature) - tsiv_g(temperature))
                assert band["values_J_per_mol"][temperature] == pytest.approx(
                    gap, abs=0.001
                )


def test_na_k_gas_anchor_and_parent_scale_bands_recompute() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    gas_rows = [
        row for row in provenance["rows"]
        if row["table"] == "gas" and row["species_name"] in {"Na2O(g)", "K2O(g)"}
    ]
    lh84 = yaml.safe_load((LH84_DATA / "lh84.yaml").read_text(encoding="utf-8"))
    lh84_rows = {row["species_name"]: row for row in lh84["rows"]}
    temperatures = (1500, 1800, 2000, 2500, 3000)

    na_janaf = _record("Na-013")
    na_source_nodes = _complete_rows("Na-013")
    na_reference = next(row for row in na_source_nodes if row["temperature"] == 298.15)
    na_thermal_nodes = build_gas_tables._recover_thermal_transition_rows(
        na_janaf["table"]
    )

    def janaf_na_g(temperature: float) -> float:
        row = next(
            (row for row in na_source_nodes if row["temperature"] == temperature),
            None,
        )
        if row is None:
            row = next(
                row for row in na_thermal_nodes if row["temperature"] == temperature
            )
        return (
            na_reference["formation_enthalpy"] + row["enthalpy_increment"]
        ) * 1000.0 - temperature * row["entropy"]

    def nasa_card_g(record_id: str, temperature: float) -> float:
        card = _nasa_record(record_id)
        properties = build_gas_tables._nasa7_properties(card, temperature)
        card_h298 = R_J_MOL_K * 298.15 * build_gas_tables._nasa7_properties(
            card, 298.15
        )["h_rt"]
        return float(card["delta_f_H_298_15"]["value"]) + (
            R_J_MOL_K * temperature * properties["h_rt"] - card_h298
        ) - temperature * R_J_MOL_K * properties["s_R"]

    def lh84_anchored_card_g(species: str, record_id: str, temperature: float) -> float:
        card = _nasa_record(record_id)
        anchor = lh84_rows[species]
        at_temperature = build_gas_tables._nasa7_properties(card, temperature)
        at_298 = build_gas_tables._nasa7_properties(card, 298.15)
        h_increment = R_J_MOL_K * (
            temperature * at_temperature["h_rt"] - 298.15 * at_298["h_rt"]
        )
        entropy = R_J_MOL_K * (
            anchor["S_over_R"]["value"]
            + at_temperature["s_R"] - at_298["s_R"]
            + math.log(1.01325)
        )
        return (
            R_J_MOL_K * 1000.0 * anchor["dfH_over_R_kK"]["value"]
            + h_increment - temperature * entropy
        )

    expected = {
        "Na2O(g)": {
            "card_G_parent_scale_inconsistency": lambda temperature: abs(
                nasa_card_g("NG-0905", temperature)
                - lh84_anchored_card_g("Na2O(g)", "NG-0905", temperature)
            ),
        },
        "K2O(g)": {
            "card_G_parent_scale_inconsistency": lambda temperature: abs(
                nasa_card_g("NG-0760", temperature)
                - lh84_anchored_card_g("K2O(g)", "NG-0760", temperature)
            ),
        },
    }
    assert len(gas_rows) == 4
    assert {row["species_name"] for row in gas_rows} == set(expected)
    seen = set()
    for row in gas_rows:
        species = row["species_name"]
        interval = tuple(map(int, row["T_range_K"]))
        band_types = expected[species]
        bands = _accuracy_band_values(row)
        row_knots = tuple(t for t in temperatures if interval[0] <= t <= interval[1])
        for band_type, calculate in band_types.items():
            band = next(item for item in bands if item.get("basis") == band_type)
            assert set(map(int, band["values_J_per_mol"])) == set(row_knots)
            for temperature in row_knots:
                assert band["values_J_per_mol"][temperature] == pytest.approx(
                    calculate(temperature), abs=0.001
                )
                seen.add((species, band_type, temperature))
    assert len(seen) == 10


def test_compilation_controlled_vocabulary_census() -> None:
    assert len(_COMPILATION_CLASS_BY_SOURCE_FILE) == 378
    assert len(_COMPILATION_CLASS_BY_MISSING_SOURCE_IDENTITY) == 3
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    rows = provenance["rows"]
    v2_source_rows = [
        row for row in rows if row.get("source_path") in _GAS_PACK_V2_SOURCE_PATHS
    ]
    legacy_rows = [row for row in rows if row not in v2_source_rows]
    source_files = {
        Path(row["source_path"]).name.casefold()
        for row in legacy_rows
        if row.get("source_path")
    }
    assert source_files == set(_COMPILATION_CLASS_BY_SOURCE_FILE)
    assert len(v2_source_rows) == 515
    assert all(_compilation(row) == "JANAF" for row in v2_source_rows)
    missing_source_identities = {
        (
            str(row.get("authority") or "").casefold(),
            str(row.get("table_id") or "").casefold(),
            str(row.get("source_table_id") or "").casefold(),
        )
        for row in legacy_rows
        if not row.get("source_path")
    }
    assert missing_source_identities == set(
        _COMPILATION_CLASS_BY_MISSING_SOURCE_IDENTITY
    )
    for source_file, expected in _COMPILATION_CLASS_BY_SOURCE_FILE.items():
        assert _compilation({"source_path": f"data-src/any/{source_file}"}) == expected
    for identity, expected in _COMPILATION_CLASS_BY_MISSING_SOURCE_IDENTITY.items():
        authority, table_id, source_table_id = identity
        assert _compilation(
            {
                "authority": authority,
                "table_id": table_id,
                "source_table_id": source_table_id,
            }
        ) == expected
    assert Counter(_compilation(row) for row in legacy_rows) == {
        "JANAF": 480,
        "NASA": 147,
        "Pankratz": 112,
        "Konings": 120,
        "TSIV": 16,
        "other": 79,
    }
    assert _compilation({"source": {"note": "incidental janaf marker"}}) == "other"
    assert _compilation({"source_path": "data-src/unknown/nonjanaf.json"}) == "other"


def test_mixed_compilation_pairs_have_disclosure_or_named_exception(
    packaged_gas_pack,
) -> None:
    """Every channel pair is sourced from provenance and has an explicit outcome."""
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    gas_rows = [row for row in provenance["rows"] if row["table"] == "gas"]
    parent_rows = [
        row for row in provenance["rows"] if row["table"] == "condensate"
    ]
    oxygen_rows = [
        row for row in gas_rows if row["species_name"] == "O2(g)"
    ]

    known_unbanded_mixed_source_channels = {
        **dict.fromkeys(
            ("Sc", "ScO", "ScO2", "U", "UO", "UO3"),
            "NASA gas and parent agree to fit precision; NASA O2 is not vendored, so its thermal difference is unmeasured.",
        ),
        **dict.fromkeys(
            ("Bi", "Bi2", "BiO", "Te", "Te2", "Se", "Se2", "SeO",
             "As", "As2", "As4", "Sb", "Sb2", "Sb4", "Ag"),
            "The residual is the 1 atm versus 1 bar standard-state shift only.",
        ),
        "SbO": "The selected Kelley/NBS/Sohn route is anchored on liquid Sb and is separately compared with the NUREG SbO route; the available Sb2O3(l) parent is a tier-3 liquid-from-solid construction, so no same-compilation parent Gibbs route exists for a separate parent-scale band.",
        "Ga": "JANAF Ga(g) versus the NASA parent changes log10 K by at most 0.0023 dex.",
        "PbO2": "The all-NASA comparison changes log10 K by at most 0.0010 dex.",
        "NaI": "NASA Glenn NG-0893 is the only selected NaI gas record; it pairs with JANAF Na2O(l), I2(g), and O2(g) (all 1 bar), and no JANAF NaI product exists for a computed comparison band.",
        "(NaI)2": "NASA Glenn NG-0904 is the only selected (NaI)2 gas record; it pairs with JANAF Na2O(l), I2(g), and O2(g) (all 1 bar), and no JANAF (NaI)2 product exists for a computed comparison band.",
        **dict.fromkeys(
            ("RbO", "GaO", "Ga2O", "Ge", "GeO", "In", "InO", "In2O",
             "Sn", "SnO2"),
            "NASA gas and parent agree to fit precision; NASA O2 is not vendored, so its thermal difference is unmeasured.",
        ),
        **dict.fromkeys(
            ("Be", "Be2O", "Be2"),
            "NASA Glenn supplies both the gas and BeO liquid parent; only the shared elemental O2 reference is JANAF, and NASA O2 is not vendored.",
        ),
        "Tl": "Pankratz Bulletin 672 supplies both the Tl gas and Tl2O liquid parent; only the shared elemental O2 reference is JANAF.",
        **dict.fromkeys(
            ("Mn", "Rb", "Cs", "CsO", "Cs2O", "Zn", "Cd"),
            "No single-compilation table is vendored for the gas and runtime parent.",
        ),
        "Th": "Pankratz supplies both the selected Th gas and ThO2 crystal; JANAF O2 remains the shared gas reference.",
        "ThO": "Pankratz supplies both the selected ThO gas and ThO2 crystal; JANAF O2 remains the shared gas reference.",
        "La": "Konings supplies both the selected La gas and La2O3 liquid; JANAF O2 remains the shared gas reference.",
        "LaO": "Konings supplies both the selected LaO gas and La2O3 liquid; JANAF O2 remains the shared gas reference.",
        "Y": "Pankratz supplies both the selected Y gas and Y2O3 crystal used by the required liquid_from_solid parent construction; JANAF O2 remains the shared gas reference.",
        "YO": "Pedley and Marshall supplies YO(g); Y2O3(l) is the required tier-4 liquid_from_solid construction from Pankratz crystal data. No same-family Y2O3 parent function exists to compute a compilation-pair band; the family mismatch and the parent's uncertainty band are documented in channel provenance.",
        "Ce": "Konings supplies both the selected Ce gas and Ce2O3 liquid; JANAF O2 remains the shared gas reference.",
        "CeO": "Konings supplies both the selected CeO gas and Ce2O3 liquid; JANAF O2 remains the shared gas reference.",
        "Pr": "Konings supplies both the selected Pr gas and Pr2O3 liquid; JANAF O2 remains the shared gas reference.",
        "PrO": "Konings supplies both the selected PrO gas and Pr2O3 liquid; JANAF O2 remains the shared gas reference.",
        "Nd": "Konings supplies both the selected Nd gas and Nd2O3 liquid; JANAF O2 remains the shared gas reference.",
        "NdO": "Konings supplies both the selected NdO gas and Nd2O3 liquid; JANAF O2 remains the shared gas reference.",
        "Sm": "Konings supplies both the selected Sm gas and Sm2O3 liquid; JANAF O2 remains the shared gas reference.",
        "SmO": "Konings supplies both the selected SmO gas and Sm2O3 liquid; JANAF O2 remains the shared gas reference.",
        "Eu": "Konings supplies both the selected Eu gas and Eu2O3 liquid; JANAF O2 remains the shared gas reference.",
        "EuO": "Konings supplies both the selected EuO gas and Eu2O3 liquid; JANAF O2 remains the shared gas reference.",
        "Gd": "Konings supplies both the selected Gd gas and Gd2O3 liquid; JANAF O2 remains the shared gas reference.",
        "GdO": "Konings supplies both the selected GdO gas and Gd2O3 liquid; JANAF O2 remains the shared gas reference.",
        **{
            species: f"Konings supplies both the selected {species} gas and {species[:2]}2O3 liquid; JANAF O2 remains the shared gas reference."
            for species in ("Tb", "TbO", "Dy", "DyO", "Ho", "HoO", "Er", "ErO", "Tm", "TmO", "Yb", "YbO", "Lu", "LuO")
        },
    }

    nasa_row = {
        "source_path": "data-src/nasa-glenn/NG-0905.json",
        "authority": "nasa_glenn_fitted",
        "table_id": "NG-0905",
    }
    assert _compilation(nasa_row) == "NASA"
    assert _compilation({**nasa_row, "source": {"note": "nonjanaf"}}) == "NASA"
    assert _compilation({"source_path": "data-src/unknown/nonjanaf.json"}) == "other"

    unbanded_mixed = set()
    import openimcc.gas as gas_module

    for species, (parent, _n_gas, n_o2) in _SF04_REACTIONS.items():
        if not parent:
            continue
        rows = [row for row in gas_rows if row["species_name"] == f"{species}(g)"]
        side_reactant = gas_module._SIDE_REACTION_OXIDES.get(species)
        parent_name = side_reactant[0] if side_reactant else parent
        parents = [
            row for row in parent_rows
            if row["species_name"] == f"{parent_name}(l)"
        ]
        if not rows or not parents:
            continue
        parent_compilations = {_compilation(row) for row in parents}
        gas_compilations = {_compilation(row) for row in rows}
        pair_compilations = gas_compilations | parent_compilations
        if n_o2 and oxygen_rows:
            pair_compilations |= {_compilation(row) for row in oxygen_rows}
        if side_reactant:
            parent_gas = f"{parent}(g)"
            parent_gas_rows = [
                row for row in gas_rows if row["species_name"] == parent_gas
            ]
            pair_compilations |= {_compilation(row) for row in parent_gas_rows}
        if len(pair_compilations) <= 1:
            continue
        disclosed = all(
            any(
                band.get("kind") == "mixed_source_parent_scale_inconsistency"
                for band in _accuracy_band_values(row)
            )
            for row in rows
        )
        if not disclosed:
            unbanded_mixed.add(species)

    assert unbanded_mixed == set(known_unbanded_mixed_source_channels)
    assert all(known_unbanded_mixed_source_channels.values())

    known_unbanded_mixed_ionization_pairs = {
        "Th": "Pankratz Th(g) and Burcat Th+(g) are deliberately combined for the audited ionization pair; Burcat's own Th(g) anchor sits 4.8 kJ/mol above Pankratz's, and that gap is pinned in the Th+ Saha cause test.",
    }
    assert set(known_unbanded_mixed_ionization_pairs) == {"Th"}
    assert all(known_unbanded_mixed_ionization_pairs.values())


    selected_gas = packaged_gas_pack.gas_df
    assert set(np.atleast_1d(selected_gas.loc["Th(g)", "Ref"])) == {
        "P672-Th-g", "P672-Th-g-CP-EXT-2500"
    }
    assert set(np.atleast_1d(selected_gas.loc["Th+(g)", "Ref"])) == {
        "Burcat-Th-plus"
    }


def test_yttrium_source_anchors_and_dissociation_closure() -> None:
    published_dir = ROOT / "data-src" / "published-thermo"
    yttrium = build_gas_tables._published_table_record(
        published_dir, "P672-Y-g"
    )
    oxide = build_gas_tables._published_table_record(
        published_dir, "P672-Y2O3-c"
    )
    monoxide = build_gas_tables._published_table_record(
        published_dir, "PM83-YO"
    )

    assert yttrium["formation_enthalpy_298_kcal_mol"] == pytest.approx(100.700)
    assert oxide["formation_enthalpy_298_kcal_mol"] == pytest.approx(-455.380)
    assert oxide["source_limit_K"] == pytest.approx(2000.0)
    assert "alpha-beta transition" in oxide["source_note"]
    y2o3_inputs = json.loads(
        (ROOT / "data-src" / "liquid-from-solid-inputs.json").read_text(
            encoding="utf-8"
        )
    )["rows"]["Y2O3"]["inputs"]
    assert y2o3_inputs["fusion_entropy"]["value"] * y2o3_inputs[
        "fusion_temperature"
    ]["value"] == pytest.approx(119000.0, abs=0.001)
    assert y2o3_inputs["fusion_entropy"]["spread"] == pytest.approx(
        10000.0 / y2o3_inputs["fusion_temperature"]["value"]
    )
    assert monoxide["formation_enthalpy_298_kcal_mol"] == pytest.approx(-11.0)
    assert monoxide["formation_enthalpy_unc_kcal_mol"] == pytest.approx(2.5)
    assert monoxide["nodes"][0][1] * 4.184 == pytest.approx(29.0)
    assert monoxide["nodes"][1][1] == pytest.approx(
        (monoxide["nodes"][2][3] - monoxide["nodes"][1][3]) * 10.0,
        abs=1.0e-8,
    )
    assert "separate reference-node input" in monoxide["thermal_method"]
    assert "not attributed to the Table 11 finite difference" in monoxide[
        "thermal_method"
    ]

    # PM83 Table 5's D0(YO) closes its elemental formation anchor
    # against the Pankratz Y(g) anchor and JANAF O(g), O-002.
    closure_kj_mol = 100.700 * 4.184 + 249.18 - 715.0
    assert closure_kj_mol == pytest.approx(-46.0, abs=10.0)


def test_mixed_source_cluster_bands_recompute_from_parent_scales() -> None:
    """Cluster bands follow the runtime liquid parent at every row knot."""
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    comparisons = {
        row["species_name"]: row
        for row in provenance["source_comparisons"]["rows"]
    }
    gas_rows = [
        row for row in provenance["rows"]
        if row["table"] == "gas"
        and row["species_name"].startswith("(")
        and (_accuracy_band_value(row) or {}).get("kind")
        == "mixed_source_parent_scale_inconsistency"
    ]
    runtime_parents = pd.read_csv(GAS_DATA / "condensate.csv").set_index(
        "species_name", drop=False
    )
    knots = (1200, 1500, 1800, 2000, 2500, 3000)
    cluster_pattern = re.compile(r"^\((MoO3|WO3)\)([2-5])\(g\)$")
    gas_rows = [row for row in gas_rows if cluster_pattern.fullmatch(row["species_name"])]
    assert len(gas_rows) == 10
    assert {row["species_name"] for row in gas_rows} == {
        "(MoO3)2(g)", "(MoO3)3(g)", "(MoO3)4(g)", "(MoO3)5(g)",
        "(WO3)5(g)",
    }
    seen = set()
    for row in gas_rows:
        match = cluster_pattern.fullmatch(row["species_name"])
        assert match is not None
        parent_formula, number = match.groups()
        parent = f"{parent_formula}(l)"
        n = int(number)
        identity = (row["species_name"], row["T_interval"])
        assert identity not in seen
        seen.add(identity)
        comparison = comparisons[parent]
        card = _nasa_record(comparison["nasa_record_id"])
        card_low = float(card["intervals"][0]["T_min_K"]["value"])
        card_high = float(card["intervals"][-1]["T_max_K"]["value"])
        row_low, row_high = map(float, row["T_range_K"])
        row_knots = {t for t in knots if row_low <= t <= row_high}
        undefined = {t for t in row_knots if not card_low <= t <= card_high}
        expected_knots = row_knots - undefined
        band = _accuracy_band_value(row)
        assert band["basis"] == "card_G_parent_scale_inconsistency"
        assert band["per_formula"] == "cluster formula"
        assert band["factor_from_parent_formula"] == n
        assert set(map(int, band["values_J_per_mol"])) == expected_knots
        assert set(band.get("undefined_temperatures_K", [])) == undefined
        if row["species_name"] == "(WO3)5(g)" and row["T_interval"] == 1:
            assert band["pressure_shift_at_2000_K"] == "+1.34 dex"
        if undefined:
            assert "no card extrapolation is used" in band["undefined_reason"]
        for temperature in expected_knots:
            props = build_gas_tables._nasa7_properties(card, temperature)
            nasa_card_g = R_J_MOL_K * temperature * (
                props["h_rt"] - props["s_R"]
            )
            parent_row = _nearest_interval_row(
                runtime_parents, parent, temperature, allow_extrapolation=True
            )
            runtime_parent_g = _lamor_gibbs(temperature, parent_row)
            expected = n * abs(nasa_card_g - runtime_parent_g)
            assert band["values_J_per_mol"][temperature] == pytest.approx(
                expected, abs=0.002
            )
    assert len(seen) == 10


def _janaf_log10_kf(table_id: str, temperature: float) -> float:
    text_path = JANAF_DATA / f"{table_id}.txt"
    if text_path.is_file():
        for line in text_path.read_text(encoding="utf-8").splitlines()[2:]:
            columns = line.split("\t")
            if columns and float(columns[0]) == temperature:
                assert len(columns) >= 8 and columns[7].strip()
                return float(columns[7])
        raise AssertionError(f"{table_id} has no log Kf at {temperature} K")
    for row in _record(table_id)["table"]["values"]:
        if float(row["temperature"]["value"]) == temperature:
            value = row["log10_formation_equilibrium_constant"]["value"]
            assert value is not None
            return float(value)
    raise AssertionError(f"{table_id} has no JANAF row at {temperature} K")


def _janaf_log10_kf_nodes(table_id: str) -> set[float]:
    text_path = JANAF_DATA / f"{table_id}.txt"
    if text_path.is_file():
        nodes = set()
        for line in text_path.read_text(encoding="utf-8").splitlines()[2:]:
            columns = line.split("\t")
            if len(columns) >= 8 and columns[7].strip():
                nodes.add(float(columns[0]))
        return nodes
    return {
        float(row["temperature"]["value"])
        for row in _record(table_id)["table"]["values"]
        if row.get("log10_formation_equilibrium_constant", {}).get("value")
        is not None
    }


def test_fitted_ion_equilibria_match_janaf_log_kf_nodes(packaged_gas_pack) -> None:
    pack = packaged_gas_pack
    ion_table_ids = {
        species.removesuffix("(g)"): table_id
        for species, table_id, *_ in (
            *build_gas_tables.ION_GAS_TEXT_SOURCES,
            *build_gas_tables.ION_GAS_YAML_SOURCES,
            *build_gas_tables.TRACE_ION_GAS_TEXT_SOURCES,
            *build_gas_tables.TRACE_ION_GAS_YAML_SOURCES,
        )
    }
    reactions = [
        ("Na", "Na+", 1),
        ("K", "K+", 1),
        ("Ca", "Ca+", 1),
        ("Li", "Li+", 1),
        ("Rb", "Rb+", 1),
        ("Pb", "Pb+", 1),
        ("Ga", "Ga+", 1),
        ("B", "B+", 1),
        ("Mo", "Mo+", 1),
        ("W", "W+", 1),
        ("Cs", "Cs+", 1),
        ("Cu", "Cu-", -1),
        ("Mo", "Mo-", -1),
        ("W", "W-", -1),
        ("Na", "Na-", -1),
        ("K", "K-", -1),
        ("O", "O-", -1),
        ("Al", "Al-", -1),
        ("Fe", "Fe-", -1),
        ("Si", "Si-", -1),
        ("Ti", "Ti-", -1),
        ("O2", "O2-", -1),
        ("AlO", "AlO-", -1),
        ("AlO2", "AlO2-", -1),
        ("KO", "KO-", -1),
        ("NaO", "NaO-", -1),
        ("Cr", "Cr-", -1),
        ("V", "V-", -1),
        ("Nb", "Nb-", -1),
        ("Li", "Li-", -1),
        ("LiO", "LiO-", -1),
        ("Rb", "Rb-", -1),
        ("Pb", "Pb-", -1),
        ("Ga", "Ga-", -1),
        ("B", "B-", -1),
        ("BO2", "BO2-", -1),
        ("Cs", "Cs-", -1),
        ("Cu", "Cu-", -1),
    ]
    source_ids = set(ion_table_ids.values())
    source_ids.update(
        str(
            _nearest_interval_row(
                pack.gas_df,
                f"{neutral}(g)",
                1500.0,
                allow_extrapolation=False,
            )["Ref"]
        )
        for neutral, _charged, _charge in reactions
    )
    source_nodes = set.intersection(
        *(_janaf_log10_kf_nodes(table_id) for table_id in source_ids)
    )
    temperatures = [
        temperature
        for temperature in np.arange(1500.0, 3001.0, 100.0)
        if temperature in source_nodes
    ]
    assert len(temperatures) >= 10
    for temperature in temperatures:
        electron_row = _nearest_interval_row(
            pack.gas_df, "e-(g)", temperature, allow_extrapolation=False
        )
        electron_g = _janaf_gibbs(temperature, electron_row)
        electron_table = ion_table_ids["e-"]
        electron_log_kf = _janaf_log10_kf(electron_table, temperature)
        for neutral, charged, charge_sign in reactions:
            neutral_row = _nearest_interval_row(
                pack.gas_df,
                f"{neutral}(g)",
                temperature,
                allow_extrapolation=False,
            )
            charged_row = _nearest_interval_row(
                pack.gas_df,
                f"{charged}(g)",
                temperature,
                allow_extrapolation=False,
            )
            neutral_g = _janaf_gibbs(temperature, neutral_row)
            charged_g = _janaf_gibbs(temperature, charged_row)
            if charge_sign > 0:
                delta_g = charged_g + electron_g - neutral_g
                expected_log_k = (
                    _janaf_log10_kf(ion_table_ids[charged], temperature)
                    + electron_log_kf
                    - _janaf_log10_kf(str(neutral_row["Ref"]), temperature)
                )
            else:
                delta_g = charged_g - neutral_g - electron_g
                expected_log_k = (
                    _janaf_log10_kf(ion_table_ids[charged], temperature)
                    - _janaf_log10_kf(str(neutral_row["Ref"]), temperature)
                    - electron_log_kf
                )
            fitted_log_k = -delta_g / (
                R_J_MOL_K * temperature * math.log(10.0)
            )
            assert fitted_log_k == pytest.approx(
                expected_log_k, abs=0.002
            ), (neutral, charged, temperature)


def test_nasa_trace_ions_match_their_cards_and_neutral_ionisation_reactions(
    packaged_gas_pack,
) -> None:
    pack = packaged_gas_pack
    neutral_tables = {
        source[0].removesuffix("(g)"): source[1]
        for source in (
            *build_gas_tables.TRACE_JANAF_GAS_SOURCES,
            *build_gas_tables.TRACE_NASA_GAS_SOURCES,
        )
    }

    def source_gibbs(table_id: str, temperature: float) -> float:
        if table_id.startswith("NG-"):
            record = _nasa_record(table_id)
            reference_h = float(record["delta_f_H_298_15"]["value"])
            at_298 = build_gas_tables._nasa7_properties(record, 298.15)
            at_t = build_gas_tables._nasa7_properties(record, temperature)
            enthalpy = reference_h + R_J_MOL_K * (
                temperature * at_t["h_rt"] - 298.15 * at_298["h_rt"]
            )
            entropy = R_J_MOL_K * at_t["s_R"]
            return enthalpy - temperature * entropy
        rows = build_gas_tables._janaf_text_source_rows(JANAF_DATA, table_id)
        reference_h = rows[298.15]["formation_enthalpy"]
        node = rows[temperature]
        return (
            (reference_h + node["enthalpy_increment"]) * 1000.0
            - temperature * node["entropy"]
        )

    for ion_name, ion_table, neutral, *_ in build_gas_tables.TRACE_ION_GAS_NASA_SOURCES:
        ion = ion_name.removesuffix("(g)")
        neutral = neutral.removesuffix("E-1")
        neutral_table = neutral_tables[neutral]
        for temperature in range(1200, 3001, 100):
            charged_row = _nearest_interval_row(
                pack.gas_df, f"{ion}(g)", temperature, allow_extrapolation=False
            )
            neutral_row = _nearest_interval_row(
                pack.gas_df,
                f"{neutral}(g)",
                temperature,
                allow_extrapolation=False,
            )
            electron_row = _nearest_interval_row(
                pack.gas_df, "e-(g)", temperature, allow_extrapolation=False
            )
            fitted_delta_g = (
                _janaf_gibbs(temperature, charged_row)
                + _janaf_gibbs(temperature, electron_row)
                - _janaf_gibbs(temperature, neutral_row)
            )
            source_delta_g = (
                source_gibbs(ion_table, temperature)
                + source_gibbs("D-020", temperature)
                - source_gibbs(neutral_table, temperature)
            )
            # This difference sums the charged, electron, and neutral fit
            # residuals. BO- at 2600 K reaches 2.124 J/mol. Ag+'s 1200 K
            # reaction reaches 5.39 J/mol because its 1200-1500 K fit residual
            # is 10.418 J/mol, so that ion keeps a 10.5 J/mol bound.
            tolerance = 10.5 if ion == "Ag+" else 2.124
            assert abs(fitted_delta_g - source_delta_g) <= tolerance
def test_cu2o_liquid_source_comparison_uses_gibbs_energy() -> None:
    nasa = _nasa_record("NG-1844")
    nasa_gibbs = {}
    for temperature in (1800.0, 2000.0, 2500.0, 3000.0):
        properties = build_gas_tables._nasa7_properties(nasa, temperature)
        nasa_gibbs[temperature] = R_J_MOL_K * temperature * (
            properties["h_rt"] - properties["s_R"]
        )
    janaf_rows = build_gas_tables._janaf_text_source_rows(JANAF_DATA, "Cu-020")
    reference_enthalpy = janaf_rows[298.15]["formation_enthalpy"]
    janaf_gibbs = {
        temperature: (
            reference_enthalpy + janaf_rows[temperature]["enthalpy_increment"]
        )
        * 1000.0
        - temperature * janaf_rows[temperature]["entropy"]
        for temperature in (1800.0, 2000.0)
    }
    differences = {
        temperature: nasa_gibbs[temperature] - janaf_gibbs[temperature]
        for temperature in (1800.0, 2000.0)
    }
    assert differences[1800.0] == pytest.approx(-12.839699674514122, abs=0.01)
    assert differences[2000.0] == pytest.approx(-7.4065839719, abs=0.01)
    assert nasa_gibbs[2500.0] == pytest.approx(-682150.2608, abs=0.1)
    assert nasa_gibbs[3000.0] == pytest.approx(-841176.5626, abs=0.1)
    assert 2000.0 in janaf_rows
    assert 2500.0 not in janaf_rows
    assert 3000.0 not in janaf_rows
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    tail = next(
        row
        for row in provenance["rows"]
        if row["table"] == "condensate"
        and row["species_name"] == "Cu2O(l)"
        and row["T_range_K"] == [2000, 2480]
    )
    assert tail["authority"] == "janaf_fitted"
    assert tail["method"] == "janaf_anchored_nasa_tail_fit"
    assert tail["tail_source_path"] == "data-src/nasa-glenn/NG-1844.json"


def test_nasa_anchored_rows_match_direct_card_evaluation(packaged_gas_pack) -> None:
    _assert_nasa_anchored_rows_match_direct_card_evaluation(packaged_gas_pack)


def test_nasa_header_columns_and_molecular_weights_match_formulas() -> None:
    """Parse CEA's five fixed composition slots and verify every card mass."""
    import openimcc.gas as gas_module

    records = [
        _nasa_record(path.stem)
        for path in sorted(NASA_DATA.glob("NG-*.json"))
    ]
    assert _nasa_record("NG-0074")["delta_f_H_298_15"]["value"] == 284900.0
    assert _nasa_record("NG-0085")["delta_f_H_298_15"]["value"] == 1022093.730
    # NASA CEA's published mass convention uses Ge=72.64 and O=15.9994.
    # These source standard atomic weights make its GeO/GeO2 card masses
    # consistent to the requested 0.01 g/mol tolerance.
    atomic_masses = {
        **gas_module._ATOMIC_MASS_G_MOL,
        "Ge": 72.64,
        "O": 15.9994,
        "Zn": 65.39,
        "Mo": 95.94,
        "W": 183.84,
        "Ba": 137.327,
        "Sr": 87.62,
        "Zr": 91.224,
    }
    for record in records:
        formula = record["formula"]
        neutral_formula = (
            formula.removesuffix("+").removesuffix("-").removesuffix("E-1")
        )
        parts = gas_module._formula_atoms(neutral_formula)
        parts.pop("E", None)  # CEA's E-1 charge marker carries no atomic mass.
        formula_mass = sum(
            atomic_masses[element] * number for element, number in parts.items()
        )
        assert abs(record["molecular_weight"]["value"] - formula_mass) <= 0.01, (
            record["record_id"],
            formula,
            formula_mass,
            record["molecular_weight"]["value"],
        )

    new_record_ids = (
        "NG-1063", "NG-1074", "NG-11154", "NG-1122", "NG-1130",
        "NG-12403", "NG-12434", "NG-1266", "NG-12662", "NG-1274",
        "NG-1282", "NG-4940", "NG-4951", "NG-5066", "NG-5178",
        "NG-5186", "NG-5197", "NG-5331", "NG-5339", "NG-6005",
        "NG-6016", "NG-6131", "NG-6243",
        "NG-4060", "NG-4071", "NG-10887", "NG-10898", "NG-0074", "NG-0085", "NG-0086",
        "NG-0824", "NG-0825", "NG-0826", "NG-0827", "NG-0828", "NG-0829",
        "NG-0831", "NG-0832", "NG-0833", "NG-0834", "NG-1701",
        "NG-1245", "NG-1246", "NG-1247", "NG-1249", "NG-1251", "NG-1253",
        "NG-1255", "NG-1256", "NG-1257", "NG-1258", "NG-2013",
        "NG-0165", "NG-0166", "NG-0178", "NG-1168", "NG-1169",
        "NG-1181", "NG-1263", "NG-1264", "NG-1267", "NG-1269",
        "NG-1325", "NG-1917", "NG-2029",
        "NG-0893", "NG-0901", "NG-0904",
    )
    manifest = yaml.safe_load(
        (NASA_DATA / "PROVENANCE.yaml").read_text(encoding="utf-8")
    )
    manifest_rows = {row["record_id"]: row for row in manifest["records"]}
    for table_id in new_record_ids:
        record = _nasa_record(table_id)
        header = record["source_text"]["header_line"]
        for index, composition in enumerate(record["composition"]):
            element_raw = header[10 + 8 * index:12 + 8 * index]
            count_raw = header[12 + 8 * index:18 + 8 * index]
            assert composition["element_as_published"] == element_raw
            assert composition["count_as_published"] == count_raw
        tail = header[50:].split()
        assert record["phase_flag"] == int(tail[0])
        assert record["phase_flag_as_published"] == header[50:52]
        assert record["molecular_weight"]["as_published"] == tail[1]
        assert record["delta_f_H_298_15"]["as_published"] == tail[2]
        locator = record["source_locator"]
        expected_name_lines = {
            "NG-0074": 76,
            "NG-0085": 87,
            "NG-0086": 98,
            "NG-4060": 4062,
            "NG-4071": 4073,
            "NG-10887": 10889,
            "NG-10898": 10900,
            "NG-0824": 7015, "NG-0825": 7026, "NG-0826": 7037,
            "NG-0827": 7048, "NG-0828": 7059, "NG-0829": 7067,
            "NG-0831": 7083, "NG-0832": 7091, "NG-0833": 7099,
            "NG-0834": 7107, "NG-1701": 13503,
            "NG-1245": 10743, "NG-1246": 10754, "NG-1247": 10765,
            "NG-1249": 10784, "NG-1251": 10803, "NG-1253": 10819,
            "NG-1255": 10835, "NG-1256": 10843, "NG-1257": 10851,
            "NG-1258": 10859, "NG-2013": 15372,
            "NG-0165": 1419, "NG-0166": 1430, "NG-0178": 1529,
            "NG-1168": 9983, "NG-1169": 9994, "NG-1181": 10111,
            "NG-1263": 10911, "NG-1264": 10922, "NG-1267": 10952,
            "NG-1269": 10974, "NG-1325": 11320, "NG-1917": 14790,
            "NG-2029": 15461,
            "NG-0893": 7618, "NG-0901": 7685, "NG-0904": 7709,
        }
        assert locator["name_line"] == expected_name_lines.get(
            table_id, int(table_id.removeprefix("NG-")) + 1
        )
        assert locator["header_line"] == locator["name_line"] + 1
        source_path = NASA_DATA / f"{table_id}.json"
        assert manifest_rows[table_id]["source_sha256"] == hashlib.sha256(
            source_path.read_bytes()
        ).hexdigest()
        assert manifest_rows[table_id]["source_locator"] == (
            f"thermo.inp lines {locator['name_line']}-{locator['end_line']}"
        )


# Ground-term fine-structure levels (statistical weight 2J+1, energy in cm^-1)
# from the NIST Atomic Spectra Database, for the neutral atom and its cation.
# Sn and Ge also list the low 1D2 level. Higher levels contribute below the
# test tolerance at 2500 K.
_SAHA_LEVELS = {
    "Hf": (
        6.825070,
        ((5, 0.0), (7, 2356.68), (9, 4567.64), (1, 5521.77), (5, 5638.61), (3, 6572.54), (5, 8983.74), (5, 10508.88), (9, 10532.55), (3, 14017.81), (7, 14541.66)),
        ((4, 0.0), (6, 3050.88), (4, 3644.65), (6, 4904.85), (8, 6344.34), (10, 8361.76), (6, 13485.56)),
    ),  # NIST ASD IE; NIST Handbook Tables 5/6: https://physics.nist.gov/PhysRefData/Handbook/Tables/hafniumtable5.htm and hafniumtable6.htm.
    "Th": (
        6.30670,
        ((5, 0.0), (7, 2869.259), (9, 4961.659), (1, 2558.057), (5, 3687.987), (3, 3865.475), (3, 5563.142), (5, 6362.396), (7, 7502.288), (9, 8800.251), (11, 9804.807), (5, 7280.124), (9, 7795.275), (11, 11197.031), (13, 14481.869)),
        ((4, 0.0), (6, 1521.896), (4, 1859.938), (8, 4146.576), (10, 6213.490), (6, 4113.359), (6, 4490.262), (8, 8378.859), (8, 6168.356), (12, 10189.067), (10, 10572.041), (14, 13406.433), (2, 6244.294), (4, 8018.192), (6, 9061.103), (4, 6691.387), (6, 7331.485), (8, 9720.297), (10, 12488.287)),
    ),  # NIST ASD IE; NIST Handbook Tables 5/6: https://physics.nist.gov/PhysRefData/Handbook/Tables/thoriumtable5.htm and thoriumtable6.htm.
    "Sc": (
        6.56149,
        (
            (4, 0.0), (6, 168.34), (4, 11519.99), (6, 11557.69),
            (8, 11610.28), (10, 11677.38), (6, 14926.07), (8, 15041.92),
            (4, 15672.58), (6, 15756.57), (8, 15881.75), (10, 16026.62),
            (2, 16009.77), (4, 16021.82), (6, 16141.06), (8, 16210.85),
            (6, 16022.73), (4, 16096.90), (2, 18504.06), (4, 18515.69),
            (6, 18571.41), (2, 18711.02), (4, 18855.74),
        ),
        (
            (3, 0.0), (5, 67.72), (7, 177.76), (5, 2540.95),
            (5, 4802.87), (7, 4883.57), (9, 4987.79), (5, 10944.56),
            (1, 11736.36), (1, 12074.10), (3, 12101.50), (5, 12154.42),
            (9, 14261.32), (1, 25955.2), (5, 27443.71), (7, 27602.45),
            (9, 27841.35), (3, 27917.78), (5, 28021.29), (7, 28161.17),
            (1, 29736.27), (3, 29742.16), (5, 29823.93), (3, 32349.98),
        ),
    ),  # NIST Handbook Tables 5/6 and NIST ASD ionization-energy data.
    "Na": (5.13907696, ((2, 0.0),), ((1, 0.0),)),
    "K": (4.3406637, ((2, 0.0),), ((1, 0.0),)),
    "Ca": (6.1131553, ((1, 0.0),), ((2, 0.0),)),
    "Li": (5.3917148, ((2, 0.0),), ((1, 0.0),)),
    "Rb": (4.177128, ((2, 0.0),), ((1, 0.0),)),
    "Cs": (
        3.89390572743,
        ((2, 0.0), (2, 11178.2686), (4, 11732.3079), (4, 14499.2584), (6, 14596.8423)),
        ((1, 0.0),),
    ),  # NIST ASD: https://physics.nist.gov/PhysRefData/Handbook/Tables/cesiumtable5.htm
    "Pb": (
        7.4166798,
        ((1, 0.0), (3, 7819.263), (5, 10650.327)),
        ((2, 0.0), (4, 14081.074)),
    ),
    "Sn": (
        7.343917,
        ((1, 0.0), (3, 1691.806), (5, 3427.673), (5, 8612.955)),
        ((2, 0.0), (4, 4251.494)),
    ),
    "Ge": (
        7.89943,
        ((1, 0.0), (3, 557.134), (5, 1409.961), (5, 7125.299)),
        ((2, 0.0), (4, 1767.357)),
    ),
    "Ga": (5.999301, ((2, 0.0), (4, 826.19)), ((1, 0.0),)),
    "B": (8.29802, ((2, 0.0), (4, 15.287)), ((1, 0.0),)),
    # NIST Handbook ground levels and low-lying terms, tables 5 and 6.
    # Nickel IE is from NIST ASD; Co and Ni neutral/ion levels include the
    # complete listed terms below 17,000 cm^-1.
    "Ni": (
        7.639878,
        ((9, 0.0), (7, 1332.164), (5, 2216.550), (7, 204.787),
         (5, 879.816), (3, 1713.087), (5, 3409.937), (5, 13521.347),
         (1, 14728.840), (5, 15609.844), (3, 15734.001), (1, 16017.306)),
        ((6, 0.0), (4, 1506.94), (10, 8393.90), (8, 9330.04),
         (6, 10115.66), (4, 10663.89), (8, 13550.39), (6, 14995.57)),
    ),
    "Co": (
        7.88101,
        ((10, 0.0), (8, 816.000), (6, 1406.852), (4, 1809.313),
         (10, 3482.780), (8, 4142.631), (6, 4690.141), (4, 5075.788),
         (8, 7442.399), (6, 8460.783), (6, 13795.491), (4, 14036.241),
         (2, 14399.220), (6, 15184.013), (4, 15774.009), (2, 16195.610)),
        ((9, 0.0), (7, 950.324), (5, 1597.197), (11, 3350.494),
         (9, 4028.988), (7, 4560.789), (5, 4950.062), (3, 5204.698),
         (9, 9812.859), (7, 10708.330), (5, 11321.859)),
    ),
    # NIST ASD ionization energies and Handbook Tables 5/6.
    "Au": (
        9.225554,
        ((2, 0.0), (6, 9161.177), (4, 21435.191)),
        ((1, 0.0), (6, 15039.572), (4, 17640.616),
         (3, 27765.758), (5, 29621.249)),
    ),  # NIST Handbook Au I/II Tables 5/6.
    "Hg": (10.437504, ((1, 0.0),), ((2, 0.0),)),  # First excited Hg I/II levels exceed 35,000 cm^-1.
    "Pd": (
        8.336839,
        ((1, 0.0), (7, 6564.148), (5, 7755.025), (3, 10093.992),
         (5, 11721.809), (9, 25101.235), (7, 28213.767), (5, 29711.109)),
        ((6, 0.0), (4, 3539.242), (10, 25084.270), (8, 27097.084),
         (6, 28929.419), (4, 29948.151)),
    ),  # NIST Handbook Pd I/II Tables 5/6.
    "Pt": (
        8.95883,
        ((7, 0.0), (5, 775.892), (9, 823.678), (5, 6567.461),
         (1, 6140.180), (3, 10131.887), (7, 10116.729), (5, 15501.845),
         (5, 13496.271), (1, 16983.492), (3, 18566.558),
         (9, 21967.111), (5, 26638.591)),
        ((6, 0.0), (10, 4786.611), (4, 8419.822), (8, 9356.274),
         (6, 16820.894), (4, 21168.684), (6, 13329.227),
         (2, 21717.260), (4, 23875.553)),
    ),  # NIST Handbook Pt I/II Tables 5/6.
    # NIST Atomic Spectra Database Handbook tables: Zn I/II and Cd I/II have
    # non-degenerate ground levels; their first excited levels are above
    # 30,000 cm^-1. Bi I and II fine-structure levels below 17,100 cm^-1 are
    # included because they contribute at the 0.1% level at 2500 K.
    # https://physics.nist.gov/PhysRefData/Handbook/Tables/zinctable5.htm
    # https://physics.nist.gov/PhysRefData/Handbook/Tables/zinctable6.htm
    "Zn": (9.394199, ((1, 0.0),), ((2, 0.0),)),
    # https://physics.nist.gov/PhysRefData/Handbook/Tables/cadmiumtable5.htm
    # https://physics.nist.gov/PhysRefData/Handbook/Tables/cadmiumtable6.htm
    "Cd": (8.99382, ((1, 0.0),), ((2, 0.0),)),
    # https://physics.nist.gov/PhysRefData/Handbook/Tables/bismuthtable5.htm
    # https://physics.nist.gov/PhysRefData/Handbook/Tables/bismuthtable6.htm
    "Bi": (
        7.2855,
        ((4, 0.0), (4, 11419.039), (6, 15437.501), (2, 21660.914), (4, 33164.805)),
        ((1, 0.0), (3, 13325.401), (5, 17031.698)),
    ),
    # NIST Handbook Mo I/II and W I/II tables. Low levels and complete
    # fine-structure terms are included through the thermally relevant range.
    "Mo": (
        7.09243,
        ((7, 0.0), (5, 10768.332), (1, 10965.947), (3, 11142.784),
         (5, 11454.362), (7, 11858.499), (9, 12346.280)),
        ((6, 0.0), (2, 11783.36), (4, 12034.06), (6, 12417.28),
         (8, 12900.33), (10, 13460.70), (6, 15199.25), (8, 15330.56),
         (10, 15427.73), (12, 15446.97)),
    ),
    "W": (
        7.86403,
        ((1, 0.0), (3, 1670.29), (5, 3325.53), (7, 4830.00),
         (9, 6219.33), (7, 2951.29), (1, 9258.06), (3, 13307.10),
         (5, 19253.56)),
        ((2, 0.0), (4, 1518.829), (6, 3172.473), (8, 4716.278),
         (10, 6147.085), (6, 7420.261), (4, 8711.274), (6, 11301.024),
         (8, 13411.939), (10, 14857.160)),
    ),
    # NIST Handbook tables 5/6: Ba I/II and Sr I/II terms below 25,000 cm-1.
    "Ba": (
        5.211664,
        ((1, 0.0), (3, 9033.966), (5, 9215.501), (7, 9596.533),
         (5, 11395.350), (1, 12266.024), (3, 12636.623), (5, 13514.745),
         (3, 18060.261), (9, 22064.645), (7, 22947.423), (9, 23757.049),
         (5, 23074.387), (3, 24192.033), (5, 24531.513), (7, 24979.834)),
        ((2, 0.0), (4, 4873.852), (6, 5674.807), (2, 20261.561),
         (4, 21952.404)),
    ),
    "Sr": (
        5.6948672,
        ((1, 0.0), (1, 14317.520), (3, 14504.351), (5, 14898.563),
         (3, 18159.056), (5, 18218.795), (7, 18319.267), (5, 20149.700),
         (3, 21698.482)),
        ((2, 0.0), (4, 14555.90), (6, 14836.24), (2, 23715.19),
         (4, 24516.65)),
    ),
    # NIST Handbook tables 5/6: all listed Zr I/II terms below 20,000 cm-1;
    # the next Zr II manifold begins at 27,984 cm-1.
    "Zr": (
        6.63412,
        ((5, 0.0), (7, 570.41), (9, 1240.84), (5, 4186.11), (1, 4196.85),
         (3, 4376.28), (3, 4870.53), (5, 5023.41), (7, 5249.07),
         (9, 5540.54), (11, 5888.93), (5, 5101.68), (9, 8057.30),
         (11, 10885.36), (13, 11016.65), (7, 11258.38), (5, 11640.72),
         (7, 11956.33), (9, 12342.37), (7, 12503.44), (9, 12760.66),
         (11, 12772.78), (1, 13141.76), (3, 14123.01), (5, 14348.78),
         (7, 14697.03), (5, 14783.54), (7, 15201.26), (9, 15720.36),
         (11, 16316.96), (13, 16978.29), (5, 16296.51), (7, 16843.93),
         (9, 17556.26), (3, 16786.93), (5, 17059.61), (7, 17422.17),
         (9, 17833.73), (11, 18276.92), (1, 18976.36), (3, 19096.53),
         (5, 19323.84), (7, 19625.58), (9, 19833.78)),
        ((4, 0.0), (6, 314.673), (8, 763.428), (10, 1322.730),
         (4, 2572.372), (6, 2895.097), (8, 3299.732), (10, 3757.732),
         (4, 4248.165), (6, 4505.496), (2, 5724.150), (4, 6111.529),
         (6, 5752.868), (8, 6467.509)),
    ),
}

_CONSTRUCTED_SAHA_SOURCES = json.loads(
    (PUBLISHED_DATA / "constructed-ion-sources.json").read_text(encoding="utf-8")
)["elements"]
for _element, _source in _CONSTRUCTED_SAHA_SOURCES.items():
    _SAHA_LEVELS[_element] = (
        float(_source["ionization_energy"]["value_eV"]),
        tuple(
            (int(weight), float(energy))
            for weight, energy in _source["neutral"][
                "levels_2Jplus1_energy_cm_minus_1"
            ]
        ),
        tuple(
            (int(weight), float(energy))
            for weight, energy in _source["cation"][
                "levels_2Jplus1_energy_cm_minus_1"
            ]
        ),
    )


# Candidate-v2 ions absent from the default package. Al, Mg, and Si use NIST
# Handbook ground terms and low-lying fine structure (weights are 2J+1;
# energies are cm^-1). Fe, Ti, and Cr are deliberately excluded below because
# their dense 3d spectra need a vetted, thermally complete level compilation.
_CANDIDATE_V2_SAHA_LEVELS = {
    "Al": (
        5.985768,
        ((2, 0.0), (4, 112.061)),
        ((1, 0.0),),
    ),  # NIST Handbook Al I/II Tables 5/6: aluminumtable5.htm, aluminumtable6_a.htm.
    "Mg": (
        7.646235,
        (
            (1, 0.0), (1, 21850.405), (3, 21870.464), (5, 21911.178),
            (3, 35051.264),
        ),
        ((2, 0.0), (2, 35669.31), (4, 35760.88)),
    ),  # NIST Handbook Mg I/II Tables 5/6: magnesiumtable5.htm, magnesiumtable6_a.htm.
    "Si": (
        8.15168,
        (
            (1, 0.0), (3, 77.112), (5, 223.157), (5, 6298.847),
            (1, 15394.362),
        ),
        ((2, 0.0), (4, 287.24)),
    ),  # NIST Handbook Si I/II Tables 5/6: silicontable5.htm, silicontable6_a.htm.
}
_CANDIDATE_V2_SAHA_UNAUDITED = {
    "Fe": "dense low-lying 3d levels need a vetted complete population set",
    "Ti": "dense low-lying 3d levels need a vetted complete population set",
    "Cr": "dense low-lying 3d levels need a vetted complete population set",
}


def test_burcat_th_plus_card_composition_resolves_its_charge_label() -> None:
    record = json.loads(
        (ROOT / "data-src/published-thermo/burcat-th-plus.json").read_text(
            encoding="utf-8"
        )
    )
    assert record["charge"] == 1
    assert record["composition"] == {"Th": 1, "electron": -1}
    assert record["header_cas_label"].endswith("(Th+4)")
    assert record["delta_f_H_0_kJ_mol"] == pytest.approx(1187.153)
    assert record["delta_f_H_298_15"]["value"] == pytest.approx(1193218.0)
    thermal = build_gas_tables._nasa_card_thermal_rows(record, [298.15])[0]
    assert thermal["enthalpy_increment"] == pytest.approx(0.0, abs=1.0e-9)
    assert abs(
        build_gas_tables.R_J_MOL_K * 298.15
        * build_gas_tables._nasa7_properties(record, 298.15)["h_rt"]
        - record["delta_f_H_298_15"]["value"]
    ) < 21.0


def test_burcat_pt_minus_retains_its_printed_anchor_and_card_residual() -> None:
    record = json.loads(
        (PUBLISHED_DATA / "burcat-pt-minus.json").read_text(encoding="utf-8")
    )
    h298_j = (
        build_gas_tables.R_J_MOL_K * 298.15
        * build_gas_tables._nasa7_properties(record, 298.15)["h_rt"]
    )
    assert h298_j - record["delta_f_H_298_15"]["value"] == pytest.approx(
        -39.7803, abs=0.001
    )
    thermal = build_gas_tables._nasa_card_thermal_rows(record, [298.15])[0]
    assert thermal["enthalpy_increment"] == pytest.approx(0.0, abs=1.0e-9)


def _saha_level_partition(
    levels: tuple[tuple[int, float], ...], temperature: float
) -> float:
    return math.fsum(
        weight * math.exp(
            -build_gas_tables.H_C_MOL_CM * energy
            / (build_gas_tables.R_J_MOL_K * temperature)
        )
        for weight, energy in levels
    )


def test_saha_level_partition_constant_convention_control() -> None:
    """Keep the level-constant check independent of fits and source offsets."""
    _, neutral_levels, ion_levels = _SAHA_LEVELS["La"]
    temperature = 1500.0

    def partition_with_constants(
        levels: tuple[tuple[int, float], ...], h_c: float, k_b: float
    ) -> float:
        return math.fsum(
            weight * math.exp(-h_c * energy / (k_b * temperature))
            for weight, energy in levels
        )

    builder_ratio = (
        _saha_level_partition(ion_levels, temperature)
        / _saha_level_partition(neutral_levels, temperature)
    )
    old_checker_ratio = (
        partition_with_constants(ion_levels, 1.986445857e-23, 1.380649e-23)
        / partition_with_constants(neutral_levels, 1.986445857e-23, 1.380649e-23)
    )

    assert builder_ratio == pytest.approx(1.5790769659699162, rel=1e-15, abs=0)
    assert old_checker_ratio / builder_ratio - 1.0 == pytest.approx(
        6.4613e-12, rel=1e-3, abs=0
    )


@pytest.mark.parametrize("element", tuple(_SAHA_LEVELS))
def test_every_m_plus_matches_saha_with_level_populations(
    element: str,
    packaged_gas_pack,
) -> None:
    """Check every packaged atomic cation against the Saha equation.

    For M = M+ + e-,
      Kp = (kB T / p0) * (2 Z+ / Z0) * (2 pi me kB T / h^2)^(3/2) * exp(-IE / kB T),
    with Z = sum_i g_i exp(-E_i / kB T) over the listed levels and the factor 2
    the electron spin weight. Units: kB T / p0 is m^3 and the translational
    term is m^-3, so Kp is dimensionless at p0 = 1 bar; level energies use the
    builder's N_A*h*c*100 molar conversion with its R constant. Sanity: with
    single-level partition functions this is the ground-level Saha equation, which the
    alkali rows reproduce to better than 1%. Heavy p-block atoms need their
    fine-structure populations: a ground-term degeneracy (9 for 3P) would be
    wrong by a factor of 3 for Pb, whose 3P1 level lies 7819 cm^-1 up.
    The 2% check covers the omitted higher levels and fit residuals. Bi's
    independent thermochemical/spectroscopic source offset is pinned below;
    a source-consistency error such as the declined Cu+ and In+ tables is off
    by orders of magnitude.
    """
    ionisation_eV, neutral_levels, ion_levels = _SAHA_LEVELS[element]
    pack = packaged_gas_pack
    atomic_pairs = {
        neutral
        for neutral, ion in _GAS_IONIZATION_PAIRS
        if ion != "Cs2O+" and f"{ion}(g)" in pack.gas_df.index
    }
    # Mn+ has no fine-structure level set in this spectroscopy-backed Saha
    # audit. Ag+ is checked against its NASA card and neutral-ionization
    # reaction, but no Ag level set is part of this audit.
    assert atomic_pairs - {"Mn", "Ag"} == set(_SAHA_LEVELS)
    k_b = 1.380649e-23
    h = 6.62607015e-34
    m_e = 9.1093837139e-31
    e_v = 1.602176634e-19

    if element in build_gas_tables.CONSTRUCTED_SAHA_ION_ELEMENTS:
        temperatures = tuple(float(T) for T in range(1200, 3001, 100))
    elif element in {"Mo", "W", "Ba", "Sr", "Zr"}:
        temperatures = (1500.0, 2500.0, 3000.0)
    else:
        temperatures = (1500.0, 2500.0)
    for temperature in temperatures:
        ion_row = _nearest_interval_row(
            pack.gas_df, f"{element}+(g)", temperature, allow_extrapolation=False
        )
        neutral_row = _nearest_interval_row(
            pack.gas_df, f"{element}(g)", temperature, allow_extrapolation=False
        )
        electron_row = _nearest_interval_row(
            pack.gas_df, "e-(g)", temperature, allow_extrapolation=False
        )
        delta_g = (
            _janaf_gibbs(temperature, ion_row)
            + _janaf_gibbs(temperature, electron_row)
            - _janaf_gibbs(temperature, neutral_row)
        )
        fitted_k = math.exp(-delta_g / (R_J_MOL_K * temperature))
        saha_k = (
            k_b * temperature / 1.0e5
            * 2.0 * _saha_level_partition(ion_levels, temperature)
            / _saha_level_partition(neutral_levels, temperature)
            * (2.0 * math.pi * m_e * k_b * temperature / h**2) ** 1.5
            * math.exp(-ionisation_eV * e_v / (k_b * temperature))
        )
        if element == "Zn":
            # The source rail keeps Zn-006 (JANAF) over the CEA comparison
            # card. Check both the card's Saha consistency and that the
            # retained row preserves the independently measured G difference.
            nasa_record = _nasa_record("NG-10898")
            nasa_h298 = R_J_MOL_K * build_gas_tables.NASA_STANDARD_T_K * (
                build_gas_tables._nasa7_properties(
                    nasa_record, build_gas_tables.NASA_STANDARD_T_K
                )["h_rt"]
            )
            nasa_t = build_gas_tables._nasa7_properties(
                nasa_record, temperature
            )
            nasa_g = (
                float(nasa_record["delta_f_H_298_15"]["value"])
                + R_J_MOL_K * temperature * nasa_t["h_rt"]
                - nasa_h298
                - temperature * R_J_MOL_K * nasa_t["s_R"]
            )
            nasa_k = math.exp(
                -(
                    nasa_g
                    + _janaf_gibbs(temperature, electron_row)
                    - _janaf_gibbs(temperature, neutral_row)
                )
                / (R_J_MOL_K * temperature)
            )
            assert nasa_k / saha_k == pytest.approx(1.0, rel=0.02)
            assert fitted_k / saha_k == pytest.approx(
                nasa_k / saha_k
                * math.exp(
                    (nasa_g - _janaf_gibbs(temperature, ion_row))
                    / (R_J_MOL_K * temperature)
                ),
                rel=0.001,
            )
            continue
        if element in {"Hf", "Th"}:
            # Pin the measured JANAF/Burcat source offsets with NIST ASD
            # partition functions and ionization energies; the ratios remain
            # visible because both source pairs miss the 2% Saha gate.
            expected = {
                "Hf": {1500.0: 1.2358482922, 2500.0: 0.7939976229},
                "Th": {1500.0: 4.4960411241, 2500.0: 2.5579593377},
            }[element][temperature]
            if element == "Th":
                expected /= 1.01325
            assert fitted_k / saha_k == pytest.approx(expected, rel=5e-5)
            if element == "Th":
                selected_anchor_offset_kj_mol = (
                    1193.218 - 597.2 - 6.30670 * 96.4853321
                )
                assert selected_anchor_offset_kj_mol == pytest.approx(
                    -12.486, abs=0.001
                )
                assert 597.2 - 602.0 == pytest.approx(-4.8, abs=0.001)
                # The selected-anchor ionization offset contributes +12.486
                # kJ/mol to RT ln(K_pair/K_Saha); pin the remaining thermal
                # function and level-population contribution independently.
                cause_residual_kj_mol = (
                    R_J_MOL_K * temperature * math.log(fitted_k / saha_k)
                    / 1000.0
                    - 12.486
                )
                expected_residual = {1500.0: 6.261, 2500.0: 7.037}[
                    temperature
                ] - R_J_MOL_K * temperature * math.log(1.01325) / 1000.0
                assert cause_residual_kj_mol == pytest.approx(
                    expected_residual, abs=0.001
                )
        elif element == "Bi":
            # NBS Table 22's Bi+ enthalpy and Pankratz Table 80's Bi(g)
            # function differ by about 0.45 kJ/mol from the NIST ionization
            # energy after the electron-reference correction. Preserve that
            # source discrepancy explicitly instead of widening the 2% gate.
            expected_ratio = {
                1500.0: 0.9775126419,
                2500.0: 0.9924499829,
            }[temperature]
            expected_ratio /= 1.01325
            assert fitted_k / saha_k == pytest.approx(
                expected_ratio, rel=5e-5
            ), element
        elif element in {"Mo", "W"}:
            # Pin the source offsets after the NIST low-level populations are
            # included; values are filled from the JANAF ion rows below.
            expected = {
                "Mo": {1500.0: 0.9479675449, 2500.0: 0.9683176023,
                       3000.0: 0.9727944998},
                "W": {1500.0: 0.9368243558, 2500.0: 1.8811176727,
                      3000.0: 2.1512200673},
            }[element][temperature]
            assert fitted_k / saha_k == pytest.approx(expected, rel=5e-5)
        elif element in {"Ba", "Sr", "Zr"}:
            if element == "Zr":
                # The nearly temperature-independent ~20 kJ/mol deficit is
                # an JANAF ionization-anchor offset, not missing partition
                # entropy. Preserve the measured ratio rather than weakening
                # the 2% spectroscopy gate for Ba and Sr.
                expected = {1500.0: 0.1872233437, 2500.0: 0.3803023410,
                            3000.0: 0.4543017938}[temperature]
                assert fitted_k / saha_k == pytest.approx(expected, rel=5e-5)
            else:
                assert fitted_k / saha_k == pytest.approx(1.0, rel=0.02)
        elif element in {"Ni", "Co"}:
            # Preserve the measured JANAF-to-NIST ionization comparison. Ni's
            # 11.759 kJ/mol enthalpy excess and the inferred 51.8 J/(mol K)
            # entropy contribution both matter to its large source ratio.
            # These are source offsets, not fit residuals or adjustments.
            expected = {
                "Ni": {1500.0: 165.8964143, 2500.0: 259.9036526},
                "Co": {1500.0: 1.139494036, 2500.0: 1.293825767},
            }[element][temperature]
            assert fitted_k / saha_k == pytest.approx(expected, rel=5e-5)
        elif element in {"Au", "Hg", "Pd", "Pt"}:
            # Preserve the published source functions and expose their
            # measured NIST-Saha offsets. No coefficients are tuned to the
            # spectroscopic values.
            expected = {
                "Au": {1500.0: 0.5271462573, 2500.0: 0.6806822085},
                "Hg": {1500.0: 196.2836660, 2500.0: 196.1612880},
                "Pd": {1500.0: 0.9919860, 2500.0: 0.9756958248},
                "Pt": {1500.0: 1.3141543384, 2500.0: 1.1798339641},
            }[element][temperature]
            assert fitted_k / saha_k == pytest.approx(expected, rel=5e-5)
        else:
            assert fitted_k / saha_k == pytest.approx(1.0, rel=0.02), element


@pytest.mark.parametrize(
    "element", ("Al", "Fe", "Mg", "Si", "Ti", "Cr"),
)
def test_candidate_v2_m_plus_matches_saha_with_level_populations(
    element: str,
) -> None:
    if element in _CANDIDATE_V2_SAHA_UNAUDITED:
        pytest.skip(_CANDIDATE_V2_SAHA_UNAUDITED[element])

    gas_path = GAS_DATA / "gas-shomate-hight-candidate-v2.csv"
    pack = load_gas_datapack(
        gas_path=gas_path,
        oxide_path=GAS_DATA / "condensate-hight-candidate-v2.csv",
    )
    ionisation_eV, neutral_levels, ion_levels = _CANDIDATE_V2_SAHA_LEVELS[element]
    assert f"{element}+(g)" in pack.gas_df.index

    # Premise and algebra are the same Saha relation as the default-pack
    # audit above: Kp = (kBT/p0)(2 Z+/Z0)(2πme kBT/h²)^(3/2)exp(-IE/kBT).
    # Each partition sum uses NIST level weights 2J+1; energies are converted
    # from cm^-1 with hc. The translational m^3 and m^-3 factors cancel, so Kp
    # is dimensionless at p0=1 bar. At zero excitation this reduces to the
    # ground-level Saha equation, a limiting-case check on the level sums.
    k_b = 1.380649e-23
    h = 6.62607015e-34
    m_e = 9.1093837139e-31
    e_v = 1.602176634e-19
    h_c = 1.986445857e-23

    def partition(levels: tuple[tuple[int, float], ...], temperature: float) -> float:
        return sum(
            weight * math.exp(-h_c * energy / (k_b * temperature))
            for weight, energy in levels
        )

    for temperature in range(1200, 6001, 100):
        ion_row = _nearest_interval_row(
            pack.gas_df, f"{element}+(g)", temperature,
            allow_extrapolation=False,
        )
        neutral_row = _nearest_interval_row(
            pack.gas_df, f"{element}(g)", temperature,
            allow_extrapolation=False,
        )
        electron_row = _nearest_interval_row(
            pack.gas_df, "e-(g)", temperature, allow_extrapolation=False,
        )
        delta_g = (
            _janaf_gibbs(temperature, ion_row)
            + _janaf_gibbs(temperature, electron_row)
            - _janaf_gibbs(temperature, neutral_row)
        )
        fitted_k = math.exp(-delta_g / (R_J_MOL_K * temperature))
        saha_k = (
            k_b * temperature / 1.0e5
            * 2.0 * partition(ion_levels, temperature)
            / partition(neutral_levels, temperature)
            * (2.0 * math.pi * m_e * k_b * temperature / h**2) ** 1.5
            * math.exp(-ionisation_eV * e_v / (k_b * temperature))
        )
        assert fitted_k / saha_k == pytest.approx(1.0, rel=0.02), (
            element, temperature,
        )


_ATTACHMENT_LEVELS = {
    # Most EAs are from NIST Chemistry WebBook SRD 69 records; Li, K, and O use
    # Andersen et al., JPCRD 28 (1999), Table 3. Neutral levels through
    # 15000 cm^-1 are from NIST ASD (https://physics.nist.gov/asd); the linked
    # Handbook level tables are the cited NIST level outputs. Bound anion
    # levels and splittings are from Andersen et al., Tables 3-4,
    # https://srd.nist.gov/jpcrdreprint/1.556047.pdf, with V- fine structure
    # updated from Fu et al., JCP 145, 164307 (2016). Energies are relative
    # to each species' ground level; tuples are (2J+1, cm^-1).
    "Al": (0.433816, ((2, 0.0), (4, 112.061)), ((1, 0.0), (3, 22.7), (5, 68.4), (5, 2611.0))),  # WebBook C7429905; https://physics.nist.gov/PhysRefData/Handbook/Tables/aluminumtable5.htm
    "B": (0.279743, ((2, 0.0), (4, 15.287)), ((1, 0.0), (3, 3.23), (5, 8.41))),  # WebBook C7440428; https://physics.nist.gov/PhysRefData/Handbook/Tables/borontable5.htm
    "Cr": (0.67583, ((7, 0.0), (5, 7593.16), (1, 7750.78), (3, 7810.82), (5, 7927.47), (7, 8095.21), (9, 8307.57)), ((6, 0.0),)),  # WebBook C7440473; https://physics.nist.gov/PhysRefData/Handbook/Tables/chromiumtable5.htm
    "Cs": (0.471630, ((2, 0.0), (2, 11178.2686), (4, 11732.3079), (4, 14499.2584), (6, 14596.8423)), ((1, 0.0),)),  # WebBook C7440462; https://physics.nist.gov/PhysRefData/Handbook/Tables/cesiumtable5.htm
    "Cu": (1.23578, ((2, 0.0), (6, 11202.565), (4, 13245.423)), ((1, 0.0),)),  # WebBook C7440508; https://physics.nist.gov/PhysRefData/Handbook/Tables/coppertable5.htm
    "Fe": (
        0.1510,
        ((9, 0.0), (7, 415.933), (5, 704.007), (3, 888.132), (1, 978.074), (11, 6928.268), (9, 7376.764), (7, 7728.059), (5, 7985.784), (3, 8154.713), (9, 11976.238), (7, 12560.933), (5, 12968.553)),
        ((10, 0.0), (8, 540.0), (6, 930.0), (4, 1200.0)),
    ),  # WebBook C7439896; https://physics.nist.gov/PhysRefData/Handbook/Tables/irontable5.htm
    "Hf": (0.1780, _SAHA_LEVELS["Hf"][1], ((6, 0.0),)),  # Tang et al. (2018), measured EA; NIST WebBook Hf atom page has no EA entry; https://doi.org/10.1103/PhysRevA.98.020501
    "Ga": (0.430, ((2, 0.0), (4, 826.19)), ((1, 0.0), (3, 220.0), (5, 580.0))),  # WebBook C7440553; https://physics.nist.gov/PhysRefData/Handbook/Tables/galliumtable5.htm
    "K": (0.501459, ((2, 0.0), (2, 12985.186), (4, 13042.896)), ((1, 0.0),)),  # NIST JPCRD Table 3; https://physics.nist.gov/PhysRefData/Handbook/Tables/potassiumtable5.htm
    "Li": (0.618049, ((2, 0.0), (2, 14903.622), (4, 14903.957)), ((1, 0.0),)),  # NIST JPCRD Table 3; https://physics.nist.gov/PhysRefData/Handbook/Tables/lithiumtable5.htm
    "Na": (0.547926, ((2, 0.0),), ((1, 0.0),)),  # WebBook C7440235; https://physics.nist.gov/PhysRefData/Handbook/Tables/sodiumtable5.htm
    "Nb": (
        0.894,
        ((2, 0.0), (4, 154.19), (6, 391.99), (8, 695.25), (10, 1050.26), (4, 1142.79), (6, 1586.90), (8, 2154.11), (10, 2805.36), (2, 4998.17), (4, 5297.92), (6, 5965.45), (2, 8410.90), (4, 8705.32), (6, 9043.14), (8, 9497.52), (8, 8827.00), (10, 9328.88), (4, 9439.08), (6, 10237.51), (2, 10126.06), (4, 11318.09), (8, 10922.74), (10, 11044.08), (12, 11247.88), (14, 11524.65), (6, 11344.70), (6, 12018.25), (8, 12136.86), (10, 12357.70), (12, 13012.20), (10, 12102.12), (12, 12502.97), (4, 12288.25), (6, 12692.12), (8, 12982.38), (10, 13145.71), (6, 13404.77), (8, 13515.20), (2, 13629.15), (4, 14211.30), (6, 14899.26)),
        ((1, 0.0), (3, 110.0), (5, 310.0), (7, 560.0), (9, 870.0)),
    ),  # WebBook C7440031; anion levels from NIST JPCRD Table 4; https://physics.nist.gov/PhysRefData/Handbook/Tables/niobiumtable5.htm
    "O": (1.4611120, ((5, 0.0), (3, 158.265), (1, 226.977)), ((4, 0.0), (2, 177.10))),  # NIST JPCRD Tables 3-4
    "Pb": (0.3650, ((1, 0.0), (3, 7819.263), (5, 10650.327)), ((4, 0.0),)),  # WebBook C7439921; https://physics.nist.gov/PhysRefData/Handbook/Tables/leadtable5.htm
    "Rb": (0.485940, ((2, 0.0), (2, 12578.950), (4, 12816.545)), ((1, 0.0),)),  # WebBook C7440177; https://physics.nist.gov/PhysRefData/Handbook/Tables/rubidiumtable5.htm
    "Si": (
        1.389517,
        ((1, 0.0), (3, 77.112), (5, 223.157), (5, 6298.847)),
        ((4, 0.0), (4, 6954.78), (6, 6968.86), (2, 10973.31)),
    ),  # WebBook C7440213; bound states from NIST JPCRD Table 3; https://physics.nist.gov/PhysRefData/Handbook/Tables/silicontable5.htm
    "Ti": (0.0870, ((5, 0.0), (7, 170.134), (9, 386.875), (3, 6556.833), (5, 6598.764), (7, 6661.004), (9, 6742.755), (11, 6842.965), (5, 7255.354), (1, 8436.617), (3, 8492.421), (5, 8602.342), (5, 11531.759), (7, 11639.810), (9, 11776.811), (9, 12118.394)), ((4, 0.0), (6, 72.0), (8, 171.0), (10, 295.0))),  # WebBook C7440326; https://physics.nist.gov/PhysRefData/Handbook/Tables/titaniumtable5.htm
    "V": (
        0.526,
        ((4, 0.0), (6, 137.383), (8, 323.432), (10, 552.955), (2, 2112.282), (4, 2153.221), (6, 2220.156), (8, 2311.369), (10, 2424.809), (2, 8413.009), (4, 8476.234), (6, 8578.542), (8, 8715.747), (2, 9544.635), (4, 9637.039), (6, 9824.626), (8, 10892.520), (10, 11100.596), (4, 13801.551), (2, 13810.910), (4, 14514.756), (6, 14548.816), (8, 14909.958), (10, 14949.359)),
        ((1, 0.0), (3, 35.9), (5, 103.8), (7, 204.17), (9, 330.58)),
    ),  # WebBook C7440622; https://physics.nist.gov/PhysRefData/Handbook/Tables/vanadiumtable5.htm; V- FS from Fu et al. 2016
    "Mo": (0.74942, ((7, 0.0),), ((6, 0.0),)),  # https://webbook.nist.gov/cgi/cbook.cgi?ID=C7439987&Mask=267; Bilodeau et al. 1998
    "W": (0.816265, ((1, 0.0),), ((2, 0.0),)),  # https://webbook.nist.gov/cgi/cbook.cgi?ID=C7440337&Mask=267; Lindahl et al. 2010
    # Zr- 4F fine structure from Fu et al., J. Chem. Phys. 147, 064306 (2017), Table I.
    "Zr": (0.427, _SAHA_LEVELS["Zr"][1],
           ((4, 0.0), (6, 251.0), (8, 579.6), (10, 971.7))),
    # Ni- and Co- fine structure from Leopold and Lineberger, J. Chem. Phys.
    # 71 (1979), 4290-4297; neutral levels reuse the NIST Handbook arrays
    # audited above. Electron affinities use the NIST WebBook evaluations.
    "Ni": (1.15717, _SAHA_LEVELS["Ni"][1], ((6, 0.0), (4, 1470.0))),
    "Co": (0.66330, _SAHA_LEVELS["Co"][1],
           ((9, 0.0), (7, 920.9), (5, 1550.3))),
}


_ATOMIC_ANION_ELEMENTS = (
    "Al", "Au", "B", "Cr", "Cs", "Cu", "Fe", "Ga", "K", "Li", "Na", "Nb",
    "O", "Pb", "Rb", "Si", "Ti", "V", "Zn", "Ag", "Mo", "W", "Zr",
    "Ni", "Co", "Hf", "Pt",
)
_UNCHECKED_MOLECULAR_ANIONS = ("AlO", "AlO2", "BO", "BO2", "KO", "LiO", "NaO", "O2")


def test_gas_table_atomic_anion_inventory(packaged_gas_pack) -> None:
    """Keep every checked atomic row and unchecked molecular row enumerated."""
    packaged = {
        name
        for name in packaged_gas_pack.gas_df.index.unique()
        if name.endswith("-(g)") and name != "e-(g)"
    }
    atomic = {f"{element}-(g)" for element in _ATOMIC_ANION_ELEMENTS}
    molecular = {f"{species}-(g)" for species in _UNCHECKED_MOLECULAR_ANIONS}
    assert packaged == atomic | molecular
    # JANAF supplies Zn-, while Hf- is audited with its measured affinity and
    # ground level. Ag- comes from NASA CEA. Au- and Pt- are sourced Burcat
    # channels without an NIST attachment-level check in this inventory.
    assert {f"{element}-(g)" for element in _ATTACHMENT_LEVELS} == atomic - {
        "Zn-(g)", "Ag-(g)", "Au-(g)", "Pt-(g)"
    }


@pytest.mark.parametrize(
    "element",
    ("Al", "B", "Co", "Cr", "Cs", "Cu", "Fe", "Ga", "Hf", "K", "Li", "Mo", "Na", "Nb", "Ni", "O", "Pb", "Rb", "Si", "Ti", "V", "W", "Zr"),
)
def test_atomic_anion_fits_match_electron_attachment(
    element: str,
    packaged_gas_pack,
) -> None:
    """Compare fitted attachment Kp with the NIST ground-state affinity.

    Al, B, Cr, Cs, Cu, Fe, K, Li, Na, Nb, O, Pb, Rb, Si, Ti, and V
    pass at 10%. Ga is pinned as a source-vintage known limit: its ratios
    are 0.369 at 1500 K and 0.568 at 2500 K, consistent with the JANAF
    source's implied EA near 0.30 eV rather than the current NIST 0.430 eV.

    For M + e- = M-,
    Kp=(p°/kBT)*(Z-/2Z0)*(h²/(2*pi*me*kBT))^(3/2)*exp(EA/kBT).
    Premise: attachment is the reverse of ionization of M-. Algebra therefore
    inverts the Saha translational factor and changes exp(-IE/kBT) to
    exp(+EA/kBT), retaining the electron spin factor 2 in the denominator.
    The units are m^-3 times m^3, so Kp is dimensionless at p°=1 bar.
    Energies in cm^-1 convert with hc=1.986445857e-23 J cm. Sanity: for
    one-level partitions this is exactly the inverse cation Saha expression;
    adding the NIST low-lying levels changes only the population factors.
    """
    affinity_eV, neutral_levels, anion_levels = _ATTACHMENT_LEVELS[element]
    pack = packaged_gas_pack
    attachment = f"{element}-(g)"
    k_b = 1.380649e-23
    h = 6.62607015e-34
    m_e = 9.1093837139e-31
    e_v = 1.602176634e-19
    h_c = 1.986445857e-23

    def partition(levels: tuple[tuple[int, float], ...], temperature: float) -> float:
        return sum(
            weight * math.exp(-h_c * energy / (k_b * temperature))
            for weight, energy in levels
        )

    ratios = []
    temperatures = (1500.0, 2500.0, 3000.0) if element == "Zr" else (
        1500.0, 2500.0
    )
    for temperature in temperatures:
        anion = _nearest_interval_row(
            pack.gas_df, attachment, temperature, allow_extrapolation=False
        )
        neutral = _nearest_interval_row(
            pack.gas_df, f"{element}(g)", temperature, allow_extrapolation=False
        )
        delta_g = (
            _janaf_gibbs(temperature, anion)
            - _janaf_gibbs(temperature, neutral)
            - _janaf_gibbs(
                temperature,
                _nearest_interval_row(
                    pack.gas_df, "e-(g)", temperature, allow_extrapolation=False
                ),
            )
        )
        fitted_k = math.exp(-delta_g / (R_J_MOL_K * temperature))
        saha_k = (
            1.0e5 / (k_b * temperature)
            * partition(anion_levels, temperature)
            / (2.0 * partition(neutral_levels, temperature))
            * (h**2 / (2.0 * math.pi * m_e * k_b * temperature)) ** 1.5
            * math.exp(affinity_eV * e_v / (k_b * temperature))
        )
        ratios.append(fitted_k / saha_k)
    if element == "Hf":
        # JANAF's Hf-008 formation cell implies about 0.064 eV attachment,
        # below the measured NIST 0.1780 eV affinity.
        assert ratios == pytest.approx((0.1682139004, 0.2915571392), rel=5e-5)
    elif element == "Ga":
        # JANAF implies EA 0.301/0.308 eV; current NIST EA is 0.430 eV.
        assert ratios == pytest.approx((0.369, 0.568), rel=0.02), element
    elif element in {"Mo", "W"}:
        expected = {
            "Mo": (0.9737712359, 0.9782649482),
            "W": (1.7760941297, 1.1437305022),
        }[element]
        assert ratios == pytest.approx(expected, rel=5e-5), element
    elif element == "Zr":
        # The 0.427 eV NIST WebBook affinity and measured Zr- fine structure
        # are used. JANAF's fitted ratio changes with T, showing a partition-
        # entropy mismatch rather than a constant EA/formation-anchor offset.
        assert ratios == pytest.approx(
            (0.8971777200, 0.9632959954, 0.9720072362), rel=5e-5
        ), element
    elif element in {"Ni", "Co"}:
        # NIST WebBook affinities plus measured anion fine structure give
        # close attachment closure; pin their remaining source offsets.
        expected = {
            "Ni": (0.9909216236, 0.9945586334),
            "Co": (0.9838592042, 0.9902409117),
        }[element]
        assert ratios == pytest.approx(expected, rel=5e-5), element
    else:
        assert ratios == pytest.approx((1.0, 1.0), rel=0.10), element
    if element == "Cu":
        # Regression pin for the restored Cu- row, beside the shared physics
        # bound: JANAF Cu-007 implies EA 1.228 eV against NIST 1.23578 eV.
        assert ratios == pytest.approx(
            (0.9414909282, 0.9644856595), rel=5e-5
        ), element


def test_cr_channels_against_janaf_cells(packaged_gas_pack) -> None:
    """Cr channels against an independent 2200 K calculation from JANAF cells.

    The reference uses each table's own dfH(298), H-H(298) and S columns, the
    same thermodynamic route the fitted rows encode.  It deliberately does NOT
    use the printed dfG column: in JANAF 4th ed. the Cr-O tables (CrO(g),
    Cr2O3(l)) print dfG values that differ from their own dfH/H/S columns plus
    the Cr(ref) table Cr-001 by about -0.28 J/(mol K) x T per Cr atom (-1.12
    kJ/mol for Cr2O3(l) at 2000 K), while Cr(g) Cr-005 agrees with Cr-001 to
    within 1.5 J/mol.  Mixing the two conventions would put a spurious
    -0.015 dex offset on Cr(g) alone; the dH/H/S route is internally consistent.
    """
    T = 2200.0
    parent_activity = 1.0e-3
    fO2 = 1.0e-10
    gas_species = ("Cr", "CrO", "CrO2", "CrO3")
    pack = packaged_gas_pack
    pressures = evaluate_gas(
        {"Cr2O3": parent_activity},
        T,
        fO2,
        pack,
        gas_species=gas_species,
        allow_extrapolation=False,
    )
    g_o2 = _janaf_apparent_gibbs("O-029", T)
    g_parent = _janaf_apparent_gibbs("Cr-015", T)
    n_o2 = {"Cr": 1.5, "CrO": 0.5, "CrO2": -0.5, "CrO3": -1.5}

    for species in gas_species:
        # Cr2O3(l) = 2 X(g) + n_O2 O2(g); K = p_X^2 p_O2^n_O2 / a(Cr2O3).
        dG = (
            2.0 * _janaf_apparent_gibbs(GAS_TABLE_IDS[species], T)
            + n_o2[species] * g_o2
            - g_parent
        )
        expected = (
            math.exp(-dG / (R_J_MOL_K * T))
            * parent_activity
            / fO2**n_o2[species]
        ) ** 0.5
        assert math.isfinite(pressures[species]) and pressures[species] > 0.0
        # Gate: the Cr2O3(l) liquid-only fit residual is < 10 J/mol, shared
        # over two gas molecules; retain the independent 0.002 dex allowance.
        assert math.log10(pressures[species]) == pytest.approx(
            math.log10(expected), abs=0.002
        )


@pytest.mark.slow
def test_generator_reproduces_packaged_tables_with_fit_tolerance(tmp_path: Path) -> None:
    generated = tmp_path / "gas-shomate.csv"
    condensate = tmp_path / "condensate.csv"
    packaged_condensate = GAS_DATA / "condensate.csv"
    packaged_gas = GAS_DATA / "gas-shomate.csv"

    def assert_table_matches(
        generated_path: Path,
        packaged_path: Path,
        fitted_columns: dict[str, tuple[str, ...]],
        evaluator=_shomate_g,
        ignore_row_order: bool = False,
    ) -> None:
        generated_table = pd.read_csv(generated_path, dtype=str, keep_default_na=False)
        packaged_table = pd.read_csv(packaged_path, dtype=str, keep_default_na=False)
        assert generated_table.columns.tolist() == packaged_table.columns.tolist()
        if ignore_row_order:
            sort_columns = ["species_name", "T_min", "T_max"]
            generated_table = generated_table.sort_values(sort_columns).reset_index(drop=True)
            packaged_table = packaged_table.sort_values(sort_columns).reset_index(drop=True)
        generated_species = generated_table["species_name"].tolist()
        packaged_species = packaged_table["species_name"].tolist()
        assert generated_species == packaged_species

        for row_index, species in enumerate(packaged_species):
            fit_columns = fitted_columns.get(species, ())
            assert set(fit_columns) <= set(packaged_table.columns)
            for column in packaged_table.columns:
                generated_value = generated_table.iloc[row_index][column]
                packaged_value = packaged_table.iloc[row_index][column]
                if column in fit_columns:
                    continue
                assert generated_value == packaged_value

            if fit_columns:
                generated_row = generated_table.iloc[row_index].to_dict()
                packaged_row = packaged_table.iloc[row_index].to_dict()
                _assert_fit_gibbs_matches(evaluator, packaged_row, generated_row)

    # Start from the packaged table with fitted rows removed, so the generator
    # must recreate them while passing every transcribed row through exactly.
    packaged_condensate_bytes = packaged_condensate.read_bytes()
    # Every condensate species the generator emits is fitted, including the
    # labelled constant-Cp continuation rows, so all of them are removed here
    # and compared below by evaluated G(T) rather than by coefficient text.
    fitted_condensate_species = frozenset(
        row["species_name"]
        for row in build_gas_tables.build_condensate_rows(JANAF_DATA)
    )
    fitted_prefixes = tuple(
        f"{species},".encode() for species in sorted(fitted_condensate_species)
    )
    # Ga2O3 is transcribed. The four pack-reference liquids stay at the
    # shipped rows; the generator must not replace them on a rebuild.
    preserved_fit_prefixes = (
        b"Ga2O3(l),",
        *(
            f"{species},".encode()
            for species in sorted(build_gas_tables.PACK_REFERENCE_LIQUIDS)
        ),
    )
    stripped_condensate_bytes = b"".join(
        line
        for line in packaged_condensate_bytes.splitlines(keepends=True)
        if not line.startswith(fitted_prefixes)
        or line.startswith(preserved_fit_prefixes)
    )
    condensate.write_bytes(stripped_condensate_bytes)
    command = [
        sys.executable,
        str(ROOT / "tools" / "build_gas_tables.py"),
        "--output",
        str(generated),
        "--condensate-output",
        str(condensate),
    ]
    def run_generator() -> subprocess.CompletedProcess[str]:
        completed = subprocess.run(
            command, cwd=ROOT, capture_output=True, text=True
        )
        # Unclosable condensate joins are reported and fail the build. The
        # tables are still written, and a second run must repeat that report.
        assert completed.returncode == 1, completed.stderr
        assert "condensate join(s) left open:" in completed.stderr
        return completed

    first = run_generator()
    first_gas_bytes = generated.read_bytes()
    first_condensate_bytes = condensate.read_bytes()
    # Rerun from the same stripped input: determinism means identical bytes
    # from identical inputs in this environment.
    condensate.write_bytes(stripped_condensate_bytes)
    second = run_generator()
    assert first.stdout == second.stdout
    assert first.stderr == second.stderr
    assert generated.read_bytes() == first_gas_bytes
    assert condensate.read_bytes() == first_condensate_bytes

    gas_table = pd.read_csv(packaged_gas, dtype=str, keep_default_na=False)
    gas_fit_columns = {
        species: tuple("ABCDEFG")
        for species in gas_table["species_name"]
        if species not in build_gas_tables.PACK_REFERENCE_GAS
    }
    condensate_fit_columns = {
        species: tuple(f"dG_{coefficient}" for coefficient in "ABCDE")
        for species in fitted_condensate_species
    }
    assert_table_matches(
        generated, packaged_gas, gas_fit_columns, ignore_row_order=True
    )
    assert_table_matches(
        condensate,
        packaged_condensate,
        condensate_fit_columns,
        evaluator=_condensate_gibbs,
        ignore_row_order=True,
    )
    coefficient_columns = ("dH298_R", *(f"dG_{name}" for name in "ABCDE"))
    row_key_columns = ["species_name", "T_min", "T_max", "Ref"]
    preserved_packaged = (
        pd.read_csv(packaged_condensate, dtype=str, keep_default_na=False)
        .loc[lambda table: table["species_name"] == "Ga2O3(l)"]
        .set_index(row_key_columns)
    )
    preserved_generated = (
        pd.read_csv(condensate, dtype=str, keep_default_na=False)
        .loc[lambda table: table["species_name"] == "Ga2O3(l)"]
        .set_index(row_key_columns)
    )
    assert preserved_generated.loc[:, coefficient_columns].equals(
        preserved_packaged.loc[:, coefficient_columns]
    )

@pytest.mark.slow
def test_default_major_condensate_rows_match_generator(tmp_path: Path) -> None:
    major_species = {"Al2O3(l)", "MgO(l)", "CaO(l)"}
    generated = [
        row
        for row in build_gas_tables.build_condensate_rows(JANAF_DATA)
        if row["species_name"] in major_species
    ]
    default_path = GAS_DATA / "condensate.csv"
    with default_path.open(encoding="utf-8", newline="") as handle:
        packaged = list(csv.DictReader(handle))
    expected_rows = [row for row in packaged if row["species_name"] in major_species]
    assert len(expected_rows) == len(generated)
    fit_coefficients = {f"dG_{coefficient}" for coefficient in "ABCDE"}
    for species in major_species - build_gas_tables.PACK_REFERENCE_LIQUIDS:
        expected = sorted(
            (row for row in expected_rows if row["species_name"] == species),
            key=lambda row: float(row["T_min"]),
        )
        fitted = sorted(
            (row for row in generated if row["species_name"] == species),
            key=lambda row: float(row["T_min"]),
        )
        assert len(expected) == len(fitted)
        for packaged_row, generated_row in zip(expected, fitted):
            for column in build_gas_tables.CONDENSATE_COLUMNS[:14]:
                if column not in fit_coefficients:
                    assert packaged_row[column] == generated_row[column]
            _assert_fit_gibbs_matches(
                _condensate_gibbs, packaged_row, generated_row
            )

    research_payload = subprocess.run(
        [
            "git",
            "show",
            "5380e46:src/openimcc/data/packs/gas-janaf-parent-liquids-research/condensate.csv",
        ],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    research_rows = [
        row
        for row in csv.DictReader(io.StringIO(research_payload))
        if row["species_name"] in major_species
    ]
    continuation_suffix = build_gas_tables.SUPERCOOLED_LIQUID_REF_SUFFIX
    expected_unchanged_rows = [
        row for row in expected_rows
        if not row["Ref"].endswith(continuation_suffix)
    ]
    research_unchanged_rows = [
        row for row in research_rows
        if not row["Ref"].endswith(continuation_suffix)
    ]
    assert sorted(
            tuple(row[column] for column in build_gas_tables.CONDENSATE_COLUMNS[:14])
        for row in expected_unchanged_rows
    ) == sorted(
            tuple(row[column] for column in build_gas_tables.CONDENSATE_COLUMNS[:14])
        for row in research_unchanged_rows
    )
    crystal_rows = [row for row in packaged if row["species_name"] == "SiO2(cr)"]
    assert len(crystal_rows) == 1
    assert crystal_rows[0]["Ref"] == "LAM1987"

    regenerated_path = tmp_path / "condensate.csv"
    regenerated_path.write_bytes(default_path.read_bytes())
    build_gas_tables.merge_condensate_csv(
        build_gas_tables.build_condensate_rows(JANAF_DATA), regenerated_path
    )
    regenerated = pd.read_csv(regenerated_path, dtype=str, keep_default_na=False)
    packaged_table = pd.read_csv(default_path, dtype=str, keep_default_na=False)
    assert regenerated.columns.tolist() == packaged_table.columns.tolist()
    promoted_species = {"SiO2(l)", "Na2O(l)"}
    regenerated = regenerated.loc[~regenerated["species_name"].isin(promoted_species)]
    packaged_table = packaged_table.loc[
        ~packaged_table["species_name"].isin(promoted_species)
    ]
    assert len(regenerated) == len(packaged_table)
    row_key = ["species_name", "T_min", "T_max"]
    regenerated = regenerated.set_index(row_key).sort_index()
    packaged_table = packaged_table.set_index(row_key).sort_index()
    assert regenerated.index.equals(packaged_table.index)
    fit_columns = {f"dG_{coefficient}" for coefficient in "ABCDE"}
    for key in packaged_table.index:
        regenerated_row = regenerated.loc[key].to_dict()
        packaged_row = packaged_table.loc[key].to_dict()
        for row in (regenerated_row, packaged_row):
            row["T_min"], row["T_max"] = key[1:]
        for column in packaged_table.columns:
            if column in build_gas_tables.SOURCE_VALIDITY_COLUMNS:
                continue
            if column not in fit_columns:
                assert regenerated_row[column] == packaged_row[column]
        _assert_fit_gibbs_matches(
            _condensate_gibbs, packaged_row, regenerated_row
        )


def test_omitted_source_data_does_not_assign_a_source_liquid_marker(
    tmp_path: Path,
) -> None:
    gas_csv = tmp_path / "gas.csv"
    gas_csv.write_text("species_name,Ref,T_min,T_max\n", encoding="utf-8")
    condensate_csv = tmp_path / "condensate.csv"
    condensate_csv.write_text(
        "species_name,Ref,T_min,T_max\nX(l),X-001,1200,2000\n",
        encoding="utf-8",
    )
    provenance_path = tmp_path / "provenance.yaml"
    provenance_path.write_text(
        yaml.safe_dump({
            "rows": [{
                "table": "condensate",
                "species_name": "X(l)",
                "runtime_ref": "X-001",
                "table_id": "X-001",
                "source_path": "data-src/janaf/X-001.yaml",
                "method": "fitted",
                "T_range_K": [1200, 2000],
            }],
        }),
        encoding="utf-8",
    )
    markers = {
        "X(l)": {
            "table_id": "X-001",
            "fusion_temperature_K": 1500.0,
            "glass_join_temperature_K": None,
        }
    }

    validity = build_gas_tables.build_source_liquid_validity_rows(
        gas_csv,
        condensate_csv,
        provenance_path=provenance_path,
        markers=markers,
    )

    row = validity[f"condensate:{condensate_csv.resolve()}"][0]
    assert row is None


def test_source_validity_columns_match_vendored_tables(tmp_path: Path) -> None:
    gas_copy = tmp_path / "gas-shomate.csv"
    condensate_copy = tmp_path / "condensate.csv"
    legacy_copy = tmp_path / "condensate-feo-janaf-legacy.csv"
    published_copy = tmp_path / "published" / "condensate.csv"
    published_copy.parent.mkdir()
    gas_copy.write_bytes((GAS_DATA / "gas-shomate.csv").read_bytes())
    condensate_copy.write_bytes((GAS_DATA / "condensate.csv").read_bytes())
    legacy_copy.write_bytes((GAS_DATA / "condensate-feo-janaf-legacy.csv").read_bytes())
    published_copy.write_bytes(
        (ROOT / "src/openimcc/data/packs/sf04-published/condensate.csv").read_bytes()
    )
    markers = build_gas_tables.build_source_liquid_markers(JANAF_DATA)
    validity = build_gas_tables.build_source_liquid_validity_rows(
        gas_copy,
        condensate_copy,
        markers=markers,
        additional_condensate_csvs=(legacy_copy, published_copy),
    )
    build_gas_tables.write_source_validity_columns(gas_copy, validity, phase="gas")
    build_gas_tables.write_source_validity_columns(condensate_copy, validity, phase="condensate")
    build_gas_tables.write_source_validity_columns(legacy_copy, validity, phase="condensate")
    build_gas_tables.write_source_validity_columns(published_copy, validity, phase="condensate")
    assert gas_copy.read_bytes() == (GAS_DATA / "gas-shomate.csv").read_bytes()
    promoted_species = {"SiO2(l)", "Na2O(l)"}
    with condensate_copy.open(newline="", encoding="utf-8") as handle:
        rewritten_condensate = list(csv.DictReader(handle))
    with (GAS_DATA / "condensate.csv").open(newline="", encoding="utf-8") as handle:
        packaged_condensate = list(csv.DictReader(handle))
    assert [row for row in rewritten_condensate if row["species_name"] not in promoted_species] == [
        row for row in packaged_condensate if row["species_name"] not in promoted_species
    ]
    with legacy_copy.open(newline="", encoding="utf-8") as handle:
        rewritten_legacy = list(csv.DictReader(handle))
    with (GAS_DATA / "condensate-feo-janaf-legacy.csv").open(
        newline="", encoding="utf-8"
    ) as handle:
        packaged_legacy = list(csv.DictReader(handle))
    assert [row for row in rewritten_legacy if row["species_name"] not in promoted_species] == [
        row for row in packaged_legacy if row["species_name"] not in promoted_species
    ]
    assert all(
        row["validity_kind"] == "none"
        for row in rewritten_legacy
        if row["Ref"] in {"Na-013", "O-038"}
    )
    with published_copy.open(newline="", encoding="utf-8-sig") as handle:
        rewritten_published = list(csv.DictReader(handle))
    with (ROOT / "src/openimcc/data/packs/sf04-published/condensate.csv").open(
        newline="", encoding="utf-8-sig"
    ) as handle:
        packaged_published = list(csv.DictReader(handle))
    assert [row for row in rewritten_published if row["Ref"] != "Na-013"] == [
        row for row in packaged_published if row["Ref"] != "Na-013"
    ]
    assert all(
        row["validity_kind"] == "none"
        for row in rewritten_published
        if row["Ref"] == "Na-013"
    )
    with published_copy.open(newline="", encoding="utf-8-sig") as handle:
        published_k2o = next(
            row for row in csv.DictReader(handle) if row["species_name"] == "K2O(l)"
        )
    assert published_k2o["Ref"] == "LAM1984"
    assert published_k2o["validity_kind"] == "none"


def _shomate_g(row: dict[str, str], T: float) -> float:
    A, B, C, D, E, F, G, H = (float(row[key]) for key in "ABCDEFGH")
    t = T / 1000.0
    enthalpy = A * t + B * t**2 / 2 + C * t**3 / 3 + D * t**4 / 4 - E / t + F - H
    entropy = A * math.log(t) + B * t + C * t**2 / 2 + D * t**3 / 3 - E / (2 * t**2) + G
    return enthalpy * 1000.0 - T * entropy


def _assert_fit_gibbs_matches(evaluator, packaged: dict, generated: dict) -> None:
    t_min = float(packaged["T_min"])
    t_max = float(packaged["T_max"])
    temperatures = [t_min, *np.arange(t_min + 10.0, t_max, 10.0), t_max]
    # 0.2/(R*T*ln 10) is 7e-6 dex at 1200 K (3e-6 near 2500 K), well below
    # the 1–10 J/mol source-node gates while allowing NumPy/BLAS fit drift.
    for temperature in temperatures:
        assert abs(
            evaluator(packaged, temperature) - evaluator(generated, temperature)
        ) <= 0.2


def _condensate_gibbs(row: dict, temperature: float) -> float:
    columns = ("dG_A", "dG_B", "dG_C", "dG_D", "dG_E", "dH298_R")
    return _lamor_gibbs(
        temperature, pd.Series({column: float(row[column]) for column in columns})
    )


_CONDENSATE_EXPECTED = {
    "MgO(l)": (3100, 3500, -72.34, -0.804, 5.1067, -0.3615, 0.0, 0.0, "LAM1987"),
    "CaO(l)": (2900, 3800, -76.384, 0.924, 5.922, -0.7316, 0.0436, 0.0, "LAM1987"),
    "Al2O3(l)": (
        2327,
        3000,
        -201.54,
        232.345,
        -336.622,
        193.672,
        -48.1032,
        4.4461,
        "LAM1987",
    ),
    "SiO2(l)": (1996, 3000, -109.53, 2.12, 7.6492, -1.2588, 0.0998, 0.0, "LAM1987"),
    "SiO2(cr)": (1000, 1996, -109.53, 1.937, 8.59, -1.935, 0.225, 0.0, "LAM1987"),
    "Na2O(l)": (
        1500,
        3000,
        -44.8427056720216,
        5.80795016652333,
        15.2327690696853,
        -4.31343306861092,
        0.775422945866502,
        -0.0603564181113987,
        "Na-013",
    ),
    "K2O(l)": (1190, 3000, -43.58, 0.8, 18.889, -4.532, 0.467, 0.0, "LAM1984"),
    "FeO(l)": (1000, 5000, -30.01, 6.72, 6.588, -1.248, 0.150, -0.007697, "JANAF"),
    # Fitted by tools/build_gas_tables.py from JANAF O-044, not transcribed.
    "TiO2(l)": (
        1500,
        3000,
        -107.530100389706,
        6.93000608750468,
        6.19040408780147,
        -0.261882901980972,
        -0.134854424412715,
        0.0206704756752248,
        "O-044",
    ),
    # Fitted by tools/build_gas_tables.py from JANAF Cr-015's liquid branch;
    # transition markers are excluded rather than assigned a phase branch.
    "Cr2O3(l)": (
        1900,
        3000,
        -122.483081203024,
        12.1759221002617,
        11.862649354979,
        -1.6559818331697,
        0.117461993463336,
        -0.0004825006213904,
        "Cr-015",
    ),
    "V2O3(l)": (
        1700,
        3000,
        -131.464178771295,
        12.6885774332175,
        15.8920275807616,
        -3.31219814257183,
        0.45557724894072,
        -0.027915035621767,
        "O-063",
    ),
    "NbO2(l)": (
        1500,
        3000,
        -85.4982495755085,
        7.184739151057,
        9.85735655010328,
        -2.11399649945409,
        0.297926897960544,
        -0.0186305252415757,
        "Nb-013",
    ),
}


def test_sf04_condensate_rows_match_the_current_published_coefficients(
    sf04_gas_pack,
) -> None:
    table = sf04_gas_pack.oxide_df
    original_rows = set(table.index) - {"Li2O(l)", "Rb2O(l)", "PbO(l)"}
    assert original_rows == set(_CONDENSATE_EXPECTED)
    for species, expected in _CONDENSATE_EXPECTED.items():
        actual = table.loc[species]
        if isinstance(actual, pd.DataFrame):
            actual = actual.loc[actual["T_min"].astype(int) == expected[0]].iloc[0]
        assert (int(actual["T_min"]), int(actual["T_max"])) == expected[:2]
        for column, value in zip(
            ("dH298_R", "dG_A", "dG_B", "dG_C", "dG_D", "dG_E"),
            expected[2:8],
        ):
            assert actual[column] == value
        assert actual["Ref"] == expected[8]

    na_rows = table.loc["Na2O(l)"]
    na_low = na_rows.loc[na_rows["T_min"].astype(int) == 1200].iloc[0]
    assert (int(na_low["T_min"]), int(na_low["T_max"])) == (1200, 1500)
    assert tuple(
        na_low[column]
        for column in ("dH298_R", "dG_A", "dG_B", "dG_C", "dG_D", "dG_E")
    ) == (
        -44.8427056720216,
        5.37629004861128,
        15.9145037641667,
        -4.57747615825875,
        0.726170803003458,
        -0.0269424627020659,
    )
    assert na_low["Ref"] == "Na-013"


@pytest.mark.slow
def test_v2o3_refit_changes_only_its_outputs_and_uses_liquid_boundary(
    packaged_gas_pack,
) -> None:
    from openimcc.gas import _oxide_row_for_T, evaluate_gas

    pack = packaged_gas_pack
    v_rows = pack.oxide_df.loc["V2O3(l)"]
    high = v_rows.loc[v_rows["T_min"].astype(int) == 1700].iloc[0].copy()
    continuation = v_rows.loc[v_rows["T_min"].astype(int) == 1200].iloc[0].copy()
    for column, value in zip(
        ("T_min", "T_max", "dH298_R", "dG_A", "dG_B", "dG_C", "dG_D", "dG_E"),
        (
            1500,
            3000,
            -131.464178771295,
            12.7984408682205,
            15.7012635413964,
            -3.18957608585823,
            0.420979101959005,
            -0.0242973638300596,
        ),
    ):
        high[column] = value
    for column, value in zip(
        ("dG_A", "dG_B", "dG_C", "dG_D", "dG_E"),
        (
            15.4402114184811,
            9.2801679295331,
            2.67493200070515,
            -1.96286143257697,
            0.339268872704154,
        ),
    ):
        continuation[column] = value
    continuation["T_max"] = 1500
    old_rows = pd.DataFrame(
        [high, continuation], index=["V2O3(l)", "V2O3(l)"]
    )
    old_pack = replace(
        pack,
        oxide_df=pd.concat(
            [pack.oxide_df.drop(index="V2O3(l)"), old_rows]
        ),
    )

    assert _oxide_row_for_T(pack.oxide_df, "V2O3(l)", 1699.9)["T_min"] == 1200
    assert _oxide_row_for_T(pack.oxide_df, "V2O3(l)", 1700.0)["T_min"] == 1700
    # Crystal rows keep their phase suffix and are not parent activity keys.
    activities = {
        str(name).removesuffix("(l)"): 1.0e-3
        for name in pack.oxide_df.index.unique()
        if str(name).endswith("(l)")
    }
    v_channels = {"V", "VO", "VO2"}
    changed_v_temperatures = (1500.0, 1600.0, 1699.0, 1700.0, 2000.0, 3000.0)
    for temperature in range(1500, 3001):
        old = evaluate_gas(activities, temperature, 1.0e-8, old_pack)
        new = evaluate_gas(activities, temperature, 1.0e-8, pack)
        assert set(old) == set(new)
        unchanged = set(old) - v_channels
        assert all(old[name] == new[name] for name in unchanged)
        assert {
            name: old.domain_flags[name] for name in unchanged
        } == {
            name: new.domain_flags[name] for name in unchanged
        }
        if temperature in changed_v_temperatures:
            assert any(old[name] != new[name] for name in v_channels)


def test_lamoreaux_al2o3_condensate_matches_its_source_cells(sf04_gas_pack) -> None:
    """Pin the remaining corrected LH87 liquid row to its source cells."""
    rows = sf04_gas_pack.oxide_df
    al = rows.loc["Al2O3(l)"]
    assert tuple(
        float(al[key])
        for key in ("dH298_R", "dG_A", "dG_B", "dG_C", "dG_D", "dG_E")
    ) == (
        -201.54,
        232.345,
        -336.622,
        193.672,
        -48.1032,
        4.4461,
    )
    assert (int(al["T_min"]), int(al["T_max"])) == (2327, 3000)


def test_corrected_al2o3_liquid_matches_janaf_al100(sf04_gas_pack) -> None:
    """Corrected LH87 liquid G_app agrees with independent JANAF Al-100."""
    from openimcc.gas import _lamor_gibbs

    row = sf04_gas_pack.oxide_df.loc["Al2O3(l)"]
    source_rows = [
        source
        for source in _complete_rows("Al-100")
        if 2600.0 <= source["temperature"] <= 3000.0
    ]
    assert [source["temperature"] for source in source_rows] == [
        2600.0,
        2700.0,
        2800.0,
        2900.0,
        3000.0,
    ]
    for source in source_rows:
        assert abs(
            _lamor_gibbs(source["temperature"], row)
            - _source_g_app_from_row("Al-100", source)
        ) / 1000.0 < 0.5


def test_nb_low_condensate_interval_uses_liquid_rows_and_keeps_seam(
    packaged_gas_pack,
) -> None:
    from openimcc.gas import _lamor_gibbs, _oxide_row_for_T

    pack = packaged_gas_pack
    rows = pack.oxide_df.loc[["NbO2(l)"]]
    low = rows.loc[rows["T_min"].astype(float) == 1200.0].iloc[0]
    high = rows.loc[rows["T_min"].astype(float) == 1500.0].iloc[0]
    source_rows = [
        row
        for row in _complete_rows("Nb-013")
        if 1100.0 <= row["temperature"] <= 1500.0
        and row["temperature"] not in _ambiguous_temperatures("Nb-013")
    ]
    assert [row["temperature"] for row in source_rows] == [
        1100.0,
        1200.0,
        1300.0,
        1400.0,
        1500.0,
    ]
    assert all(row["heat_capacity"] == 94.14 for row in source_rows)
    residuals = [
        abs(_lamor_gibbs(row["temperature"], low) - _source_g_app_from_row("Nb-013", row))
        for row in source_rows
    ]
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    low_provenance = next(
        row
        for row in provenance["rows"]
        if row["table"] == "condensate"
        and row["species_name"] == "NbO2(l)"
        and row["T_range_K"] == [1200, 1500]
    )
    assert max(residuals) == pytest.approx(
        _fit_residual_metric(low_provenance, "max_residual_J_per_mol"), abs=1.0e-6
    )
    assert max(residuals) < 1.0e-5
    for temperature in (1100.0, 1199.9):
        selected = _oxide_row_for_T(
            pack.oxide_df, "NbO2(l)", temperature, allow_extrapolation=True
        )
        assert int(selected["T_min"]) == 1200
        if temperature == 1100.0:
            source = next(row for row in source_rows if row["temperature"] == 1100.0)
            assert _lamor_gibbs(temperature, selected) == pytest.approx(
                _source_g_app_from_row("Nb-013", source), abs=1.0e-8
            )
    seam_log10 = (
        _lamor_gibbs(1500.0, low) - _lamor_gibbs(1500.0, high)
    ) / (R_J_MOL_K * 1500.0 * math.log(10.0))
    assert abs(seam_log10) < 0.001
    assert int(_oxide_row_for_T(pack.oxide_df, "NbO2(l)", 1499.9)["T_min"]) == 1200
    assert int(_oxide_row_for_T(pack.oxide_df, "NbO2(l)", 1500.0)["T_min"]) == 1500


def test_mgo_cao_and_sio_standard_uncertainties_are_provenanced() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    records = provenance["rows"]

    expected_oxide_bands = (
        ("MgO(l)", (1800, 2200), {1873: 5300, 1973: 4700, 2069: 4200}),
        (
            "CaO(l)", (1800, 2200),
            {1823: 5100, 1873: 4800, 1973: 4200, 2073: 3600},
        ),
    )
    for species, temperature_range, expected in expected_oxide_bands:
        record = next(
            row for row in records
            if row["table"] == "condensate"
            and row["species_name"] == species
            and row["T_range_K"] == list(temperature_range)
        )
        band = record["accuracy_band"]
        assert band["unit"] == "J mol^-1"
        assert band["value"]["values_J_per_mol"] == expected
        assert record["band_basis"]["kind"] == "source_uncertainty"
    cao = next(
        row for row in records
        if row["table"] == "condensate"
        and row["species_name"] == "CaO(l)"
        and row["T_range_K"] == [1800, 2200]
    )
    assert cao["accuracy_band"]["value"]["one_sided"] is True
    assert "smaller" in cao["accuracy_band"]["value"]["direction"]

    expected_sio_bands = (
        (None, [1500, 3000], {1500: 8400, 3000: 8400}),
        (2, [500, 1500], {500: 8400, 1500: 8400}),
    )
    for interval, temperature_range, expected in expected_sio_bands:
        record = next(
            row for row in records
            if row["table"] == "gas"
            and row["species_name"] == "SiO(g)"
            and row.get("T_interval") == interval
            and row["T_range_K"] == temperature_range
        )
        band = record["accuracy_band"]
        assert band["unit"] == "J mol^-1"
        assert band["value"]["values_J_per_mol"] == expected
        assert record["band_basis"]["kind"] == "source_uncertainty"


@pytest.mark.slow
def test_constant_cp_supercooled_rows_are_generated_and_provenanced(
    tmp_path: Path,
    check_fit_pins: bool,
) -> None:
    default_generated = {
        (
            row["species_name"],
            int(float(row["T_min"])),
            int(float(row["T_max"])),
        ): row
        for row in build_gas_tables.build_condensate_rows(JANAF_DATA)
        if row["Ref"].endswith(build_gas_tables.SUPERCOOLED_LIQUID_REF_SUFFIX)
        and row["species_name"] not in {"SnO(l)"} | set(
            build_gas_tables.PACK_REFERENCE_LIQUIDS
        )
    }
    datasets = (
        (
            default_generated,
            pd.read_csv(
                GAS_DATA / "condensate.csv", dtype=str, keep_default_na=False
            ),
            yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8")),
                build_gas_tables.SUPERCOOLED_LIQUID_SOURCES,
            {
                "TiO2(l)", "Cr2O3(l)", "V2O3(l)",
                "MgO(l)", "CaO(l)",
                "Ga2O3(l)", "GeO2(l)", "In2O3(l)", "Sc2O3(l)", "UO2(l)",
                "BeO(l)",
            },
        ),
    )
    default_copy = tmp_path / "default-condensate.csv"
    default_copy.write_bytes((GAS_DATA / "condensate.csv").read_bytes())
    build_gas_tables.merge_condensate_csv(
        build_gas_tables.build_condensate_rows(JANAF_DATA), default_copy
    )
    regenerated_table = pd.read_csv(default_copy, dtype=str, keep_default_na=False)
    packaged_table = pd.read_csv(
        GAS_DATA / "condensate.csv", dtype=str, keep_default_na=False
    )
    assert regenerated_table.columns.tolist() == packaged_table.columns.tolist()
    assert len(regenerated_table) == len(packaged_table)
    row_key = ["species_name", "T_min", "T_max"]
    regenerated_table = regenerated_table.set_index(row_key).sort_index()
    packaged_table = packaged_table.set_index(row_key).sort_index()
    assert regenerated_table.index.equals(packaged_table.index)
    fit_columns = {f"dG_{coefficient}" for coefficient in "ABCDE"}
    for key in packaged_table.index:
        regenerated_row = regenerated_table.loc[key].to_dict()
        packaged_row = packaged_table.loc[key].to_dict()
        for row in (regenerated_row, packaged_row):
            row["T_min"], row["T_max"] = key[1:]
        for column in packaged_table.columns:
            if (
                column not in fit_columns
                and column not in build_gas_tables.SOURCE_VALIDITY_COLUMNS
            ):
                assert regenerated_row[column] == packaged_row[column]
        _assert_fit_gibbs_matches(
            _condensate_gibbs, packaged_row, regenerated_row
        )
    for generated, packaged, provenance, sources, expected_species in datasets:
        provenance_rows = {
            (row["species_name"], *row["T_range_K"]): row
            for row in provenance["rows"]
            if row["table"] == "condensate"
            and row.get("extrapolation") is True
            and row.get("authority") in {"janaf_fitted", "nasa_glenn_fitted"}
            and row["species_name"] not in {"SnO(l)", "MoO3(l)"} | set(
                build_gas_tables.PACK_REFERENCE_LIQUIDS
            )
        }
        assert {key[0] for key in generated} == expected_species
        assert set(provenance_rows) == set(generated)

    for generated, packaged, provenance, sources, _ in datasets:
        provenance_rows = {
            (row["species_name"], *row["T_range_K"]): row
            for row in provenance["rows"]
            if row["table"] == "condensate"
            and row.get("extrapolation") is True
            and row.get("authority") in {"janaf_fitted", "nasa_glenn_fitted"}
            and row["species_name"] not in {"SnO(l)", "MoO3(l)"} | set(
                build_gas_tables.PACK_REFERENCE_LIQUIDS
            )
        }
        for key, fitted in generated.items():
            species, T_min, T_max = key
            packaged_row = packaged.loc[
                (packaged["species_name"] == species)
                & (packaged["Ref"] == fitted["Ref"])
                & (packaged["T_min"].astype(float) == T_min)
                & (packaged["T_max"].astype(float) == T_max)
            ].iloc[0]
            fit_columns = {f"dG_{coefficient}" for coefficient in "ABCDE"}
            for column in build_gas_tables.CONDENSATE_COLUMNS[:14]:
                if column not in fit_columns:
                    assert str(packaged_row[column]) == fitted[column]
            _assert_fit_gibbs_matches(_condensate_gibbs, packaged_row, fitted)
            entry = provenance_rows[key]
            if entry["authority"] == "nasa_glenn_fitted":
                table_config = next(
                    item
                    for item in build_gas_tables.TRACE_NASA_CONDENSATE_SOURCES
                    if item[0] == species
                )
                source_t0 = table_config[6]
                source_path = ROOT / entry["source_path"]
                source = build_gas_tables._load_record(source_path)
                source_at_t0 = build_gas_tables._nasa7_properties(
                    source, source_t0
                )
                source_cp = R_J_MOL_K * source_at_t0["cp_R"]
                assert source["phase"] in {"liquid", "L"}
                assert source_path.is_file()
                assert entry["source_sha256"] == hashlib.sha256(
                    source_path.read_bytes()
                ).hexdigest()
                assert entry["method"] == (
                    "generated_constant_cp_extrapolation_fit"
                )
                assert entry["source_data"] is False
                assert entry["T_range_K"] == [T_min, T_max]
                assert entry["T0_K"] == source_t0
                assert entry["Cp_l_J_molK"] == pytest.approx(
                    source_cp, abs=1e-12
                )
                if check_fit_pins:
                    assert _fit_residual_metric(entry, "max_residual_J_per_mol") == pytest.approx(
                        float(fitted["_max_residual_J_per_mol"]), abs=1e-8
                    )
                assert "NASA pure-liquid standard state at 1 atm" in entry["note"]
                continue
            source = _record(entry["table_id"])
            table_config = next(item for item in sources if item[0] == species)
            anchor = next(
                row
                for row in source["table"]["values"]
                if float(row["temperature"]["value"]) == table_config[-2]
            )
            anchor_row = next(
                row
                for row in _complete_rows(entry["table_id"])
                if row["temperature"] == table_config[-2]
            )
            liquid_nodes = [
                row
                for row in _complete_rows(entry["table_id"])
                if table_config[-2] <= row["temperature"] <= 3000.0
            ]
            expected_source_path = f"data-src/janaf/{entry['table_id']}.yaml"
            expected_source_sha256 = hashlib.sha256(
                (ROOT / expected_source_path).read_bytes()
            ).hexdigest()
            cp = float(anchor["heat_capacity"]["value"])
            assert entry["source_path"] == expected_source_path
            assert entry["source_sha256"] == expected_source_sha256
            assert entry["method"] == "generated_constant_cp_extrapolation_fit"
            assert entry["authority"] == "janaf_fitted"
            assert entry["T_range_K"] == [T_min, T_max]
            assert entry["T0_K"] == table_config[-2]
            assert entry["Cp_l_J_molK"] == cp
            if check_fit_pins:
                assert _fit_residual_metric(entry, "max_residual_J_per_mol") == pytest.approx(
                    float(fitted["_max_residual_J_per_mol"]), abs=1e-8
                )
            if T_min == 1200:
                assert entry["uncertainty"]["delta_Cp_fraction"] == 0.1
                assert entry["uncertainty"]["scenario_only"] is True
                delta_cp = entry["uncertainty"]["delta_Cp_J_molK"]
                endpoints = (1200.0, float(table_config[-2]))
                delta_g = [
                    delta_cp
                    * (
                        (temperature - table_config[-2])
                        - temperature * math.log(temperature / table_config[-2])
                    )
                    for temperature in endpoints
                ]
                delta_log10_k = [
                    abs(value) / (R_J_MOL_K * temperature * math.log(10.0))
                    for value, temperature in zip(delta_g, endpoints)
                ]
                assert entry["uncertainty"]["max_abs_delta_G_J_per_mol"] == pytest.approx(
                    max(map(abs, delta_g)), abs=1e-9
                )
                assert entry["uncertainty"]["max_abs_delta_log10_K"] == pytest.approx(
                    max(delta_log10_k), abs=1e-12
                )

            for node in liquid_nodes:
                temperature = node["temperature"]
                assert node["heat_capacity"] == cp
                assert node["enthalpy_increment"] == pytest.approx(
                    anchor_row["enthalpy_increment"]
                    + cp * (temperature - table_config[-2]) / 1000.0,
                    abs=0.001,
                )
                assert node["entropy"] == pytest.approx(
                    anchor_row["entropy"]
                    + cp * math.log(temperature / table_config[-2]),
                    abs=0.001,
                )


def _assert_snol_constant_cp_continuation_uses_the_nasa_liquid_anchor() -> None:
    pack = load_gas_datapack(oxide_path=LEGACY_JANAF_CONDENSATE)
    generated = next(
        row
        for row in build_gas_tables.build_condensate_rows(JANAF_DATA)
        if row["species_name"] == "SnO(l)"
        and row["Ref"].endswith(build_gas_tables.SUPERCOOLED_LIQUID_REF_SUFFIX)
    )
    packaged = pack.oxide_df.loc["SnO(l)"]
    packaged = packaged.loc[packaged["Ref"] == generated["Ref"]].iloc[0]
    record = _nasa_record("NG-1848")
    anchor_temperature = 1250.0
    properties = build_gas_tables._nasa7_properties(record, anchor_temperature)
    cp = R_J_MOL_K * properties["cp_R"]
    reference = float(record["delta_f_H_298_15"]["value"])
    anchor_h = (
        R_J_MOL_K * anchor_temperature * properties["h_rt"] - reference
    ) / 1000.0
    anchor_s = R_J_MOL_K * properties["s_R"]
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    row = next(
        item
        for item in provenance["rows"]
        if item["table"] == "condensate"
        and item["species_name"] == "SnO(l)"
        and item.get("extrapolation") is True
    )
    source_path = NASA_DATA / "NG-1848.json"
    assert row["table_id"] == "NG-1848"
    assert row["source_path"] == "data-src/nasa-glenn/NG-1848.json"
    assert row["source_sha256"] == hashlib.sha256(source_path.read_bytes()).hexdigest()
    assert row["source_locator"] == "thermo.inp lines 14618-14622"
    assert row["authority"] == "nasa_glenn_fitted"
    assert row["method"] == "generated_constant_cp_extrapolation_fit"
    assert row["T0_K"] == anchor_temperature
    assert row["Cp_l_J_molK"] == pytest.approx(cp)
    assert row["T_range_K"] == [1200, 1250]
    residuals = []
    for temperature in (1200.0, 1250.0):
        enthalpy_increment = anchor_h + cp * (temperature - anchor_temperature) / 1000.0
        entropy = anchor_s + cp * math.log(temperature / anchor_temperature)
        source_g = reference + enthalpy_increment * 1000.0 - temperature * entropy
        residuals.append(abs(_lamor_gibbs(float(temperature), packaged) - source_g))
    assert max(residuals) < 10.0
    assert float(generated["_max_residual_J_per_mol"]) == pytest.approx(
        _fit_residual_metric(row, "max_residual_J_per_mol"), abs=1e-6
    )


@pytest.mark.slow
def test_every_constant_cp_continuation_preserves_cp_and_the_seam(
    packaged_gas_pack,
) -> None:
    """Continuation fits preserve their source Cp, H/S/G anchors, and seams.

    The Shomate Gibbs polynomial implies Cp/R = 2*B*tau + 6*C*tau^2 +
    12*D*tau^3 + 20*E*tau^4. Its entropy is R*(P + tau*P'). The fit fixes
    Gibbs and entropy at each generated interval's upper endpoint; comparison
    with the adjacent fit also bounds its published seam error.
    """
    from openimcc.gas import _lamor_gibbs

    pack = packaged_gas_pack
    generated_rows = [
        row
        for row in build_gas_tables.build_condensate_rows(JANAF_DATA)
        if row["Ref"].endswith(build_gas_tables.SUPERCOOLED_LIQUID_REF_SUFFIX)
        and row["species_name"] not in build_gas_tables.PACK_REFERENCE_LIQUIDS
    ]

    def entropy(row, temperature: float) -> float:
        tau = temperature / 1000.0
        coefficients = [float(row[f"dG_{key}"]) for key in "ABCDE"]
        polynomial = sum(value * tau**power for power, value in enumerate(coefficients))
        derivative = sum(
            power * coefficients[power] * tau ** (power - 1)
            for power in range(1, 5)
        )
        return R_J_MOL_K * (polynomial + tau * derivative)

    def cp_at(row, temperature: float) -> float:
        tau = temperature / 1000.0
        return R_J_MOL_K * sum(
            float(row[f"dG_{key}"]) * term
            for key, term in (
                ("B", 2.0 * tau), ("C", 6.0 * tau**2),
                ("D", 12.0 * tau**3), ("E", 20.0 * tau**4),
            )
        )

    # The existing In2O3 row is the largest at 7.258 J/(mol K).
    maximum_cp_error_J_molK = 8.0

    for generated in generated_rows:
        species = generated["species_name"]
        rows = pack.oxide_df.loc[species]
        continuation = rows.loc[
            (rows["Ref"] == generated["Ref"])
            & (rows["T_min"].astype(float) == float(generated["T_min"]))
            & (rows["T_max"].astype(float) == float(generated["T_max"]))
        ].iloc[0]
        anchor_cp = float(generated["_Cp_l_J_molK"])
        temperatures = np.linspace(
            float(continuation["T_min"]), float(continuation["T_max"]), 1001
        )
        max_cp_error = 0.0
        for temperature in temperatures:
            tau = float(temperature) / 1000.0
            b, c, d, e = (
                float(continuation[f"dG_{key}"]) for key in "BCDE"
            )
            implied_cp = R_J_MOL_K * (
                2.0 * b * tau + 6.0 * c * tau**2
                + 12.0 * d * tau**3 + 20.0 * e * tau**4
            )
            max_cp_error = max(max_cp_error, abs(implied_cp - anchor_cp))
        assert max_cp_error <= maximum_cp_error_J_molK, (
            species,
            float(continuation["T_min"]),
            float(continuation["T_max"]),
            max_cp_error,
        )

        # These new low rows are constrained to the adjacent published row at
        # 1200 K in G and Cp. Their separate source-fit objective does not pin
        # entropy or the original distant liquid anchor.
        if float(continuation["T_min"]) == 1000.0:
            seam = float(continuation["T_max"])
            adjacent = rows.loc[rows["T_min"].astype(float) == seam].iloc[0]
            assert abs(
                _lamor_gibbs(seam, continuation)
                - _lamor_gibbs(seam, adjacent)
            ) <= 1.0e-5
            assert abs(cp_at(continuation, seam) - cp_at(adjacent, seam)) <= 1.0e-5
            continue

        source_anchor_temperature = float(generated["_T0_K"])
        anchor_temperature = float(generated["T_max"])
        cp = float(generated["_Cp_l_J_molK"])
        anchor_g = (
            float(generated["_anchor_H_J_per_mol"])
            + cp * (anchor_temperature - source_anchor_temperature)
            - anchor_temperature
            * (
                float(generated["_anchor_S_J_molK"])
                + cp * math.log(anchor_temperature / source_anchor_temperature)
            )
        )
        anchor_s = float(generated["_anchor_S_J_molK"]) + cp * math.log(
            anchor_temperature / source_anchor_temperature
        )
        anchor_h = anchor_g + anchor_temperature * anchor_s
        fitted_g = _lamor_gibbs(anchor_temperature, continuation)
        fitted_s = entropy(continuation, anchor_temperature)
        fitted_h = fitted_g + anchor_temperature * fitted_s
        assert fitted_g == pytest.approx(anchor_g, abs=0.02), species
        # These continuation polynomials are accepted by the <10 J/mol
        # Gibbs-node gate; derivative entropy/enthalpy do not fit exactly.
        entropy_tolerance = (
            0.2 if species in {"Sc2O3(l)", "UO2(l)"} else 2e-5
        )
        assert fitted_s == pytest.approx(anchor_s, abs=entropy_tolerance), species
        h_tolerance = 0.03 + anchor_temperature * entropy_tolerance
        assert fitted_h == pytest.approx(anchor_h, abs=h_tolerance), species

        seam = float(continuation["T_max"])
        adjacent_rows = rows.loc[rows["T_min"].astype(float) == seam]
        if adjacent_rows.empty:
            assert seam == 3000.0
            continue
        adjacent = adjacent_rows.iloc[0]
        assert abs(_lamor_gibbs(seam, continuation) - _lamor_gibbs(seam, adjacent)) <= 30.0
        assert abs(entropy(continuation, seam) - entropy(adjacent, seam)) <= 1.3
    _assert_snol_constant_cp_continuation_uses_the_nasa_liquid_anchor()


def test_cu020_malformed_1600_row_is_excluded_from_the_fit() -> None:
    parsed = build_gas_tables._janaf_text_source_rows(JANAF_DATA, "Cu-020")
    assert 1600.0 not in parsed
    fit_nodes = [
        float(temperature)
        for temperature in np.arange(1500.0, 2000.1, 100.0)
    ]
    assert [temperature for temperature in fit_nodes if temperature in parsed] == [
        1500.0, 1700.0, 1800.0, 1900.0, 2000.0
    ]


def _assert_nasa_anchored_rows_match_direct_card_evaluation(packaged_gas_pack) -> None:
    """NASA-anchored rows match direct card G; all other NASA sources are listed."""
    from openimcc.gas import _lamor_gibbs

    pack = packaged_gas_pack
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    def row_key(record):
        return (
            record["table"], record["species_name"], tuple(record["T_range_K"])
        )

    # Independent formation/entropy anchors intentionally override the NASA
    # card's absolute G while retaining its thermal shape.
    NASA_ANCHORED_ROW_EXCLUSIONS = {
        ("gas", "Na2O(g)", (1500, 3000)): "LH84 provides the anchors; NASA supplies Cp(T).",
        ("gas", "Na2O(g)", (500, 1500)): "LH84 provides the anchors; NASA supplies Cp(T).",
        ("gas", "K2O(g)", (1500, 3000)): "LH84 provides the anchors; NASA supplies Cp(T).",
        ("gas", "K2O(g)", (500, 1500)): "LH84 provides the anchors; NASA supplies Cp(T).",
        ("condensate", "PbO(l)", (1500, 1530)): "JANAF anchors the NASA tail at 2500 K.",
        ("condensate", "PbO(l)", (1530, 3000)): "JANAF anchors the NASA tail at 2500 K.",
        ("condensate", "Cu2O(l)", (2000, 2480)): "JANAF anchors the NASA tail at 2000 K.",
        ("condensate", "Cu2O(l)", (2480, 2500)): "JANAF anchors the NASA tail at 2000 K.",
        ("condensate", "Cu2O(l)", (2500, 3000)): "JANAF anchors the NASA tail at 2000 K.",
        ("condensate", "Ga2O3(l)", (1200, 2080)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "GeO2(l)", (1200, 1388)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "In2O3(l)", (1200, 2186)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "SnO(l)", (1200, 1250)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "Sc2O3(l)", (1200, 1402)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "Sc2O3(l)", (1402, 1500)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "Sc2O3(l)", (1500, 1894)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "Sc2O3(l)", (1894, 2000)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "Sc2O3(l)", (2000, 2500)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "Sc2O3(l)", (2500, 2598)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "Sc2O3(l)", (2598, 2762)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "UO2(l)", (1200, 1500)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "UO2(l)", (1500, 2000)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "UO2(l)", (2000, 2008)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "UO2(l)", (2008, 2492)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "UO2(l)", (2492, 2500)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "UO2(l)", (2500, 3000)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "BeO(l)", (1200, 1500)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "BeO(l)", (1500, 2000)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "BeO(l)", (2000, 2500)): "Generated constant-Cp continuation below the NASA liquid card.",
        ("condensate", "BeO(l)", (2500, 2851)): "Generated constant-Cp continuation below the NASA liquid card.",
    }
    # BeO(l) 2851-3000 K is tested against its card; only the four
    # sub-card intervals use the labelled continuation.
    nasa_sourced = {
        row_key(record): record
        for record in provenance["rows"]
        if record.get("authority") == "nasa_glenn_fitted"
        or "tail_source_path" in record
        or str(record.get("source_path", "")).startswith("data-src/nasa-glenn/")
    }
    checked = set(nasa_sourced) - set(NASA_ANCHORED_ROW_EXCLUSIONS)
    assert set(nasa_sourced) == checked | set(NASA_ANCHORED_ROW_EXCLUSIONS)
    for key in checked:
        record = nasa_sourced[key]
        assert record.get("source_path", "").startswith("data-src/nasa-glenn/")
        assert record["authority"].startswith("nasa_glenn_fitted")
        assert record["method"] == "fitted"
        assert record["table_id"].startswith("NG-")

    for record in provenance["rows"]:
        if row_key(record) not in checked:
            continue
        card_path = NASA_DATA / f"{record['table_id']}.json"
        card = build_gas_tables._load_record(card_path)
        lower, upper = map(float, record["T_range_K"])
        temperatures = tuple(
            lower + fraction * (upper - lower) for fraction in (0.15, 0.5, 0.85)
        )
        if record["table"] == "gas":
            row = _gas_row_for_interval(
                pack, record["species_name"].removesuffix("(g)"),
                int(record["T_interval"]),
            )
            fitted_g = lambda T: _janaf_gibbs(T, row)
        else:
            candidates = pack.oxide_df.loc[record["species_name"]]
            row = candidates.loc[candidates["T_min"].astype(float) == lower].iloc[0]
            fitted_g = lambda T: _lamor_gibbs(T, row)

        allowed = _fit_residual_metric(record, "max_residual_J_per_mol") + 10.0
        for temperature in temperatures:
            properties = build_gas_tables._nasa7_properties(card, temperature)
            if record["table_id"] in {
                "NG-0831", "NG-0832", "NG-0833", "NG-0834", "NG-1258"
            }:
                at_298 = build_gas_tables._nasa7_properties(card, 298.15)
                direct_g = (
                    float(card["delta_f_H_298_15"]["value"])
                    + R_J_MOL_K
                    * (temperature * properties["h_rt"] - 298.15 * at_298["h_rt"])
                    - temperature * R_J_MOL_K * properties["s_R"]
                )
            else:
                direct_g = R_J_MOL_K * temperature * (
                    properties["h_rt"] - properties["s_R"]
                )
            assert abs(fitted_g(temperature) - direct_g) <= allowed

    # The JANAF-anchored tails preserve NASA's H/S increments from their splice.
    for species, janaf_id, nasa_id, formula, splice in (
        ("PbO(l)", "O-007", "NG-1801", "PbO", 2500.0),
        ("Cu2O(l)", "Cu-020", "NG-1844", "Cu2O", 2000.0),
    ):
        source_rows, _reference = build_gas_tables._janaf_condensate_nasa_tail_rows(
            JANAF_DATA,
            NASA_DATA,
            janaf_id,
            nasa_id,
            nasa_formula=formula,
            anchor_temperature=splice,
        )
        card = _nasa_record(nasa_id)
        anchor = source_rows[splice]
        anchor_card = build_gas_tables._nasa7_properties(card, splice)
        for temperature, source in source_rows.items():
            if temperature < splice:
                continue
            card_values = build_gas_tables._nasa7_properties(card, temperature)
            expected_h_increment = R_J_MOL_K * (
                temperature * card_values["h_rt"]
                - splice * anchor_card["h_rt"]
            ) / 1000.0
            expected_s_increment = R_J_MOL_K * (
                card_values["s_R"] - anchor_card["s_R"]
            )
            assert source["enthalpy_increment"] - anchor["enthalpy_increment"] == pytest.approx(
                expected_h_increment, abs=1e-12
            )
            assert source["entropy"] - anchor["entropy"] == pytest.approx(
                expected_s_increment, abs=1e-12
            )


def _source_g_app_from_row(table_id: str, row: dict[str, float]) -> float:
    rows = _complete_rows(table_id)
    reference = next(
        row["formation_enthalpy"] for row in rows if row["temperature"] == 298.15
    )
    return (
        (reference + row["enthalpy_increment"]) * 1000.0
        - row["temperature"] * row["entropy"]
    )


def _reaction_source_series(
    species: str,
) -> tuple[int, float, list[float], list[float], list[float]]:
    parent, n_gas, n_o2 = _SF04_REACTIONS[species]
    species_id = GAS_TABLE_IDS[species]
    gas_rows = {row["temperature"]: row for row in _complete_rows(species_id)}
    oxygen_rows = {
        row["temperature"]: row for row in _complete_rows("O-029")
    }
    parent_id = PARENT_TABLE_IDS[parent] if parent else None
    parent_rows = (
        {row["temperature"]: row for row in _complete_rows(parent_id)}
        if parent_id
        else {}
    )
    common_temperatures = sorted(
        set(gas_rows)
        & set(oxygen_rows)
        & (set(parent_rows) if parent else set(gas_rows))
    )
    fit_t_min = max(
        build_gas_tables._FIT_T_MIN_BY_TABLE.get(
            species_id, build_gas_tables.FIT_T_MIN
        ),
        (
            build_gas_tables._FIT_T_MIN_BY_TABLE.get(
                parent_id, build_gas_tables.FIT_T_MIN
            )
            if parent_id
            else build_gas_tables.FIT_T_MIN
        ),
    )
    common_temperatures = [
        temperature
        for temperature in common_temperatures
        if fit_t_min
        <= temperature
        <= build_gas_tables._FIT_T_MAX_BY_TABLE.get(
            species_id, build_gas_tables.FIT_T_MAX
        )
        and temperature not in _ambiguous_temperatures(species_id)
        and temperature not in _ambiguous_temperatures("O-029")
        and (
            not parent_id
            or temperature not in _ambiguous_temperatures(parent_id)
        )
    ]
    independent_reactions = []
    source_parent_app = []
    for source_temperature in common_temperatures:
        gas_row = gas_rows[source_temperature]
        oxygen_row = oxygen_rows[source_temperature]
        parent_row = parent_rows[source_temperature] if parent_id else None
        if species.startswith("Cr"):
            # Cr's printed formation-Gibbs column carries a source-reference
            # offset from the apparent-Gibbs construction used by the fit.
            gas_g = _source_g_app_from_row(species_id, gas_row)
            oxygen_g = _source_g_app_from_row("O-029", oxygen_row)
            parent_g = (
                _source_g_app_from_row(parent_id, parent_row)
                if parent_row
                else 0.0
            )
            independent_reactions.append(n_gas * gas_g + n_o2 * oxygen_g - parent_g)
        else:
            independent_reactions.append(
                n_gas * gas_row["formation_gibbs_energy"] * 1000.0
                + n_o2 * oxygen_row["formation_gibbs_energy"] * 1000.0
                - (
                    parent_row["formation_gibbs_energy"] * 1000.0
                    if parent_row
                    else 0.0
                )
            )
        source_parent_app.append(
            _source_g_app_from_row(parent_id, parent_row) if parent_row else 0.0
        )
    return n_gas, n_o2, common_temperatures, independent_reactions, source_parent_app


def test_g2_reaction_convention_at_complete_janaf_nodes(packaged_gas_pack) -> None:
    """Check the gas convention only where every source table has a row.

    Premise: JANAF's formation-Gibbs column and the fitted apparent-Gibbs
    construction use the same elemental reference. Element-reference identity
    therefore cancels every balanced reaction's elemental baselines, leaving
    the fitted ``F - H°298`` offset, reference-state choice, and sign exposed.
    No interpolation is allowed here: both sides are evaluated at the same
    complete, non-ambiguous source node. Unit check: all values are J/mol.
    Sanity: a reference-state bias of 100 J/mol cannot hide behind a grid chord.
    """
    pack = packaged_gas_pack
    checked = 0
    maxima: dict[str, float] = {}
    for species in _SF04_REACTIONS:
        if species == "O2" or species in NASA_TABLE_IDS or species in {
            "Mn",
            "MnO",
            "Ni",
            "NiO",
            "Co",
            "CoO",
        } | build_gas_tables.TRACE_GAS_SPECIES | {
            "Y", "YO",
            "La", "LaO", "Ce", "CeO", "CeO2", "Pr", "PrO", "Nd", "NdO",
            "Sm", "SmO", "Eu", "EuO", "Gd", "GdO",
            "Tb", "TbO", "Dy", "DyO", "Ho", "HoO", "Er", "ErO",
            "Tm", "TmO", "Yb", "YbO", "Lu", "LuO",
        }:
            continue
        if (
            _SF04_REACTIONS[species][0]
            and _SF04_REACTIONS[species][0] not in PARENT_TABLE_IDS
        ):
            # P2O5(l) is derived from the assessed Jung-Hudon formation
            # reaction rather than a direct JANAF parent table; its dedicated
            # reaction-reference test covers that function. S2(g) uses a
            # caller-supplied gas-parent law covered by sulfur cell tests.
            continue
        n_gas, n_o2, temperatures, independent, source_parent_app = (
            _reaction_source_series(species)
        )
        row_max = 0.0
        for temperature, independent_reaction, independent_parent in zip(
            temperatures, independent, source_parent_app
        ):
            fitted_reaction = (
                n_gas
                * _janaf_gibbs(
                    temperature,
                    _nearest_interval_row(
                        pack.gas_df, f"{species}(g)", temperature
                    ),
                )
                + n_o2
                * _janaf_gibbs(
                    temperature,
                    _nearest_interval_row(pack.gas_df, "O2(g)", temperature),
                )
                - independent_parent
            )
            row_max = max(row_max, abs(fitted_reaction - independent_reaction))
            checked += 1
        maxima[species] = row_max

    # Liquid-only starts omit source rows before each selected branch; the
    # V2O3 start at 1700 K leaves 417 complete reaction nodes overall.
    assert checked == 417
    # The measured on-node maximum remains below 10 J/mol for every fitted gas
    # row; the separate condensate test records each parent-row fit residual.
    assert max(maxima.values()) <= 10.0


_G2_SOURCE_HOLES = (
    ("Na2O", "Na-013", 1500.0),
    ("FeO", "Fe-019", 1700.0),
    ("SiO2", "O-038", 1700.0),
    ("MgO", "Mg-009", 2100.001),
    ("CaO", "Ca-028", 2100.0),
    ("Al2O3", "Al-100", 2400.0),
    ("TiO2", "O-044", 2200.0),
    ("V2O3", "O-063", 1600.0),
    ("V2O3", "O-063", 2400.0),
    ("NbO2", "Nb-013", 2175.0),
    ("NbO2", "Nb-013", 2200.0),
)


def test_g2_reaction_convention_on_workbook_grid(packaged_gas_pack) -> None:
    """Use the workbook grid as coverage evidence, including interpolation.

    This is deliberately a looser ``< 320 J/mol`` gate, set from the measured
    306 J/mol maximum with a small margin: it includes the linear
    interpolation error across known source holes, not only convention error.
    The named holes are Na2O/Na-013 at 1500 K, FeO/Fe-019 at 1700 K,
    SiO2/O-038 at 1700 K, MgO/Mg-009 at 2100.001 K, CaO/Ca-028 at 2100 K, and
    Al2O3/Al-100 at 2400 K, TiO2/O-044 at 2200 K, V2O3/O-063 at 1600 and
    2400 K, and NbO2/Nb-013 at 2175 and 2200 K. JANAF liquid-branch starts
    also leave Al source comparisons below 2500 K, Si below 1800 K, Mg/Ca
    below 2200 K, and V below 1700 K. K2O's K-012 parent ends at 2000 K, so K,
    K2 and KO have no independent parent reference at 2125, 2250, 2375 or
    2500 K.
    """
    for _oxide, table_id, temperature in _G2_SOURCE_HOLES:
        assert temperature in _ambiguous_temperatures(table_id)

    pack = packaged_gas_pack
    checked = 0
    missing: set[tuple[str, float]] = set()
    maxima: dict[str, float] = {}
    for species in _SF04_REACTIONS:
        if species == "O2" or species in NASA_TABLE_IDS or species in {
            "Mn",
            "MnO",
            "Ni",
            "NiO",
            "Co",
            "CoO",
        } | build_gas_tables.TRACE_GAS_SPECIES:
            continue
        if (
            _SF04_REACTIONS[species][0]
            and _SF04_REACTIONS[species][0] not in PARENT_TABLE_IDS
        ):
            continue
        n_gas, n_o2, common_temperatures, independent_reactions, source_parent_app = (
            _reaction_source_series(species)
        )
        for temperature in IMCC_SF04_WORKBOOK_GRID_K:
            if (
                not common_temperatures
                or temperature < common_temperatures[0]
                or temperature > common_temperatures[-1]
            ):
                missing.add((species, temperature))
                continue
            # Premise: source reaction and parent apparent-G values are known
            # only at complete common nodes. Algebra: interpolate each series
            # to the workbook temperature. Unit check: the result remains
            # J/mol. Sanity: exact source nodes are returned unchanged.
            independent_reaction = float(
                np.interp(
                    temperature, common_temperatures, independent_reactions
                )
            )
            independent_parent = float(
                np.interp(temperature, common_temperatures, source_parent_app)
            )
            fitted_reaction = (
                n_gas
                * _janaf_gibbs(
                    temperature,
                    _nearest_interval_row(
                        pack.gas_df, f"{species}(g)", temperature
                    ),
                )
                + n_o2
                * _janaf_gibbs(
                    temperature,
                    _nearest_interval_row(pack.gas_df, "O2(g)", temperature),
                )
                - independent_parent
            )
            discrepancy = abs(fitted_reaction - independent_reaction)
            maxima[species] = max(maxima.get(species, 0.0), discrepancy)
            checked += 1

    assert missing == {
        (species, 1500.0)
        for species in ("Na", "Na2", "NaO")
    } | {
        (species, temperature)
        for species in ("V", "VO", "VO2")
        for temperature in (1500.0, 1625.0)
    } | {
        (species, temperature)
        for species in ("K", "K2", "KO")
        for temperature in (2125.0, 2250.0, 2375.0, 2500.0)
    } | {
        (species, temperature)
        for species in ("Cr", "CrO", "CrO2", "CrO3")
        for temperature in (1500.0, 1625.0, 1750.0, 1875.0)
    } | {
        (species, temperature)
        for species in ("SiO", "SiO2", "Si", "Si2", "Si3")
        for temperature in (1500.0, 1625.0, 1750.0)
    } | {
        (species, temperature)
        for species in ("Al", "AlO", "AlO2", "Al2", "Al2O", "Al2O2")
        for temperature in (
            1500.0,
            1625.0,
            1750.0,
            1875.0,
            1900.0,
            2000.0,
            2125.0,
            2250.0,
            2375.0,
        )
    } | {
        (species, temperature)
        for species in ("Mg", "MgO", "Ca", "CaO")
        for temperature in (
            1500.0,
            1625.0,
            1750.0,
            1875.0,
            1900.0,
            2000.0,
            2125.0,
        )
    }
    assert checked == 236
    existing = set(_SF04_REACTIONS) - {
        "O2",
        "Pt", "PtO2", "Ru", "Rh", "Ir", "Os", "Re2O7",
        "Hg",
        "Au",
        "Pd",
        *NASA_TABLE_IDS,
        "V",
        "VO",
        "VO2",
        "Nb",
        "NbO",
        "NbO2",
        "Mn",
        "MnO",
        "Ni",
        "NiO",
        "Co",
        "CoO",
        "P",
        "P2",
        "P4",
        "PO",
        "PO2",
        "P4O6",
        "P4O10",
        "PS",
        "S",
        "S2",
        "S3",
        "S4",
        "S5",
        "S6",
        "S7",
        "S8",
        "SO",
        "SO2",
        "SO3",
        "SSO",
    } - build_gas_tables.TRACE_GAS_SPECIES - {
        "Y", "YO", "Ru", "Rh",
        "La", "LaO", "Ce", "CeO", "CeO2", "Pr", "PrO", "Nd", "NdO",
        "Sm", "SmO", "Eu", "EuO", "Gd", "GdO",
        "Tb", "TbO", "Dy", "DyO", "Ho", "HoO", "Er", "ErO",
        "Tm", "TmO", "Yb", "YbO", "Lu", "LuO",
    }
    assert max(maxima[species] for species in existing) < 300.0
    # The omitted O-063 and Nb-013 source nodes make the V/Nb interpolation
    # comparison slightly looser than the established channels.
    assert max(maxima[species] for species in set(maxima) - existing) < 320.0


# The legacy VapoRock tables are not shipped; comparisons against them run only
# when a checkout is selected with OPENIMCC_VAPOROCK_ROOT, and skip otherwise.
# tests/conftest.py moves that value to OPENIMCC_TEST_LEGACY_VAPOROCK_ROOT so it
# cannot redirect the packaged-table tests.
_LEGACY_ROOT_ENV = os.environ.get("OPENIMCC_TEST_LEGACY_VAPOROCK_ROOT")
VAPOROCK_ROOT = Path(_LEGACY_ROOT_ENV or "/nonexistent-vaporock")
VAPOROCK_GAS = VAPOROCK_ROOT / "src" / "vaporock" / "data" / "JANAF-vapor-data-full.csv"
VAPOROCK_OXIDE = VAPOROCK_ROOT / "data" / "condensate-thermo-data.csv"


@pytest.mark.skipif(
    not _LEGACY_ROOT_ENV,
    reason="legacy VapoRock checkout is not selected",
)
def test_legacy_k_row_differs_from_janaf_source_by_about_663_j_per_mol() -> None:
    legacy_root = VAPOROCK_ROOT
    legacy_gas = legacy_root / "src" / "vaporock" / "data" / "JANAF-vapor-data-full.csv"
    legacy_oxide = legacy_root / "data" / "condensate-thermo-data.csv"
    if not (legacy_gas.is_file() and legacy_oxide.is_file()):
        pytest.skip("selected VapoRock checkout is incomplete")

    legacy_pack = load_gas_datapack(gas_path=legacy_gas, oxide_path=legacy_oxide)
    source_row = next(
        row for row in _complete_rows("K-005") if row["temperature"] == 2000.0
    )
    janaf_source_g = _source_g_app_from_row("K-005", source_row)
    legacy_g = _janaf_gibbs(
        2000.0, _nearest_interval_row(legacy_pack.gas_df, "K(g)", 2000.0)
    )
    # The legacy row's +662.8 J/mol offset explains its 0.315609 log10(p_K)
    # and the obsolete 0.316 literal; the JANAF source-column reference rounds
    # to 0.333 and is the one used by the independent regression above.
    assert legacy_g - janaf_source_g == pytest.approx(662.8, abs=1.0)


@pytest.mark.skipif(
    not (VAPOROCK_GAS.is_file() and VAPOROCK_OXIDE.is_file()),
    reason="controller-supplied VapoRock checkout is unavailable for G3",
)
def test_g3_new_tables_are_finite_against_current_vaporock(packaged_gas_pack) -> None:
    new_pack = packaged_gas_pack
    old_pack = load_gas_datapack(gas_path=VAPOROCK_GAS, oxide_path=VAPOROCK_OXIDE)
    compositions = [
        {oxide: 1.0 for oxide in ("SiO2", "MgO", "FeO", "CaO", "Al2O3", "Na2O", "K2O")},
        {
            "SiO2": 0.71,
            "MgO": 0.01,
            "FeO": 0.02,
            "CaO": 0.10,
            "Al2O3": 0.08,
            "Na2O": 0.06,
            "K2O": 0.02,
        },
        {
            "SiO2": 0.45,
            "MgO": 0.15,
            "FeO": 0.08,
            "CaO": 0.12,
            "Al2O3": 0.12,
            "Na2O": 0.06,
            "K2O": 0.02,
        },
    ]
    # The legacy condensate table has no TiO2(l) row, so the Ti channels have
    # no legacy counterpart to compare against.
    legacy_species = tuple(
        species
        for species in IMCC_GAS_CHANNEL_SPECIES
        if _SF04_REACTIONS[species][0] != "TiO2"
        and species not in NASA_TABLE_IDS
    )
    assert "TiO2(l)" not in old_pack.oxide_df.index
    max_by_species = {species: 0.0 for species in legacy_species}
    for temperature in IMCC_SF04_WORKBOOK_GRID_K:
        for activities in compositions:
            for fugacity in (1.0, 1.0e-4, 1.0e-10):
                for species in legacy_species:
                    new = load_and_evaluate(
                        new_pack, activities, temperature, fugacity, species
                    )
                    old = load_and_evaluate(
                        old_pack, activities, temperature, fugacity, species
                    )
                    difference = math.log10(new / old)
                    assert math.isfinite(difference)
                    max_by_species[species] = max(
                        max_by_species[species], abs(difference)
                    )
    # CaO is the only >0.05 dex case: the old VapoRock CaO(g) fit starts at
    # 4500 K and this comparison intentionally evaluates its legacy extrapolation
    # down to 1500 K, while the new fit is sourced over the IMCC domain.
    assert {species for species, value in max_by_species.items() if value > 0.05} == {
        "CaO"
    }


@pytest.mark.skipif(
    not (VAPOROCK_GAS.is_file() and VAPOROCK_OXIDE.is_file()),
    reason="controller-supplied VapoRock checkout is unavailable",
)
def test_legacy_tables_default_call_returns_the_sf04_set_without_refusal() -> None:
    from openimcc.gas import ImccGasSpeciesNotFoundError, evaluate_gas

    old_pack = load_gas_datapack(gas_path=VAPOROCK_GAS, oxide_path=VAPOROCK_OXIDE)
    assert "TiO2(l)" not in old_pack.oxide_df.index
    sf04 = tuple(
        species
        for species in IMCC_GAS_CHANNEL_SPECIES
        if _SF04_REACTIONS[species][0] != "TiO2"
        and species not in NASA_TABLE_IDS
    )
    activities = {
        "SiO2": 0.45,
        "MgO": 0.15,
        "FeO": 0.08,
        "CaO": 0.12,
        "Al2O3": 0.12,
        "TiO2": 0.01,
        "Na2O": 0.06,
        "K2O": 0.02,
    }
    for temperature in IMCC_SF04_WORKBOOK_GRID_K:
        default = evaluate_gas(activities, temperature, 1.0e-8, old_pack)
        explicit = evaluate_gas(
            activities, temperature, 1.0e-8, old_pack, gas_species=sf04
        )
        assert tuple(default) == sf04
        assert dict(default) == dict(explicit)
    with pytest.raises(ImccGasSpeciesNotFoundError):
        evaluate_gas(activities, 2000.0, 1.0e-8, old_pack, gas_species=("TiO",))


def load_and_evaluate(pack, activities, temperature, fugacity, species):
    from openimcc.gas import evaluate_gas

    return evaluate_gas(
        activities,
        temperature,
        fugacity,
        pack,
        allow_extrapolation=True,
        gas_species=(species,),
    )[species]


def test_species_thermo_public_api_uses_runtime_rows_and_refuses_extrapolation(
    sf04_gas_pack,
    packaged_gas_pack,
) -> None:
    pack = sf04_gas_pack
    assert isinstance(species_thermo("O2", "g", 1500.0, pack), SpeciesThermo)
    low = species_thermo("O2", "g", 1499.999, pack)
    high = species_thermo("O2", "g", 1500.0, pack)
    assert low.T_interval == 2
    assert high.T_interval == 1
    assert high.source_row_id == "O-029"
    assert high.T_min == 1500.0
    assert high.G_J_mol == pytest.approx(
        high.H_app_kJ_mol * 1000.0 - 1500.0 * high.S_J_molK
    )
    with pytest.raises(FrozenInstanceError):
        high.T_min = 0.0

    assert species_thermo("O2", "g", 2000.0) == species_thermo(
        "O2", "g", 2000.0, pack
    )

    liquid = species_thermo("SiO2", "l", 2000.0, pack)
    crystal = species_thermo("SiO2", "cr", 1500.0, pack)
    default_crystal = species_thermo(
        "SiO2", "cr", 1500.0, packaged_gas_pack
    )
    feo_liquid = species_thermo("FeO", "l", 2200.0, pack)
    default_feo = species_thermo("FeO", "l", 2200.0, packaged_gas_pack)
    legacy_feo = species_thermo(
        "FeO", "l", 2200.0,
        load_gas_datapack(oxide_path=GAS_DATA / "condensate-feo-janaf-legacy.csv"),
    )
    assert liquid.source_row_id == "LAM1987"
    assert crystal.source_row_id == "LAM1987"
    assert default_crystal.source_row_id == "O-035"
    assert default_crystal.source_table_id == "O-035"
    assert default_crystal != crystal
    assert liquid.source_table_id == "LH87 Table 2"
    assert default_crystal.source_table_id == "O-035"
    assert liquid.derivatives_fit_implied is True
    assert crystal.derivatives_fit_implied is True
    assert feo_liquid.derivatives_fit_implied is True
    assert feo_liquid.source_row_id == "JANAF"
    assert feo_liquid.source_table_id == "Fe-019"
    assert default_feo.source_row_id == "DG46-MASSON65"
    assert default_feo.source_table_id == "DG46-MASSON65"
    assert legacy_feo.source_row_id == "JANAF"
    assert legacy_feo.source_table_id == "Fe-019"
    assert species_thermo("TiO2", "l", 2000.0, pack).source_table_id == "O-044"
    assert species_thermo("O2", "g", 1500.0, pack).source_table_id == "O-029"
    assert species_thermo("Na2O", "g", 1500.0, pack).source_table_id == "NG-0905"
    assert high.derivatives_fit_implied is False
    assert liquid.T_interval is None
    assert crystal.T_max == 1996.0
    assert liquid.G_J_mol == pytest.approx(
        liquid.H_app_kJ_mol * 1000.0 - 2000.0 * liquid.S_J_molK
    )

    default_k = species_thermo("K2O", "l", 1500.0)
    published_k = species_thermo("K2O", "l", 1500.0, pack)
    assert (default_k.source_row_id, default_k.source_table_id) == (
        "K-012", "K-012"
    )
    assert (published_k.source_row_id, published_k.source_table_id) == (
        "LAM1984", None
    )

    with pytest.raises(ImccGasTemperatureOutsideDomainError):
        species_thermo("O2", "g", 499.0, pack)
    with pytest.raises(ImccGasTemperatureOutsideDomainError):
        species_thermo("SiO2", "l", 1199.0, pack)


def test_default_gas_channels_is_the_public_wrapper_for_private_selector(
    packaged_gas_pack,
) -> None:
    pack = packaged_gas_pack
    parents = ("Na2O", "TiO2")
    assert default_gas_channels(parents, pack) == _default_reactions(parents, pack)
    assert default_gas_channels(parents) == _default_reactions(parents, pack)
    assert default_gas_channels((), pack) == _default_reactions((), pack)


def test_public_species_thermo_matches_every_in_interval_janaf_gas_cell(
    packaged_gas_pack,
) -> None:
    """Gate every packaged JANAF gas row at each complete in-range JANAF node.

    H_app is dfH298 + H−H298, exactly the enthalpy represented by the stored
    Shomate row. Residual limits are rounded just above measured worst fits.
    """
    pack = packaged_gas_pack
    checked_rows = 0
    checked_nodes = 0
    per_row_max = {}

    for species_name, row in pack.gas_df.iterrows():
        if species_name in _GAS_PACK_V2_SPECIES:
            continue
        table_id = str(row["Ref"])
        if not (JANAF_DATA / f"{table_id}.yaml").is_file():
            # Na2O(g) and K2O(g) use NASA/LH84 source rows, not JANAF tables.
            continue
        species = species_name.removesuffix("(g)")
        interval = int(row["T_interval"])
        low, high = float(row["T_min"]), float(row["T_max"])
        source_rows = _complete_rows(table_id)
        reference_h = next(
            item["formation_enthalpy"]
            for item in source_rows
            if item["temperature"] == 298.15
        )
        ambiguous = _ambiguous_temperatures(table_id)
        row_data = pack.gas_df.loc[[species_name]]
        row_data = row_data.loc[row_data["T_interval"].astype(int) == interval]
        row_pack = replace(pack, gas_df=row_data)
        maxima = {key: 0.0 for key in GAS_PROPERTY_RESIDUAL_LIMITS}
        row_nodes = 0

        for source in source_rows:
            temperature = source["temperature"]
            if not low <= temperature <= high or temperature in ambiguous:
                continue
            actual = species_thermo(species, "g", temperature, row_pack)
            source_h_app = reference_h + source["enthalpy_increment"]
            source_g = source_h_app * 1000.0 - temperature * source["entropy"]
            residuals = {
                "Cp_J_molK": abs(actual.Cp_J_molK - source["heat_capacity"]),
                "S_J_molK": abs(actual.S_J_molK - source["entropy"]),
                "H_app_kJ_mol": abs(actual.H_app_kJ_mol - source_h_app),
                "G_kJ_mol": abs(actual.G_J_mol - source_g) / 1000.0,
            }
            assert actual.source_row_id == table_id
            assert actual.source_table_id == table_id
            assert actual.T_interval == interval
            for key, residual in residuals.items():
                maxima[key] = max(maxima[key], residual)
            row_nodes += 1

        assert row_nodes > 0, (species_name, interval)
        limits = dict(GAS_PROPERTY_RESIDUAL_LIMITS)
        if species_name == "I2(g)":
            # The sharp curvature in the JANAF iodine entropy nodes leaves
            # this 1200-3000 K single-interval fit a 0.0102 kJ/mol H_app
            # residual; the remaining properties retain the common gates.
            limits["H_app_kJ_mol"] = 0.0103
        limits.update(_SEAM_PROPERTY_LIMITS.get((species_name, interval), {}))
        for key, residual in maxima.items():
            assert residual <= limits[key], (
                species_name,
                interval,
                key,
                residual,
                limits[key],
            )
        checked_rows += 1
        checked_nodes += row_nodes
        per_row_max[(species_name, interval)] = maxima

    # Metal and halide additions expand the packaged JANAF gas-node audit.
    assert checked_rows == 296
    assert checked_nodes == 3974
    assert checked_nodes * 3 == 11922
    assert len(per_row_max) == checked_rows


def test_gas_shomate_h_app_preserves_the_formation_anchor(
    packaged_gas_pack,
) -> None:
    temperature = 2000.0
    oxygen_row = _nearest_interval_row(
        packaged_gas_pack.gas_df, "O2(g)", temperature
    )
    assert float(oxygen_row["H"]) == 0.0
    oxygen = species_thermo("O2", "g", temperature, packaged_gas_pack)
    assert oxygen.G_J_mol == pytest.approx(
        oxygen.H_app_kJ_mol * 1000.0 - temperature * oxygen.S_J_molK,
        abs=1.0e-9,
    )

    sio_row = _nearest_interval_row(
        packaged_gas_pack.gas_df, "SiO(g)", temperature
    )
    gas_df = packaged_gas_pack.gas_df.copy()
    selected = (
        (gas_df.index == "SiO(g)")
        & (gas_df["T_interval"] == sio_row["T_interval"])
    )
    gas_df.loc[selected, "H"] = 42.0
    anchored_pack = replace(packaged_gas_pack, gas_df=gas_df)
    sio_before = species_thermo("SiO", "g", temperature, packaged_gas_pack)
    sio = species_thermo("SiO", "g", temperature, anchored_pack)
    assert sio.G_J_mol == sio_before.G_J_mol
    assert sio.G_J_mol == pytest.approx(
        sio.H_app_kJ_mol * 1000.0 - temperature * sio.S_J_molK,
        abs=1.0e-9,
    )
    old_g_from_increment = (
        (sio.H_app_kJ_mol - 42.0) * 1000.0
        - temperature * sio.S_J_molK
    )
    assert sio.G_J_mol - old_g_from_increment == pytest.approx(42_000.0)


def test_public_species_thermo_matches_every_janaf_condensate_interval(
    packaged_gas_pack,
) -> None:
    pack = packaged_gas_pack
    legacy_pack = load_gas_datapack(oxide_path=LEGACY_JANAF_CONDENSATE)
    feo_legacy_pack = load_gas_datapack(
        oxide_path=GAS_DATA / "condensate-feo-janaf-legacy.csv"
    )
    expected_nodes = {
        ("FeO(l)", 1000.0): 39,
        ("TiO2(l)", 1500.0): 15,
        ("Cr2O3(l)", 1900.0): 11,
        ("V2O3(l)", 1700.0): 13,
        ("NbO2(l)", 1200.0): 4,
        ("NbO2(l)", 1500.0): 1,
        ("NbO2(l)", 1530.0): 14,
        ("Na2O(l)", 1000.0): 6,
        ("Na2O(l)", 1500.0): 16,
        ("Ta2O5(l)", 1200.0): 3,
        ("Ta2O5(l)", 1500.0): 1,
        ("Ta2O5(l)", 1520.0): 4,
        ("Ta2O5(l)", 1980.0): 1,
        ("Ta2O5(l)", 2000.0): 5,
        ("Ta2O5(l)", 2500.0): 1,
        ("Ta2O5(l)", 2530.0): 5,
    }
    checked = {}
    measured_g_maxima = {}

    for species_name, table_id in JANAF_CONDENSATE_TABLE_IDS.items():
        source_rows = _complete_rows(table_id)
        if species_name == "Na2O(l)":
            source_rows = [
                row for row in source_rows if row["temperature"] != 1500.0
            ]
            source_rows.append({
                "temperature": 1500.0,
                "heat_capacity": 104.600,
                "entropy": 260.601,
                "enthalpy_increment": 125.714,
            })
        reference_h = next(
            item["formation_enthalpy"]
            for item in source_rows
            if item["temperature"] == 298.15
        )
        ambiguous = _ambiguous_temperatures(table_id)
        source_pack = (
            legacy_pack
            if species_name in {"SiO2(l)", "Na2O(l)"}
            else feo_legacy_pack
            if species_name == "FeO(l)"
            else pack
        )
        rows = source_pack.oxide_df.loc[[species_name]]
        for _, row in rows.iterrows():
            if str(row["Ref"]).endswith("-SC-CP"):
                continue
            low, high = float(row["T_min"]), float(row["T_max"])
            row_pack = replace(
                source_pack,
                oxide_df=rows.loc[rows["T_min"].astype(float) == low],
            )
            maximum_g_residual = 0.0
            count = 0
            for source in source_rows:
                temperature = source["temperature"]
                if not low <= temperature <= high or (
                    temperature in ambiguous
                    and not (species_name == "Na2O(l)" and temperature == 1500.0)
                ):
                    continue
                actual = species_thermo(species_name[:-3], "l", temperature, row_pack)
                source_h_app = reference_h + source["enthalpy_increment"]
                source_g = source_h_app * 1000.0 - temperature * source["entropy"]
                g_residual = abs(actual.G_J_mol - source_g) / 1000.0
                assert actual.source_row_id == str(row["Ref"])
                assert actual.source_table_id == table_id
                assert actual.derivatives_fit_implied
                maximum_g_residual = max(maximum_g_residual, g_residual)
                count += 1

            checked[(species_name, low)] = count
            assert count == expected_nodes[(species_name, low)]
            measured_g_maxima[(species_name, low)] = maximum_g_residual

    assert checked == expected_nodes
    assert measured_g_maxima == pytest.approx(
        JANAF_CONDENSATE_G_RESIDUALS, abs=1.0e-10
    )


def _lam_parent_source_deltas(species_name: str, datapack):
    exception = LAM_PARENT_SOURCE_EXCEPTIONS[species_name]
    row_pack = datapack.oxide_df.loc[[species_name]]
    row_pack = row_pack.loc[row_pack["Ref"] == "LAM1987"]
    assert len(row_pack) == 1
    row = row_pack.iloc[0]
    table_id = exception["table_id"]
    source_rows = _complete_rows(table_id)
    reference_h = next(
        item["formation_enthalpy"]
        for item in source_rows
        if item["temperature"] == 298.15
    )
    ambiguous = _ambiguous_temperatures(table_id)
    row_pack = replace(datapack, oxide_df=row_pack)
    deltas = {key: [] for key in exception["ranges"]}

    for source in source_rows:
        temperature = source["temperature"]
        if (
            temperature < float(row["T_min"])
            or temperature > float(row["T_max"])
            or temperature in ambiguous
        ):
            continue
        actual = species_thermo(species_name[:-3], "l", temperature, row_pack)
        source_h_app = reference_h + source["enthalpy_increment"]
        source_g = source_h_app * 1000.0 - temperature * source["entropy"]
        deltas["G_kJ_mol"].append((actual.G_J_mol - source_g) / 1000.0)
        assert actual.derivatives_fit_implied
        assert actual.source_row_id == str(row["Ref"])
    return deltas


def _assert_lam_parent_source_exception(species_name: str, datapack) -> None:
    exception = LAM_PARENT_SOURCE_EXCEPTIONS[species_name]
    assert exception["sources"]
    assert exception["reason"]
    deltas = _lam_parent_source_deltas(species_name, datapack)
    for property_name, (expected_min, expected_max, tolerance) in exception[
        "ranges"
    ].items():
        values = deltas[property_name]
        assert values
        assert min(values) == pytest.approx(expected_min, abs=tolerance), species_name
        assert max(values) == pytest.approx(expected_max, abs=tolerance), species_name


def test_lam_parent_liquids_pin_janaf_source_disagreements(sf04_gas_pack) -> None:
    pack = sf04_gas_pack
    expected_nodes = {
        "Al2O3(l)": 6,
        "SiO2(l)": 11,
        "MgO(l)": 4,
        "CaO(l)": 8,
    }
    assert set(LAM_PARENT_SOURCE_EXCEPTIONS) == set(expected_nodes)
    for species_name, count in expected_nodes.items():
        deltas = _lam_parent_source_deltas(species_name, pack)
        assert all(len(values) == count for values in deltas.values())
        _assert_lam_parent_source_exception(species_name, pack)


def test_janaf_gate_rejects_both_previously_incorrect_parent_liquid_rows(
    sf04_gas_pack,
) -> None:
    pack = sf04_gas_pack

    na_mutated = pack.oxide_df.copy(deep=True)
    na_rows = na_mutated.index == "Na2O(l)"
    na_mask = na_rows & (na_mutated["T_min"] == 1500.0)
    na_other_interval = na_rows & (na_mutated["T_min"] == 1200.0)
    na_mutated.loc[na_mask, "T_min"] = 825.0
    na_mutated.loc[na_other_interval, ["T_min", "T_max"]] = [2001.0, 3000.0]
    for key, value in zip(
        ("dG_A", "dG_B", "dG_C", "dG_D", "dG_E"),
        (4.82, 19.292, -5.267, 0.623, 0.0),
    ):
        na_mutated.loc[na_mask, key] = value
    old_na_copy = replace(pack, oxide_df=na_mutated)
    source_rows = _complete_rows("Na-013")
    reference_h = next(
        row["formation_enthalpy"]
        for row in source_rows
        if row["temperature"] == 298.15
    )
    source_2000 = next(row for row in source_rows if row["temperature"] == 2000.0)
    actual_2000 = species_thermo("Na2O", "l", 2000.0, old_na_copy)
    source_g_2000 = (
        reference_h + source_2000["enthalpy_increment"]
    ) * 1000.0 - 2000.0 * source_2000["entropy"]
    with pytest.raises(AssertionError):
        assert actual_2000.G_J_mol == pytest.approx(source_g_2000, abs=3.4)

    al_mutated = pack.oxide_df.copy(deep=True)
    al_mutated.loc[al_mutated.index == "Al2O3(l)", "dH298_R"] = -188.14
    with pytest.raises(AssertionError):
        _assert_lam_parent_source_exception(
            "Al2O3(l)", replace(pack, oxide_df=al_mutated)
        )


def test_konings_batch_integrates_and_fits_with_residual_gates(check_fit_pins: bool) -> None:
    cp, entropy = build_gas_tables._konings_integral([162], [0], 1000, 2000)
    assert cp == 162000
    assert entropy == pytest.approx(162 * math.log(2))
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    root = Path(__file__).resolve().parents[1]
    la_record = build_gas_tables._load_record(root / "data-src/konings/la.json")
    la_phase = la_record["condensates"]["La2O3(l)"]["phases"][0]
    assert la_phase["continuation_after_K"] == 1800
    la_rows = build_gas_tables._konings_condensate_rows(
        la_record, "La2O3(l)", "La", 2, 3
    )
    la_without_continuation = {
        **la_record,
        "condensates": {
            **la_record["condensates"],
            "La2O3(l)": {
                **la_record["condensates"]["La2O3(l)"],
                "phases": [
                    {
                        key: value
                        for key, value in phase.items()
                        if key != "continuation_after_K"
                    }
                    for phase in la_record["condensates"]["La2O3(l)"]["phases"]
                ],
            },
        },
    }
    la_rows_without_continuation = build_gas_tables._konings_condensate_rows(
        la_without_continuation, "La2O3(l)", "La", 2, 3
    )
    assert la_rows != la_rows_without_continuation
    for element in build_gas_tables.KONINGS_BATCH_ELEMENTS:
        record = build_gas_tables._load_record(
            root / f"data-src/konings/{element.lower()}.json"
        )
        for species, oxy_num in build_gas_tables.KONINGS_GAS_SPECIES[element]:
            fitted_rows = []
            for interval, lo, hi, runtime_lo in (
                (1, 1500, 3000, None), (2, 500, 1500, 1200)
            ):
                fitted_rows.append(build_gas_tables._fit_konings_gas_row(
                    record, species, element, 1, oxy_num, interval=interval,
                    fit_t_min=(
                        build_gas_tables.KONINGS_LOW_FIT_START_K.get(species, lo)
                        if interval == 2 else lo
                    ),
                    fit_t_max=hi, runtime_t_min=runtime_lo,
                ))
            # The packaged residual is the seam-closed fit, including a short
            # window when the two intervals cannot share the join inside the
            # stated residual.
            fitted_rows = build_gas_tables._pin_gas_same_ref_seams(fitted_rows)
            for fitted in fitted_rows:
                assert float(fitted["_max_residual_J_per_mol"]) <= 10
                matching = next(
                    row for row in provenance["rows"]
                    if row["table"] == "gas"
                    and row["species_name"] == species
                    and row["T_interval"] == int(fitted["T_interval"])
                )
                if check_fit_pins:
                    assert _fit_residual_metric(matching, "max_residual_J_per_mol") == pytest.approx(
                        float(fitted["_max_residual_J_per_mol"]), abs=1e-12
                    )
                range_low, range_high = map(float, matching["T_range_K"])
                gas_item = record["gases"][species]
                for knot, value in _accuracy_band_value(matching)["values_J_per_mol"].items():
                    assert range_low <= float(knot) <= range_high
                    expected_band = (
                        float(gas_item["dfH_unc_kJ_mol"]) * 1000.0
                        + float(knot) * float(gas_item["S_unc_J_mol_K"])
                    )
                    assert float(value) == pytest.approx(expected_band, abs=1e-9)
        for species, item in record["condensates"].items():
            condensates = build_gas_tables._pin_condensate_same_ref_seams(
                build_gas_tables._konings_condensate_rows(
                    record, species, element, int(item["formula"][element]),
                    int(item["formula"]["O"]),
                )
            )
            assert max(
                float(row["_max_residual_J_per_mol"]) for row in condensates
            ) <= 10
            rows = [
                row for row in provenance["rows"]
                if row["table"] == "condensate" and row["species_name"] == species
            ]
            assert len(rows) == len(condensates)
            for row, fitted in zip(rows, condensates, strict=True):
                for knot, value in _accuracy_band_value(row)["values_J_per_mol"].items():
                    assert float(value) == pytest.approx(
                        build_gas_tables._konings_condensate_uncertainty_j_mol(
                            item, float(knot)
                        ), abs=1e-5
                    )
                if check_fit_pins:
                    assert _fit_residual_metric(row, "max_residual_J_per_mol") == pytest.approx(
                        float(fitted["_max_residual_J_per_mol"]), abs=1e-12
                    )
                fusion = float(item["fusion_temperature_K"])
                assert row["source_data"] is (
                    float(row["T_range_K"][0]) >= fusion
                )


def test_sm_c_to_b_transition_closes_on_the_printed_enthalpy_band() -> None:
    record = build_gas_tables._load_record(ROOT / "data-src/konings/sm.json")
    condensate = record["condensates"]["Sm2O3(l)"]
    c_phase = condensate["non_anchor_crystal_phase"]
    assert c_phase["S298_J_mol_K"] is None
    assert condensate["S298_J_mol_K"] == 150.6
    anchor = condensate["phases"][0]
    assert anchor["name"] == "B"

    # Premise: Table 88 independently anchors B at 298.15 K and prints the
    # C->B transition enthalpy at 900 K. Algebra: compare each phase's printed
    # dfH298 plus integrated Cp to 900 K. Unit check: convert J to kJ before
    # comparison. Sanity: the residual must fit the printed ±3 kJ/mol band.
    c_increment = build_gas_tables._konings_integral(
        c_phase["heat_capacity_coefficients"],
        c_phase["heat_capacity_powers"], 298.15, 900.0,
    )[0] / 1000.0
    b_increment = build_gas_tables._konings_integral(
        anchor["coefficients"], anchor["powers"], 298.15, 900.0,
    )[0] / 1000.0
    c_to_b_at_900 = (
        condensate["dfH298_kJ_mol"] + b_increment
        - c_phase["dfH298_kJ_mol"] - c_increment
    )
    transition = c_phase["transition_to_anchor"]
    assert c_to_b_at_900 == pytest.approx(3.526766948691147, abs=1e-9)
    assert abs(c_to_b_at_900 - transition["enthalpy_kJ_mol"]) <= transition[
        "enthalpy_unc_kJ_mol"
    ]


def test_eu_oxide_parent_selection_and_euo_table_cp_sign() -> None:
    record = build_gas_tables._load_record(ROOT / "data-src/konings/eu.json")
    euo = next(
        item for item in record["non_parent_condensed_species"]
        if item["species"] == "EuO(cr)"
    )
    assert euo["phase"] == "crystal only"
    assert euo["heat_capacity_coefficients"] == [46.5453, 7.360e-3, 0, 0, 1.42047e4]
    assert euo["heat_capacity_powers"] == [0, 1, 2, 3, -2]
    assert euo["heat_capacity_coefficients"][1] > 0
    assert euo["heat_capacity_coefficients"][4] > 0
    assert "No liquid row is printed." in euo["flags"]
    eu3o4 = next(
        item for item in record["non_parent_condensed_species"]
        if item["species"] == "Eu3O4(cr)"
    )
    assert eu3o4["phase"] == "crystal only"
    assert "Eu2O3(l)" in record["condensates"]

    # Part 2 Table 30 reports D0(LaO)=796±8 kJ/mol. The Table 42/89
    # elemental anchors and JANAF oxygen atom give the independent reaction
    # enthalpy within their combined stated La/LaO band.
    oxygen_atom_dfh_kj_mol = 249.173
    derived_d0 = 434.5 + oxygen_atom_dfh_kj_mol - (-119.0)
    assert abs(derived_d0 - 796.0) <= math.hypot(3.0, 8.0)


def test_nabr_dimer_source_comparison_band_recomputes() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    comparison = next(
        row for row in provenance["source_comparisons"]["rows"]
        if row["species_name"] == "(NaBr)2(g)"
    )
    assert comparison["janaf_table_id"] == "Br-064"
    assert comparison["nasa_record_id"] == "NG-0901"
    card = _nasa_record("NG-0901")
    at_298 = build_gas_tables._nasa7_properties(card, 298.15)
    for value in comparison["values"]:
        temperature = float(value["T_K"])
        props = build_gas_tables._nasa7_properties(card, temperature)
        nasa_g = float(card["delta_f_H_298_15"]["value"]) + R_J_MOL_K * (
            temperature * props["h_rt"] - 298.15 * at_298["h_rt"]
        ) - temperature * R_J_MOL_K * props["s_R"]
        janaf_g = _janaf_apparent_gibbs("Br-064", temperature)
        assert value["janaf_G_app_J_mol"] == pytest.approx(janaf_g, abs=0.001)
        assert value["nasa_G_app_J_mol"] == pytest.approx(nasa_g, abs=0.001)
        assert value["nasa_minus_janaf_J_mol"] == pytest.approx(
            nasa_g - janaf_g, abs=0.001
        )


def test_halogen_janaf_formation_cells_close_to_printed_log_kf() -> None:
    table_ids = (
        "Br-040", "Br-001", "I-027", "I-001", "Br-030", "Br-064",
        "Br-018", "Br-055", "I-007", "I-028", "Cl-073", "Cl-001",
        "Cl-056", "Cl-098", "Cl-039", "Cl-091", "F-054", "F-001",
        "F-036", "F-082", "F-020", "F-069",
        "Ba-007", "Ba-011", "Ba-012", "Ba-016", "Ba-017", "Ba-022",
        "Ba-029", "Ba-033", "Br-004", "Br-044", "Ca-022", "Ca-026",
        "Br-023", "Br-060", "Br-092", "I-012", "I-033", "Br-034",
        "Br-073", "Cl-069", "Cl-122", "F-049", "F-105", "I-020",
        "I-044", "F-024", "F-071", "Cl-044", "Cl-092", "Br-022",
        "Br-056", "I-011", "I-029", "Cs-011", "Cs-019", "Cl-008",
        "Cl-078",
    )
    for table_id in table_ids:
        source = _record(table_id)
        for row in source["table"]["values"]:
            temperature = float(row["temperature"]["value"])
            if temperature not in {1800.0, 2200.0}:
                continue
            formation_g = float(row["formation_gibbs_energy"]["value"]) * 1000.0
            log_kf = float(row["log10_formation_equilibrium_constant"]["value"])
            derived_log_kf = -formation_g / (
                R_J_MOL_K * temperature * math.log(10.0)
            )
            assert derived_log_kf == pytest.approx(log_kf, abs=0.002)


def test_chlorine_and_fluorine_parent_nasa_cards_cross_check_janaf() -> None:
    provenance = yaml.safe_load(PROVENANCE_PATH.read_text(encoding="utf-8"))
    comparisons = {
        row["species_name"]: row
        for row in provenance["source_comparisons"]["rows"]
        if row["species_name"] in {"Cl2(g)", "F2(g)"}
    }
    for species, janaf_id, nasa_id in (
        ("Cl2(g)", "Cl-073", "NG-0494"),
        ("F2(g)", "F-054", "NG-0567"),
    ):
        comparison = comparisons[species]
        assert comparison["janaf_table_id"] == janaf_id
        assert comparison["nasa_record_id"] == nasa_id
        card = _nasa_record(nasa_id)
        at_298 = build_gas_tables._nasa7_properties(card, 298.15)
        for value in comparison["values"]:
            temperature = float(value["T_K"])
            props = build_gas_tables._nasa7_properties(card, temperature)
            nasa_g = float(card["delta_f_H_298_15"]["value"]) + R_J_MOL_K * (
                temperature * props["h_rt"] - 298.15 * at_298["h_rt"]
            ) - temperature * R_J_MOL_K * props["s_R"]
            janaf_g = _janaf_apparent_gibbs(janaf_id, temperature)
            assert value["janaf_G_app_J_mol"] == pytest.approx(janaf_g, abs=0.001)
            assert value["nasa_G_app_J_mol"] == pytest.approx(nasa_g, abs=0.001)
            assert value["nasa_minus_janaf_J_mol"] == pytest.approx(
                nasa_g - janaf_g, abs=0.001
            )
