#!/usr/bin/env python3
"""Build the opt-in Wu CaO–MgO–FeO–SiO2 MQM candidate pack."""

from __future__ import annotations

import argparse
import copy
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path[:] = [entry for entry in sys.path if Path(entry or ".").resolve() != SRC]
sys.path.insert(0, str(SRC))

from openimcc.model import _d066_core_content_digests, load_datapack

PACKS = ROOT / "src/openimcc/data/packs"
BASE = PACKS / "imcc-sf04-d066-v4.json"
DESTINATION = PACKS / "imcc-sf04-d066-mqm-candidate-v2.json"
V1_PACK = PACKS / "imcc-sf04-d066-mqm-candidate-v1.json"
LIQUID_STANDARDS = ROOT / "src/openimcc/data/liquid-standards.json"
VERSION = "1.0.0-d066-mqm-candidate-v2"
MODEL_ID = "IMCC-SF04-D066"
SOURCE_CITATION = (
    "Wu, P., Eriksson, G., Pelton, A.D. & Blander, M. (1993), "
    "ISIJ International 33, 26–35, DOI 10.2355/isijinternational.33.26; "
    "Wu, P. (1992), Multicomponent Oxide Thermodynamics, PhD thesis."
)
INACTIVE_REASON = (
    "inactive because the separate Wu 1993 pair-approximation Gibbs term "
    "replaces this simple binary oxide association in the free-pool candidate"
)
REPLACED_REACTIONS = (
    "Mg2SiO4", "MgSiO3", "CaSiO3", "Ca2SiO4", "Fe2SiO4",
)
PAIR_PARAMETERS = [
    {
        "pair": ["CaO", "SiO2"],
        "expansion": "Y_component",
        "expansion_oxide": "SiO2",
        "omega_J_mol": {
            "0": -158218.0, "1": -37932.0,
            "5": -90148.0, "7": 439893.0,
        },
        "eta_J_mol_K": {"0": -19.456, "7": 133.888},
    },
    {
        "pair": ["FeO", "SiO2"],
        "expansion": "Y_component",
        "expansion_oxide": "SiO2",
        "omega_J_mol": {
            "0": -17697.0, "1": -38528.0,
            "5": 842570.0, "6": -1549201.0, "7": 962015.0,
        },
        "eta_J_mol_K": {"0": -16.736, "7": 62.76},
    },
    {
        "pair": ["CaO", "MgO"],
        "expansion": "pair_fraction",
        "expansion_oxide": "CaO",
        "omega_J_mol": {"0": 45329.0, "1": -30583.0},
        "eta_J_mol_K": {},
    },
    {
        "pair": ["CaO", "FeO"],
        "expansion": "pair_fraction",
        "expansion_oxide": "FeO",
        "omega_J_mol": {"0": -82362.0, "7": -40052.0},
        "eta_J_mol_K": {"0": -20.92},
    },
    {
        "pair": ["FeO", "MgO"],
        "expansion": "constant",
        "expansion_oxide": None,
        "omega_J_mol": {"0": 3347.0},
        "eta_J_mol_K": {},
    },
]
PARAMETER_PROVENANCE = [
    {
        "pair": "MgO–SiO2",
        "source": "Wu 1992 thesis",
        "locator": "printed p. 114, PDF p. 148, Eqs. 2-3-5/6",
        "expansion_variable": "Y_SiO2",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange",
        "cross_check": "byte-identical to the existing Wu 1993 ISIJ Eqs. 7–8 set",
    },
    {
        "pair": "CaO–SiO2",
        "source": "Wu 1992 thesis",
        "locator": "printed p. 118, PDF p. 152, Eqs. 2-3-7/8",
        "expansion_variable": "Y_SiO2",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange",
        "cross_check": "Hudon, Jung & Baker 2004 JGR 109 B03207, Eq. 14 at P=0",
    },
    {
        "pair": "FeO–SiO2",
        "source": "Wu 1992 thesis",
        "locator": "printed p. 122, PDF p. 156, Eqs. 2-3-9/10",
        "expansion_variable": "Y_SiO2; total Fe as FeO at Fe saturation",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange",
        "cross_check": "Wu et al. 1993 ISIJ 33, pp. 30–31, Eqs. 9–10",
    },
    {
        "pair": "CaO–MgO",
        "source": "Wu 1992 thesis",
        "locator": "printed p. 181, PDF p. 215, Eq. 2-3-48",
        "expansion_variable": "Y_CaO/(Y_CaO+Y_MgO)",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange; eta=0",
        "cross_check": "Wu 1993 JACerS set, also reprinted by Hudon 2004 and Konar 2018",
    },
    {
        "pair": "CaO–FeO",
        "source": "Wu 1992 thesis",
        "locator": "printed p. 173, PDF p. 207, Eqs. 2-3-40/41",
        "expansion_variable": "Y_FeO/(Y_CaO+Y_FeO)",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange",
        "cross_check": "direct page-image transcription",
    },
    {
        "pair": "FeO–MgO",
        "source": "Wu 1992 thesis",
        "locator": "printed p. 183, PDF p. 217, Eq. 2-3-50",
        "expansion_variable": "constant",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange; eta=0",
        "cross_check": "three Wu-group sources print 3347 J/mol and eta=0",
    },
]
MODEL_BASIS_PROVENANCE = {
    "source": "Wu 1992 thesis",
    "locator": "printed p. 59, PDF p. 93, model-basis parameters",
    "expansion_variable": "none; coordination numbers are dimensionless",
    "cross_check": "Pelton–Blander 1986 variant with z=2",
}
MQM_BLOCK = {
    "model": "wu-1993-pair-approximation-toop",
    "free_pool": ["CaO", "MgO", "FeO", "SiO2"],
    "coordination_numbers": {
        "CaO": 1.37744375,
        "MgO": 1.37744375,
        "FeO": 1.37744375,
        "SiO2": 2.7548875,
    },
    # Keep the existing MgO–SiO2 coefficient mapping and values unchanged.
    "omega_J_mol": {
        "constant": -86090.0,
        "Y_Si": -48974.0,
        "Y_Si^7": 328109.0,
    },
    "eta_J_mol_K": {"Y_Si": -37.656, "Y_Si^7": 125.52},
    "binary_parameters": PAIR_PARAMETERS,
    "interpolation": (
        "Wu 1992 thesis, printed p. 291, PDF p. 325, Eq. 4-1-8a: "
        "SiO2 is the asymmetric component; "
        "silica-basic pairs use full-pool Y_SiO2 and basic-basic pairs "
        "use the pair-normalized equivalent fraction of the named oxide."
    ),
    "T_range_K": [1200.0, 3000.0],
    "replaced_reactions": list(REPLACED_REACTIONS),
    "standard_state_conversion": (
        "none in the embedded Gibbs function; parent standards remain "
        "the loaded D066 v4 liquid references"
    ),
    "citation": SOURCE_CITATION,
    "parameter_provenance": PARAMETER_PROVENANCE,
    "model_basis_provenance": MODEL_BASIS_PROVENANCE,
    "model_basis": (
        "Pelton–Blander 1986 variant, z=2, b_SiO2=1.3774, "
        "b_MO=0.6887; stored z_SiO2=2.7548875 and z_MO=1.37744375; "
        "Wu 1992 thesis printed p. 59, PDF p. 93"
    ),
    "ternary_limit": (
        "No ternary coefficients are added. Wu 1992 Table 4-7 reports "
        "CaO-MgO-SiO2 ternary terms about zero and marks "
        "CaO–FeO–SiO2 as optimized, but its compatible ternary coefficients "
        "are not available in the published source set; those compositions "
        "are binary-derived Toop predictions, not the optimized "
        "CaO–FeO–SiO2 assessment."
    ),
}


def build() -> dict:
    pack = json.loads(BASE.read_text(encoding="utf-8"))
    v1_block = json.loads(V1_PACK.read_text(encoding="utf-8"))["mqm_candidate"]
    for key in ("omega_J_mol", "eta_J_mol_K"):
        if json.dumps(
            MQM_BLOCK[key], ensure_ascii=False, separators=(",", ":")
        ) != json.dumps(
            v1_block[key], ensure_ascii=False, separators=(",", ":")
        ):
            raise ValueError(f"the existing MgO–SiO2 {key} bytes must be preserved")
    if pack.get("imcc_sf04_datapack_version") != "1.0.6-d066-v4":
        raise ValueError("unexpected default D066 base pack version")
    if pack.get("model_id") != MODEL_ID or len(pack.get("rows", [])) != 38:
        raise ValueError("unexpected D066 base pack identity or row count")

    core_row_digest, standards_digest = _d066_core_content_digests(pack)
    for row in pack["rows"]:
        if row["complex"] in REPLACED_REACTIONS:
            row["active"] = False
            row["inactive_reason"] = INACTIVE_REASON

    pack["created"] = "2026-12-01"
    pack["imcc_sf04_datapack_version"] = VERSION
    pack["model"] = (
        "Opt-in fixed Wu 1993 CaO–MgO–FeO–SiO2 free-pool MQM candidate; "
        "simple binary silicate associations are inactive; not the default."
    )
    pack["pack_arithmetic"] = (
        "D066 v4 coefficients and liquid standards are retained; five simple "
        "binary silicate associations are inactive and the fixed Wu 1993 "
        "Toop-interpolated free-pool Gibbs block supplies CaO–MgO–FeO–SiO2 "
        "mixing."
    )
    pack["sources"]["WU1993-MQM"] = {
        "citation": SOURCE_CITATION,
        "doi": "10.2355/isijinternational.33.26",
    }
    pack["sources"]["WU1992-THESIS"] = {
        "citation": "Wu, P. (1992), Multicomponent Oxide Thermodynamics, PhD thesis.",
        "table": "Chapter 2 binary parameters and Chapter 4 interpolation",
    }
    pack["sources"]["HUDON2004-CAS"] = {
        "citation": (
            "Hudon, Jung & Baker (2004), JGR 109, B03207, "
            "DOI 10.1029/2003JB002659."
        ),
        "table": "Eq. 14, P=0 CaO–SiO2 cross-check",
    }
    pack["mqm_candidate"] = copy.deepcopy(MQM_BLOCK)
    pack["candidate_provenance"] = {
        "status": "opt-in fixed-parameter candidate; not the default",
        "basis": (
            "D066 v4 with the five simple binary silicate association rows "
            "inactive and fixed Wu 1993 pair-approximation excess Gibbs energy "
            "on the free CaO/MgO/FeO/SiO2 pool."
        ),
        "parameter_status": "published binary values transcribed; no fitting or refitting",
        "d066_core_content": {
            "rows_sha256": core_row_digest,
            "common_parent_liquid_standards_sha256": standards_digest,
            "basis": (
                "All D066 v4 row coefficients, parent standards, and retained "
                "associates are carried unchanged; only the five simple "
                "binary silicate rows are inactive."
            ),
        },
        "inactive_rows": {
            name: INACTIVE_REASON for name in REPLACED_REACTIONS
        },
        "retained_associates": [
            "CaMgSi2O6", "Ca2MgSi2O7", "Mg2Al4Si5O18",
        ],
        "model_basis": MQM_BLOCK["model_basis"],
        "model_basis_provenance": copy.deepcopy(MODEL_BASIS_PROVENANCE),
        "interpolation": MQM_BLOCK["interpolation"],
        "parameter_provenance": copy.deepcopy(PARAMETER_PROVENANCE),
        "ternary_limit": MQM_BLOCK["ternary_limit"],
        "source": SOURCE_CITATION,
    }
    pack.setdefault("errata", []).append({
        "version": VERSION,
        "change": (
            "Adds an opt-in fixed Wu 1993 CaO–MgO–FeO–SiO2 free-pool MQM "
            "candidate with asymmetric Toop interpolation; the default pack "
            "is unchanged."
        ),
    })
    return pack


def write_or_check_pack(*, write: bool) -> int:
    generated = json.dumps(build(), indent=2, ensure_ascii=False) + "\n"
    if write:
        DESTINATION.write_text(generated, encoding="utf-8")
        print(f"wrote {DESTINATION.relative_to(ROOT)}")
        return 0
    if not DESTINATION.exists() or DESTINATION.read_text(encoding="utf-8") != generated:
        print(f"{DESTINATION.relative_to(ROOT)} is stale; run with --write")
        return 1
    print(f"{DESTINATION.relative_to(ROOT)} is current")
    return 0


def write_or_check_liquid_standards(*, write: bool) -> int:
    digest = load_datapack(DESTINATION).binding_digest
    base_digest = load_datapack(BASE).binding_digest
    if not digest or not base_digest:
        print("candidate or D066 v4 pack has no binding digest")
        return 1
    registry = json.loads(LIQUID_STANDARDS.read_text(encoding="utf-8"))
    entries = registry.get("packs")
    if not isinstance(entries, dict) or not isinstance(entries.get(base_digest), dict):
        print("D066 v4 has no liquid-standards declaration")
        return 1
    declaration = copy.deepcopy(entries[base_digest])
    declaration["file"] = DESTINATION.name
    declaration["model_id"] = MODEL_ID
    declaration["version"] = VERSION
    declaration["standard_citations"] = {
        oxide: citation.replace(BASE.name, DESTINATION.name)
        for oxide, citation in declaration["standard_citations"].items()
    }
    if write:
        for stale_digest, entry in list(entries.items()):
            if isinstance(entry, dict) and entry.get("file") == DESTINATION.name:
                entries.pop(stale_digest)
        entries[digest] = declaration
        LIQUID_STANDARDS.write_text(
            json.dumps(registry, indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
        print(f"registered liquid standards for binding digest {digest}")
        return 0
    if entries.get(digest) != declaration:
        print(f"liquid-standards declaration is stale for {DESTINATION.name}")
        return 1
    print(f"liquid-standards declaration is current for {DESTINATION.name}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if write_or_check_pack(write=args.write):
        return 1
    return write_or_check_liquid_standards(write=args.write)


if __name__ == "__main__":
    raise SystemExit(main())
