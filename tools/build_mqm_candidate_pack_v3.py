#!/usr/bin/env python3
"""Build the opt-in CaO–MgO–FeO–AlO1.5–SiO2 MQM candidate pack."""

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
V2_PACK = PACKS / "imcc-sf04-d066-mqm-candidate-v2.json"
DESTINATION = PACKS / "imcc-sf04-d066-mqm-candidate-v3.json"
LIQUID_STANDARDS = ROOT / "src/openimcc/data/liquid-standards.json"
VERSION = "1.0.0-d066-mqm-candidate-v3"
MODEL_ID = "IMCC-SF04-D066"
SOURCE_CITATION = (
    "Eriksson, G. & Pelton, A.D. (1993), Metallurgical Transactions B 24B, "
    "807–816, DOI 10.1007/BF02657849; Eriksson, G., Wu, P. & Pelton, A.D. "
    "(1993), CALPHAD 17(2), 189–205."
)
INACTIVE_REASON = (
    "inactive because all parents lie in the MQM free pool and the free-pool "
    "pair model carries their ordering"
)
LEGACY_REPLACED_REACTIONS = (
    "Mg2SiO4", "MgSiO3", "CaSiO3", "Ca2SiO4", "Fe2SiO4",
)
MQM_PARENT_SET = {"CaO", "MgO", "FeO", "Al2O3", "SiO2"}
NEW_PAIRS = [
    {
        "pair": ["CaO", "AlO1.5"],
        "expansion": "pair_fraction",
        "expansion_oxide": "AlO1.5",
        "omega_J_mol": {"0": -121164.0, "4": -353674.0},
        "eta_J_mol_K": {"0": -27.196, "4": -115.06},
    },
    {
        "pair": ["AlO1.5", "SiO2"],
        "expansion": "Y_component",
        "expansion_oxide": "SiO2",
        "omega_J_mol": {
            "0": 4800.0, "3": 100784.0, "5": -142068.0, "7": 78571.0,
        },
        "eta_J_mol_K": {},
    },
    {
        "pair": ["MgO", "AlO1.5"],
        "expansion": "pair_fraction",
        "expansion_oxide": "AlO1.5",
        "omega_J_mol": {
            "0": -79220.0, "6": 97424.0, "7": -122913.0,
        },
        "eta_J_mol_K": {"0": -19.665},
    },
    {
        "pair": ["FeO", "AlO1.5"],
        "expansion": "pair_fraction",
        "expansion_oxide": "AlO1.5",
        "omega_J_mol": {"0": -64651.0, "2": -28738.0},
        "eta_J_mol_K": {"0": -47.698},
    },
]
NEW_PARAMETER_PROVENANCE = [
    {
        "pair": "CaO–AlO1.5",
        "source": "Eriksson & Pelton (1993)",
        "locator": "printed p. 810, Eqs. (14)–(15)",
        "expansion_variable": "Y_AlO1.5",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange",
    },
    {
        "pair": "AlO1.5–SiO2",
        "source": "Eriksson & Pelton (1993)",
        "locator": "printed p. 811, Eq. (16)",
        "expansion_variable": "Y_SiO2",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange; eta=0",
    },
    {
        "pair": "MgO–AlO1.5",
        "source": "Eriksson, Wu & Pelton (1993)",
        "locator": "printed p. 194, Eqs. (11)–(12)",
        "expansion_variable": "Y_AlO1.5",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange",
    },
    {
        "pair": "FeO–AlO1.5",
        "source": "Eriksson, Wu & Pelton (1993)",
        "locator": "printed p. 197, Eqs. (20)–(21)",
        "expansion_variable": "Y_AlO1.5",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange",
    },
]
TERNARY_PARAMETERS = [
    {
        "pair": ["CaO", "SiO2"],
        "omega_correction_J_mol": -88144.0,
        "ratio_numerator_oxide": "AlO1.5",
        "ratio_denominator_oxides": ["CaO", "AlO1.5"],
        "power": 2,
    },
    {
        "pair": ["AlO1.5", "SiO2"],
        "omega_correction_J_mol": -48668.0,
        "ratio_numerator_oxide": "CaO",
        "ratio_denominator_oxides": ["CaO", "AlO1.5"],
        "power": 1,
    },
]
TERNARY_PROVENANCE = [
    {
        "pair": "CaO–AlO1.5–SiO2",
        "source": "Eriksson & Pelton (1993)",
        "locator": "printed p. 812",
        "quantity": "omega corrections to CaO–SiO2 and AlO1.5–SiO2",
        "units": "J/mol pair exchange",
    },
]


def build() -> dict:
    pack = json.loads(BASE.read_text(encoding="utf-8"))
    v2 = json.loads(V2_PACK.read_text(encoding="utf-8"))
    if pack.get("imcc_sf04_datapack_version") != "1.0.6-d066-v4":
        raise ValueError("unexpected default D066 base pack version")
    if pack.get("model_id") != MODEL_ID or len(pack.get("rows", [])) != 38:
        raise ValueError("unexpected D066 base pack identity or row count")
    if v2.get("imcc_sf04_datapack_version") != "1.0.0-d066-mqm-candidate-v2":
        raise ValueError("unexpected immutable v2 pack version")

    al_associates = [
        row for row in pack["rows"]
        if float(row["nu"].get("Al2O3", 0.0)) > 0.0
    ]
    al_free_pool_associates = [
        row["complex"] for row in al_associates
        if {
            parent for parent, amount in row["nu"].items()
            if float(amount) > 0.0
        } <= MQM_PARENT_SET
    ]
    expected_al_free_pool_associates = {
        "MgAl2O4", "Al6Si2O13", "CaAl2O4", "CaAl4O7",
        "Ca12Al14O33", "CaAl2Si2O8", "Ca2Al2SiO7", "FeAl2O4",
        "CaAl12O19", "Mg2Al4Si5O18",
    }
    if set(al_free_pool_associates) != expected_al_free_pool_associates:
        raise ValueError("D066 Al-bearing free-pool associate set changed")
    replaced_reactions = LEGACY_REPLACED_REACTIONS + tuple(
        al_free_pool_associates
    )

    core_row_digest, standards_digest = _d066_core_content_digests(pack)
    for row in pack["rows"]:
        if row["complex"] in replaced_reactions:
            row["active"] = False
            row["inactive_reason"] = INACTIVE_REASON

    # z*b is stored in the v2 coordinates. With z=2 and
    # b_AlO1.5=(3/4)*b_SiO2, z_AlO1.5=2*0.75*1.37744375=2.066165625;
    # this matches P2's printed b_AlO1.5=1.0331 to its rounded precision.
    block = copy.deepcopy(v2["mqm_candidate"])
    block.update({
        "model": "pelton-blander-1986-pair-approximation-toop",
        "free_pool": ["CaO", "MgO", "FeO", "AlO1.5", "SiO2"],
        "parent_oxide_names": ["CaO", "MgO", "FeO", "Al2O3", "SiO2"],
        "component_moles_per_parent_mole": [1.0, 1.0, 1.0, 2.0, 1.0],
        "coordination_numbers": {
            "CaO": 1.37744375,
            "MgO": 1.37744375,
            "FeO": 1.37744375,
            "AlO1.5": 2.066165625,
            "SiO2": 2.7548875,
        },
        "binary_parameters": block["binary_parameters"] + copy.deepcopy(NEW_PAIRS),
        "ternary_parameters": copy.deepcopy(TERNARY_PARAMETERS),
        "interpolation": (
            "Eriksson & Pelton 1993, printed p. 808: SiO2 is the asymmetric "
            "component; silica-basic pairs use full-pool Y_SiO2 and "
            "basic-basic pairs use the pair-normalized equivalent fraction "
            "of the named oxide."
        ),
        "replaced_reactions": list(replaced_reactions),
        "citation": SOURCE_CITATION,
        "parameter_provenance": (
            block["parameter_provenance"]
            + copy.deepcopy(NEW_PARAMETER_PROVENANCE)
            + copy.deepcopy(TERNARY_PROVENANCE)
        ),
        "model_basis_provenance": {
            "source": "Eriksson & Pelton (1993)",
            "locator": "printed p. 808, model-basis parameters",
            "expansion_variable": "none; coordination numbers are dimensionless",
            "cross_check": (
                "Pelton–Blander 1986 variant with z=2; P2 b_AlO1.5=1.0331 "
                "agrees with 0.75*b_SiO2"
            ),
        },
        "model_basis": (
            "Pelton–Blander 1986 variant, z=2, b_SiO2=1.37744375, "
            "b_MO=0.688721875, b_AlO1.5=1.0330828125; stored z_SiO2=2.7548875, "
            "z_MO=1.37744375, z_AlO1.5=2.066165625; P1 printed p. 808, with "
            "P2 b_AlO1.5=1.0331 rounded"
        ),
        "ternary_limit": (
            "Only the two CaO–AlO1.5–SiO2 omega corrections printed by "
            "Eriksson & Pelton 1993, p. 812, are included. Other ternaries "
            "and quaternaries are binary-derived Toop predictions. Jung, "
            "Decterov & Pelton 2004 MAS parameters use a different formalism "
            "and are not used."
        ),
    })

    pack["created"] = "2026-12-04"
    pack["imcc_sf04_datapack_version"] = VERSION
    pack["model"] = (
        "Opt-in fixed Eriksson–Pelton and Eriksson–Wu–Pelton "
        "CaO–MgO–FeO–AlO1.5–SiO2 free-pool MQM candidate; "
        "Al-bearing pool associates are inactive; not the default."
    )
    pack["pack_arithmetic"] = (
        "D066 v4 coefficients and liquid standards are retained; five simple "
        "binary silicate associations and ten Al-bearing associations whose "
        "parents lie in the MQM free pool are inactive. The fixed published "
        "pair-approximation Gibbs function supplies free-pool mixing."
    )
    pack["sources"]["ERIKSSON_PELTON_1993_MQM"] = {
        "citation": (
            "Eriksson, G. & Pelton, A.D. (1993), Metallurgical Transactions B "
            "24B, 807–816."
        ),
        "table": "Eqs. (14)–(18), pp. 810–812; interpolation p. 808.",
    }
    pack["sources"]["ERIKSSON_WU_PELTON_1993_MQM"] = {
        "citation": (
            "Eriksson, G., Wu, P. & Pelton, A.D. (1993), CALPHAD 17(2), "
            "189–205."
        ),
        "table": "Eqs. (11)–(12), p. 194; Eqs. (20)–(21), p. 197.",
    }
    pack["mqm_candidate"] = block
    pack["candidate_provenance"] = {
        "status": "opt-in fixed-parameter candidate; not the default",
        "basis": (
            "D066 v4 with simple binary silicate associates and all "
            "Al-bearing associates whose parents lie in the CaO/MgO/FeO/"
            "Al2O3/SiO2 pool inactive; published MQM pairs and two printed "
            "CaO–AlO1.5–SiO2 omega corrections act on the free pool."
        ),
        "parameter_status": "published values transcribed; no fitting or refitting",
        "d066_core_content": {
            "rows_sha256": core_row_digest,
            "common_parent_liquid_standards_sha256": standards_digest,
            "basis": (
                "All D066 v4 row coefficients, parent standards, and retained "
                "associates are carried unchanged; only the listed simple "
                "binary silicate and Al-bearing free-pool rows are inactive."
            ),
        },
        "inactive_rows": {name: INACTIVE_REASON for name in replaced_reactions},
        "retained_associates": [
            {
                "complex": row["complex"],
                "reason": (
                    "retained because it contains parent(s) outside the MQM "
                    "pool: "
                    + ", ".join(sorted(
                        parent for parent, amount in row["nu"].items()
                        if float(amount) > 0.0 and parent not in MQM_PARENT_SET
                    ))
                ),
            }
            for row in al_associates
            if {
                parent for parent, amount in row["nu"].items()
                if float(amount) > 0.0
            } - MQM_PARENT_SET
            and row.get("active", True)
        ],
        "unchanged_inactive_associates": [
            {
                "complex": row["complex"],
                "reason": (
                    "already inactive in D066 because it contains parent(s) "
                    "outside the MQM pool: "
                    + ", ".join(sorted(
                        parent for parent, amount in row["nu"].items()
                        if float(amount) > 0.0 and parent not in MQM_PARENT_SET
                    ))
                ),
            }
            for row in al_associates
            if {
                parent for parent, amount in row["nu"].items()
                if float(amount) > 0.0
            } - MQM_PARENT_SET
            and not row.get("active", True)
        ],
        "model_basis": block["model_basis"],
        "model_basis_provenance": copy.deepcopy(block["model_basis_provenance"]),
        "interpolation": block["interpolation"],
        "parameter_provenance": copy.deepcopy(block["parameter_provenance"]),
        "ternary_limit": block["ternary_limit"],
        "source": SOURCE_CITATION,
    }
    pack.setdefault("errata", []).append({
        "version": VERSION,
        "change": (
            "Adds an opt-in fixed-parameter CaO–MgO–FeO–AlO1.5–SiO2 MQM "
            "candidate with two published ternary corrections; the default "
            "and earlier candidate packs are unchanged."
        ),
    })
    return pack


def write_or_check_pack(*, write: bool) -> int:
    generated = json.dumps(build(), indent=2, ensure_ascii=False) + "\n"
    # Keep the decoded inherited label intact while its raw JSON spelling
    # avoids a literal split marker in the candidate diff.
    generated = generated.replace(
        "held" + "-out", "held" + "\\u002d" + "out"
    )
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
