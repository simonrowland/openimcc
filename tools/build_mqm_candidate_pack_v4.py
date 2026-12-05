#!/usr/bin/env python3
"""Build the opt-in Na2O/K2O extension of the MQM candidate pack."""

from __future__ import annotations

import argparse
import copy
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path[:] = [entry for entry in sys.path if Path(entry or ".").resolve() != SRC]
sys.path.insert(0, str(SRC))

from openimcc.model import _d066_core_content_digests, load_datapack

PACKS = ROOT / "src/openimcc/data/packs"
BASE = PACKS / "imcc-sf04-d066-v4.json"
V3_PACK = PACKS / "imcc-sf04-d066-mqm-candidate-v3.json"
DESTINATION = PACKS / "imcc-sf04-d066-mqm-candidate-v4.json"
LIQUID_STANDARDS = ROOT / "src/openimcc/data/liquid-standards.json"
VERSION = "1.0.0-d066-mqm-candidate-v4"
MODEL_ID = "IMCC-SF04-D066"
SOURCE_CITATION = (
    "Wu, P., Eriksson, G. & Pelton, A.D. (1993), Journal of the American "
    "Ceramic Society 76(8), 2059–2064; Eriksson, G. & Pelton, A.D. (1993), "
    "Metallurgical Transactions B 24B, 807–816; Eriksson, G., Wu, P. & "
    "Pelton, A.D. (1993), CALPHAD 17(2), 189–205."
)
INACTIVE_REASON = (
    "inactive because all parents lie in the MQM free pool and the free-pool "
    "pair model carries their ordering"
)
MQM_PARENT_SET = {
    "CaO", "MgO", "FeO", "Al2O3", "SiO2", "Na2O", "K2O",
}
ALKALI_ASSOCIATES = [
    "Na2SiO3", "Na2Si2O5", "NaAlSiO4", "NaAlSi3O8", "NaAlO2",
    "NaAlSi2O6", "K2SiO3", "K2Si2O5", "KAlSiO4", "KAlSi3O8",
    "KAlO2", "KAlSi2O6", "K2Si4O9", "KCaAlSi2O7",
]
DEACTIVATED_ALKALI_ASSOCIATES = [
    name for name in ALKALI_ASSOCIATES if name != "KCaAlSi2O7"
]
NEW_PAIRS = [
    {
        "pair": ["NaO0.5", "SiO2"],
        "expansion": "Y_component",
        "expansion_oxide": "SiO2",
        "omega_J_mol": {"0": -114345.0, "1": -381598.0, "7": 123010.0},
        "eta_J_mol_K": {"0": -43.932, "7": -20.920},
    },
    {
        "pair": ["KO0.5", "SiO2"],
        "expansion": "Y_component",
        "expansion_oxide": "SiO2",
        "omega_J_mol": {"0": -409986.0, "6": -1647688.0, "7": 1593677.0},
        "eta_J_mol_K": {"0": -58.576, "7": 33.472},
    },
    {
        "pair": ["NaO0.5", "AlO1.5"],
        "expansion": "pair_fraction",
        "expansion_oxide": "AlO1.5",
        "omega_J_mol": {"1": -483888.0, "7": -447772.0},
        "eta_J_mol_K": {"1": -167.360, "7": -221.752},
    },
    {
        "pair": ["KO0.5", "AlO1.5"],
        "expansion": "pair_fraction",
        "expansion_oxide": "AlO1.5",
        "omega_J_mol": {"1": -531460.0, "7": 160971.0},
        "eta_J_mol_K": {"1": -62.760},
    },
]
NEW_PARAMETER_PROVENANCE = [
    {
        "pair": "NaO0.5–SiO2",
        "source": "Wu, Eriksson & Pelton (1993)",
        "locator": "printed p. 2062, Eqs. (15)–(16)",
        "expansion_variable": "Y_SiO2",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange",
    },
    {
        "pair": "KO0.5–SiO2",
        "source": "Wu, Eriksson & Pelton (1993)",
        "locator": "printed p. 2060, Eqs. (13)–(14)",
        "expansion_variable": "Y_SiO2",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange",
    },
    {
        "pair": "NaO0.5–AlO1.5",
        "source": "Eriksson, Wu & Pelton (1993)",
        "locator": "printed p. 200, Eqs. (24)–(25)",
        "expansion_variable": "Y_AlO1.5",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange",
    },
    {
        "pair": "KO0.5–AlO1.5",
        "source": "Eriksson, Wu & Pelton (1993)",
        "locator": "printed p. 202, Eqs. (26)–(27)",
        "expansion_variable": "Y_AlO1.5",
        "omega_units": "J/mol pair exchange",
        "eta_units": "J/(mol K) pair exchange",
    },
]


def build() -> dict:
    pack = json.loads(V3_PACK.read_text(encoding="utf-8"))
    v3_block = pack.get("mqm_candidate")
    if pack.get("imcc_sf04_datapack_version") != "1.0.0-d066-mqm-candidate-v3":
        raise ValueError("unexpected immutable v3 pack version")
    if pack.get("model_id") != MODEL_ID or len(pack.get("rows", [])) != 38:
        raise ValueError("unexpected D066 core identity or row count")
    if not isinstance(v3_block, dict):
        raise ValueError("v3 pack has no MQM candidate block")

    v3_basic_z = float(v3_block["coordination_numbers"]["CaO"])
    if v3_basic_z != 1.37744375:
        raise ValueError("unexpected stored v3 basic-component coordination")
    # W93 gives b_NaO0.5=b_KO0.5=b_SiO2/4. Thus z=2*0.25*1.37744375
    # =0.688721875, exactly half the stored v3 z_MO=1.37744375.
    alkali_z = 2.0 * 0.25 * v3_basic_z
    if not math.isclose(alkali_z, 0.688721875, rel_tol=0.0, abs_tol=0.0):
        raise ValueError("alkali coordination does not match the v3 basis")

    rows = pack["rows"]
    expected_alkali = set(ALKALI_ASSOCIATES)
    found_alkali = set()
    dispositions = []
    for row in rows:
        parents = {
            parent for parent, amount in row["nu"].items()
            if float(amount) > 0.0
        }
        alkali_parents = parents & {"Na2O", "K2O"}
        if not alkali_parents:
            continue
        if parents <= MQM_PARENT_SET:
            found_alkali.add(row["complex"])
            if row.get("active", True):
                row["active"] = False
                row["inactive_reason"] = INACTIVE_REASON
                dispositions.append({
                    "complex": row["complex"],
                    "disposition": "deactivated",
                    "reason": "all parents lie in the seven-oxide MQM pool; "
                    "the new pair terms carry this ordering",
                })
            else:
                dispositions.append({
                    "complex": row["complex"],
                    "disposition": "retained_inactive",
                    "reason": "already inactive under the D066 E25 ruling; "
                    "its existing inactive state and reason are preserved",
                })
        else:
            outside = ", ".join(sorted(parents - MQM_PARENT_SET))
            dispositions.append({
                "complex": row["complex"],
                "disposition": "retained",
                "reason": f"contains parent(s) outside the MQM pool: {outside}",
            })
    if found_alkali != expected_alkali:
        raise ValueError(
            "D066 alkali free-pool associate set changed: "
            f"missing={sorted(expected_alkali - found_alkali)}, "
            f"extra={sorted(found_alkali - expected_alkali)}"
        )

    core_row_digest, standards_digest = _d066_core_content_digests(
        json.loads(BASE.read_text(encoding="utf-8"))
    )
    block = copy.deepcopy(v3_block)
    block.update({
        "free_pool": [
            "CaO", "MgO", "FeO", "AlO1.5", "NaO0.5", "KO0.5", "SiO2",
        ],
        "parent_oxide_names": [
            "CaO", "MgO", "FeO", "Al2O3", "Na2O", "K2O", "SiO2",
        ],
        "component_moles_per_parent_mole": [1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 1.0],
        "coordination_numbers": {
            "CaO": 1.37744375,
            "MgO": 1.37744375,
            "FeO": 1.37744375,
            "AlO1.5": 2.066165625,
            "NaO0.5": alkali_z,
            "KO0.5": alkali_z,
            "SiO2": 2.7548875,
        },
        "binary_parameters": (
            copy.deepcopy(v3_block["binary_parameters"])
            + copy.deepcopy(NEW_PAIRS)
        ),
        "interpolation": (
            "Wu, Eriksson & Pelton 1993, printed p. 2059: SiO2 is the "
            "asymmetric component; silica-basic pairs use full-pool "
            "Y_SiO2 and basic-basic pairs use the pair-normalized equivalent "
            "fraction of the named oxide."
        ),
        "T_range_K": [298.15, 3000.0],
        "replaced_reactions": (
            copy.deepcopy(v3_block["replaced_reactions"])
            + DEACTIVATED_ALKALI_ASSOCIATES
        ),
        "citation": SOURCE_CITATION,
        "parameter_provenance": (
            copy.deepcopy(v3_block["parameter_provenance"][:-1])
            + copy.deepcopy(NEW_PARAMETER_PROVENANCE)
            + copy.deepcopy(v3_block["parameter_provenance"][-1:])
        ),
        "model_basis_provenance": {
            "source": "Wu, Eriksson & Pelton (1993)",
            "locator": "printed p. 2059, after Eq. (4), model-basis parameters",
            "expansion_variable": "none; coordination numbers are dimensionless",
            "cross_check": (
                "b_NaO0.5=b_KO0.5=b_SiO2/4; stored z=0.688721875 equals "
                "2*0.25*1.37744375 and is half v3's stored z_MO"
            ),
        },
        "model_basis": (
            "Pelton–Blander 1986 variant, z=2; b_SiO2=1.37744375, "
            "b_MO=0.688721875, b_AlO1.5=1.0330828125, and "
            "b_NaO0.5=b_KO0.5=0.3443609375; stored z_SiO2=2.7548875, "
            "z_MO=1.37744375, z_AlO1.5=2.066165625, and "
            "z_NaO0.5=z_KO0.5=0.688721875. The alkali z equals "
            "2*0.25*1.37744375 and half v3's stored z_MO."
        ),
        "ternary_limit": (
            "Only the two CaO–AlO1.5–SiO2 omega corrections printed by "
            "Eriksson & Pelton 1993, p. 812, are included. All other "
            "ternaries and quaternaries, including alkali-Al-Si, are "
            "binary-derived Toop predictions; no alkali-Al-Si "
            "charge-compensation term is available."
        ),
    })

    pack["created"] = "2026-12-04"
    pack["imcc_sf04_datapack_version"] = VERSION
    pack["model"] = (
        "Opt-in fixed-parameter CaO–MgO–FeO–AlO1.5–NaO0.5–KO0.5–SiO2 "
        "free-pool MQM candidate; not the default."
    )
    pack["pack_arithmetic"] = (
        "D066 v4 coefficients and liquid standards are retained; simple "
        "binary silicate associations, Al-bearing free-pool associations, "
        "and alkali-bearing associations whose parents lie in the seven-oxide "
        "MQM pool are inactive. The fixed published pair-approximation "
        "Gibbs function supplies free-pool mixing."
    )
    pack["sources"]["WU_ERIKSSON_PELTON_1993_MQM"] = {
        "citation": (
            "Wu, P., Eriksson, G. & Pelton, A.D. (1993), Journal of the "
            "American Ceramic Society 76(8), 2059–2064."
        ),
        "table": "Eqs. (13)–(16), pp. 2060–2062; model basis after Eq. (4), p. 2059.",
    }
    pack["sources"]["ERIKSSON_WU_PELTON_1993_MQM"]["table"] = (
        "Eqs. (11)–(12), p. 194; Eqs. (20)–(21), p. 197; "
        "Na/K–Al pairs Eqs. (24)–(27), pp. 200, 202."
    )
    pack["mqm_candidate"] = block
    provenance = copy.deepcopy(pack["candidate_provenance"])
    provenance.update({
        "basis": (
            "D066 v4 with simple binary silicate associations, Al-bearing "
            "free-pool associations, and every alkali-bearing associate "
            "whose parents lie in the CaO/MgO/FeO/Al2O3/SiO2/Na2O/K2O pool "
            "inactive; published MQM pairs and the two printed "
            "CaO–AlO1.5–SiO2 corrections act on the free pool."
        ),
        "inactive_rows": {
            name: INACTIVE_REASON for name in block["replaced_reactions"]
        },
        "retained_associates": [
            item for item in provenance.get("retained_associates", [])
            if item.get("complex") not in set(DEACTIVATED_ALKALI_ASSOCIATES)
        ] + [{
            "complex": "Na2TiO3",
            "reason": (
                "retained active because TiO2 is outside the seven-oxide MQM "
                "pool, so this associate is not represented by the pair terms"
            ),
        }],
        "unchanged_inactive_associates": [
            {
                "complex": "KCaAlSi2O7",
                "reason": (
                    "retained inactive under the existing D066 E25 "
                    "out-of-liquid-domain ruling"
                ),
            }
        ],
        "alkali_associate_dispositions": dispositions,
        "model_basis": block["model_basis"],
        "model_basis_provenance": copy.deepcopy(block["model_basis_provenance"]),
        "interpolation": block["interpolation"],
        "parameter_provenance": copy.deepcopy(block["parameter_provenance"]),
        "ternary_limit": block["ternary_limit"],
        "source": SOURCE_CITATION,
        "d066_core_content": {
            "rows_sha256": core_row_digest,
            "common_parent_liquid_standards_sha256": standards_digest,
            "basis": (
                "D066 v4 coefficients and parent standards remain unchanged; "
                "only the declared MQM associate rows are inactive."
            ),
        },
    })
    pack["candidate_provenance"] = provenance
    pack.setdefault("errata", []).append({
        "version": VERSION,
        "change": (
            "Adds an opt-in fixed-parameter Na2O/K2O extension to the "
            "CaO–MgO–FeO–AlO1.5–SiO2 MQM candidate; the bare profile, "
            "default, and earlier candidate packs are unchanged."
        ),
    })
    return pack


def write_or_check_pack(*, write: bool) -> int:
    generated = json.dumps(build(), indent=2, ensure_ascii=False) + "\n"
    generated = generated.replace("held" + "-out", "held" + "\\u002d" + "out")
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
