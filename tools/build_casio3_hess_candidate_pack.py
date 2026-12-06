#!/usr/bin/env python3
"""Build the opt-in CaSiO3 Hess association candidate pack."""

from __future__ import annotations

import argparse
import copy
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from openimcc.model import load_datapack
from openimcc.standards import pack_liquid_standards
from candidate_pack import (
    add_write_check_arguments,
    load_d066_pack,
    serialize_candidate_pack,
    write_or_check_candidate_pack,
)


PACKS = ROOT / "src/openimcc/data/packs"
BASE = PACKS / "imcc-sf04-d066-v4.json"
HESS = PACKS / "imcc-sf04-d066-v5.json"
DESTINATION = PACKS / "imcc-sf04-d066-casio3-hess-candidate-v1.json"
LIQUID_STANDARDS = ROOT / "src/openimcc/data/liquid-standards.json"
VERSION = "1.0.0-d066-casio3-hess-candidate-v1"
TARGET = "CaSiO3"


def build() -> dict:
    pack, original_rows = load_d066_pack(BASE)
    hess_pack = json.loads(HESS.read_text(encoding="utf-8"))
    hess_rows = [row for row in hess_pack["rows"] if row["complex"] == TARGET]
    if len(hess_rows) != 1:
        raise ValueError("D066 v5 must contain exactly one CaSiO3 row")
    hess_row = copy.deepcopy(hess_rows[0])

    rows = []
    replacements = 0
    for row in original_rows:
        if row["complex"] == TARGET:
            rows.append(copy.deepcopy(hess_row))
            replacements += 1
        else:
            rows.append(row)
    if replacements != 1:
        raise ValueError("D066 v4 must contain exactly one CaSiO3 row")
    pack["rows"] = rows

    for source_key in hess_row.get("source_refs", []):
        if source_key not in hess_pack.get("sources", {}):
            raise ValueError(f"D066 v5 CaSiO3 source {source_key!r} is missing")
        pack["sources"][source_key] = copy.deepcopy(
            hess_pack["sources"][source_key]
        )

    pack["imcc_sf04_datapack_version"] = VERSION
    pack["created"] = "2026-12-06"
    pack["model"] = (
        "Opt-in D066 v4 candidate with the D066 v5 Hess-derived CaSiO3 row; "
        "all other association rows and liquid standards are unchanged."
    )
    pack["pack_arithmetic"] = (
        "38 D066 v4 rows retained; only the CaSiO3 association row is replaced "
        "by its D066 v5 Hess-derived record."
    )
    pack["errata"].append(
        {
            "version": VERSION,
            "change": (
                "Adds an opt-in CaSiO3 Hess association candidate; the default "
                "D066 v4 pack is unchanged."
            ),
        }
    )

    if len(pack["rows"]) != len(original_rows):
        raise AssertionError("candidate row count differs from D066 v4")
    for before, after in zip(original_rows, pack["rows"], strict=True):
        if before["complex"] == TARGET:
            if after != hess_row:
                raise AssertionError("CaSiO3 row differs from D066 v5")
        elif before != after:
            raise AssertionError(f"non-target row changed: {before['complex']}")
    return pack


def write_or_check_liquid_standards(*, write: bool) -> int:
    digest = load_datapack(DESTINATION).binding_digest
    base_digest = load_datapack(BASE).binding_digest
    if not digest or not base_digest:
        print("candidate or D066 v4 pack has no binding digest")
        return 1

    registry = json.loads(LIQUID_STANDARDS.read_text(encoding="utf-8"))
    entries = registry.get("packs")
    if not isinstance(entries, dict):
        print("liquid-standards registry has no packs object")
        return 1
    base_entry = entries.get(base_digest)
    if not isinstance(base_entry, dict):
        print("D066 v4 has no liquid-standards declaration")
        return 1

    candidate_entry = copy.deepcopy(base_entry)
    candidate_entry["file"] = DESTINATION.name
    candidate_entry["version"] = VERSION
    candidate_entry["standard_citations"] = {
        oxide: citation.replace(BASE.name, DESTINATION.name)
        for oxide, citation in candidate_entry["standard_citations"].items()
    }

    if write:
        for stale_digest, entry in list(entries.items()):
            if isinstance(entry, dict) and entry.get("file") == DESTINATION.name:
                entries.pop(stale_digest)
        entries[digest] = candidate_entry
        LIQUID_STANDARDS.write_text(
            json.dumps(registry, indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
        print(f"registered liquid standards for binding digest {digest}")
    elif entries.get(digest) != candidate_entry:
        print(f"liquid-standards declaration is stale for {DESTINATION.name}")
        return 1

    declared = pack_liquid_standards(DESTINATION)
    if declared.source == "undeclared" or not (
        declared.standards or declared.row_overrides
    ):
        print(f"liquid-standards declaration is empty for {DESTINATION.name}")
        return 1
    print(f"liquid-standards declaration is current for {DESTINATION.name}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    add_write_check_arguments(parser)
    args = parser.parse_args()
    generated = serialize_candidate_pack(build())
    pack_status = write_or_check_candidate_pack(
        DESTINATION, generated, write=args.write
    )
    if pack_status:
        return pack_status
    return write_or_check_liquid_standards(write=args.write)


if __name__ == "__main__":
    raise SystemExit(main())
