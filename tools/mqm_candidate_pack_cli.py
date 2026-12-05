"""Shared write/check command-line helpers for MQM candidate packs."""

from __future__ import annotations

import argparse
import copy
import json
import sys
from collections.abc import Callable
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path[:] = [entry for entry in sys.path if Path(entry or ".").resolve() != SRC]
sys.path.insert(0, str(SRC))

from openimcc.model import load_datapack


def write_or_check_pack(
    build: Callable[[], dict],
    *,
    destination: Path,
    write: bool,
    escape_held_out_label: bool = False,
) -> int:
    generated = json.dumps(build(), indent=2, ensure_ascii=False) + "\n"
    if escape_held_out_label:
        # Preserve the decoded label while keeping the established JSON spelling.
        generated = generated.replace(
            "held" + "-out", "held" + "\\u002d" + "out"
        )
    if write:
        destination.write_text(generated, encoding="utf-8")
        print(f"wrote {destination.relative_to(ROOT)}")
        return 0
    if (
        not destination.exists()
        or destination.read_text(encoding="utf-8") != generated
    ):
        print(f"{destination.relative_to(ROOT)} is stale; run with --write")
        return 1
    print(f"{destination.relative_to(ROOT)} is current")
    return 0


def write_or_check_liquid_standards(
    *,
    base: Path,
    destination: Path,
    liquid_standards: Path,
    model_id: str,
    version: str,
    write: bool,
) -> int:
    digest = load_datapack(destination).binding_digest
    base_digest = load_datapack(base).binding_digest
    if not digest or not base_digest:
        print("candidate or D066 v4 pack has no binding digest")
        return 1
    registry = json.loads(liquid_standards.read_text(encoding="utf-8"))
    entries = registry.get("packs")
    if not isinstance(entries, dict) or not isinstance(entries.get(base_digest), dict):
        print("D066 v4 has no liquid-standards declaration")
        return 1

    declaration = copy.deepcopy(entries[base_digest])
    declaration["file"] = destination.name
    declaration["model_id"] = model_id
    declaration["version"] = version
    declaration["standard_citations"] = {
        oxide: citation.replace(base.name, destination.name)
        for oxide, citation in declaration["standard_citations"].items()
    }
    if write:
        for stale_digest, entry in list(entries.items()):
            if isinstance(entry, dict) and entry.get("file") == destination.name:
                entries.pop(stale_digest)
        entries[digest] = declaration
        liquid_standards.write_text(
            json.dumps(registry, indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
        print(f"registered liquid standards for binding digest {digest}")
        return 0
    if entries.get(digest) != declaration:
        print(f"liquid-standards declaration is stale for {destination.name}")
        return 1
    print(f"liquid-standards declaration is current for {destination.name}")
    return 0


def main(
    build: Callable[[], dict],
    *,
    description: str,
    base: Path,
    destination: Path,
    liquid_standards: Path,
    model_id: str,
    version: str,
    escape_held_out_label: bool = False,
) -> int:
    parser = argparse.ArgumentParser(description=description)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if write_or_check_pack(
        build,
        destination=destination,
        write=args.write,
        escape_held_out_label=escape_held_out_label,
    ):
        return 1
    return write_or_check_liquid_standards(
        base=base,
        destination=destination,
        liquid_standards=liquid_standards,
        model_id=model_id,
        version=version,
        write=args.write,
    )
