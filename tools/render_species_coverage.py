#!/usr/bin/env python3
"""Render the element-status SVG and summarize source-derived species coverage."""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from openimcc.crystal_species import _formula_element_counts  # noqa: E402
from openimcc.gas_data import ELEMENT_STATUS  # noqa: E402
from openimcc.model import DEFAULT_MELT_PACK_NAME  # noqa: E402
from openimcc.redox import _DEFAULT_REDOX_PACK_PATH  # noqa: E402
from openimcc.trace_components import supported_trace_oxides  # noqa: E402


TARGET = ROOT / "docs" / "img" / "species-coverage.svg"
DARK_TARGET = ROOT / "docs" / "img" / "species-coverage-dark.svg"
COVERAGE_DOC = ROOT / "docs" / "validation" / "element-coverage.md"
DATA_DIR = ROOT / "src" / "openimcc" / "data"
GAS_TABLE = DATA_DIR / "gas" / "gas-shomate-default-v2.csv"
CONDENSATE_TABLE = DATA_DIR / "gas" / "condensate-default-v1.csv"
PACK_DIR = DATA_DIR / "packs"
PACK_MANIFEST = PACK_DIR / "MANIFEST.json"
CRYSTAL_TABLES = (
    DATA_DIR / "diagnostics" / "crystal-phases.json",
    DATA_DIR / "diagnostics" / "janaf-crystal-species.json",
    DATA_DIR / "diagnostics" / "janaf-pure-oxide-crystals.json",
    DATA_DIR / "diagnostics" / "rh-crystal-species.json",
    DATA_DIR / "diagnostics" / "barin-aluminate-crystals.json",
)
COVERAGE_DATA_START = "<!-- BEGIN GENERATED COVERAGE DATA -->"
COVERAGE_DATA_END = "<!-- END GENERATED COVERAGE DATA -->"
CELL_W = 50
CELL_H = 42
GAP = 4
LEFT = 20
TOP = 54

# Main table, using each element once: La and Ac stay in group 3; the
# remaining lanthanides and actinides occupy their conventional detached rows.
MAIN_TABLE = (
    ((1, "H"), (18, "He")),
    ((1, "Li"), (2, "Be"), (13, "B"), (14, "C"), (15, "N"), (16, "O"), (17, "F"), (18, "Ne")),
    ((1, "Na"), (2, "Mg"), (13, "Al"), (14, "Si"), (15, "P"), (16, "S"), (17, "Cl"), (18, "Ar")),
    ((1, "K"), (2, "Ca"), (3, "Sc"), (4, "Ti"), (5, "V"), (6, "Cr"), (7, "Mn"), (8, "Fe"), (9, "Co"), (10, "Ni"), (11, "Cu"), (12, "Zn"), (13, "Ga"), (14, "Ge"), (15, "As"), (16, "Se"), (17, "Br"), (18, "Kr")),
    ((1, "Rb"), (2, "Sr"), (3, "Y"), (4, "Zr"), (5, "Nb"), (6, "Mo"), (7, "Tc"), (8, "Ru"), (9, "Rh"), (10, "Pd"), (11, "Ag"), (12, "Cd"), (13, "In"), (14, "Sn"), (15, "Sb"), (16, "Te"), (17, "I"), (18, "Xe")),
    ((1, "Cs"), (2, "Ba"), (3, "La"), (4, "Hf"), (5, "Ta"), (6, "W"), (7, "Re"), (8, "Os"), (9, "Ir"), (10, "Pt"), (11, "Au"), (12, "Hg"), (13, "Tl"), (14, "Pb"), (15, "Bi"), (16, "Po"), (17, "At"), (18, "Rn")),
    ((1, "Fr"), (2, "Ra"), (3, "Ac"), (4, "Rf"), (5, "Db"), (6, "Sg"), (7, "Bh"), (8, "Hs"), (9, "Mt"), (10, "Ds"), (11, "Rg"), (12, "Cn"), (13, "Nh"), (14, "Fl"), (15, "Mc"), (16, "Lv"), (17, "Ts"), (18, "Og")),
)
DETACHED_TABLE = (
    (7, ("Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu")),
    (8, ("Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr")),
)
SYMBOLS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
    "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
    "Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr "
    "Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()
ATOMIC_NUMBER = {symbol: index for index, symbol in enumerate(SYMBOLS, start=1)}
COLORS = {
    "green": "#63ad62",
    "yellow": "#f2c94c",
    "grey": "#c8c8c8",
}
DARK_COLORS = {**COLORS, "grey": "#484f58"}
STATUS_CLASSES = {
    "input (fO2 pinned)": "yellow",
    "gas-complete-melt-pending": "yellow",
    "complete-except-ions": "yellow",
    "gas-partial": "yellow",
}


def element_class(symbol: str, record: dict[str, object] | None) -> str:
    """Map ELEMENT_STATUS['status'] to the owner-approved colour classes.

    `complete` is green only when its separate validation field is validated.
    Pending, partial, input-only and unvalidated coverage is yellow. Elements
    absent from ELEMENT_STATUS are grey. Any newly introduced status must be
    classified here explicitly before the graphic can be regenerated.
    """
    if record is None:
        return "grey"
    status = str(record["status"])
    if status == "complete":
        return "green" if record.get("validation") == "validated" else "yellow"
    if status not in STATUS_CLASSES:
        raise ValueError(f"{symbol}: add a colour mapping for ELEMENT_STATUS status {status!r}")
    return STATUS_CLASSES[status]


def _cell(
    symbol: str,
    period_row: int,
    group: int,
    classification: str,
    *,
    class_colors: dict[str, str],
    text_color: str,
    stroke_color: str,
) -> str:
    x = LEFT + (group - 1) * (CELL_W + GAP)
    y = TOP + period_row * (CELL_H + GAP)
    title = (
        f"{symbol} (element {ATOMIC_NUMBER[symbol]}): "
        f"{classification}; ELEMENT_STATUS status="
        f"{ELEMENT_STATUS[symbol]['status']!r}"
        if symbol in ELEMENT_STATUS
        else f"{symbol} (element {ATOMIC_NUMBER[symbol]}): grey; no ELEMENT_STATUS record"
    )
    return (
        f'<g aria-label="{title}">'
        f'<title>{title}</title>'
        f'<rect x="{x}" y="{y}" width="{CELL_W}" height="{CELL_H}" '
        f'rx="3" fill="{class_colors[classification]}" stroke="{stroke_color}" stroke-width="1"/>'
        f'<text x="{x + 4}" y="{y + 11}" fill="{text_color}" font-family="sans-serif" font-size="9">'
        f'{ATOMIC_NUMBER[symbol]}</text>'
        f'<text x="{x + CELL_W / 2:g}" y="{y + 29}" text-anchor="middle" '
        f'fill="{text_color}" font-family="sans-serif" font-size="16" font-weight="700">{symbol}</text>'
        "</g>"
    )


def _read_json(path: Path) -> dict[str, object]:
    return json.loads(path.read_text(encoding="utf-8"))


def _canonical_species_name(name: str) -> str:
    return re.sub(
        r"(\((?:g|l|s|cr|metal)\))(?:-[a-z]+)$",
        r"\1",
        name,
    )


def _formula_from_species_name(name: str) -> str:
    canonical_name = _canonical_species_name(name)
    match = re.fullmatch(r"(.+)\((?:g|l|s|cr|metal)\)", canonical_name)
    return match.group(1) if match else canonical_name


def _species_name(formula: str, phase: str) -> str:
    if re.fullmatch(r".+\((?:g|l|s|cr|metal)\)", formula):
        return formula
    return f"{formula}({phase})"


def _parse_formula(formula: str, source: str) -> dict[str, Fraction]:
    parsed = _formula_element_counts(formula)
    if parsed is None:
        raise ValueError(f"cannot parse chemical formula {formula!r} from {source}")
    counts: dict[str, Fraction] = {}
    for element, amount in parsed.items():
        element = {"D": "H", "T": "H"}.get(element, element)
        counts[element] = counts.get(element, Fraction(0)) + amount
    if any(element not in ATOMIC_NUMBER for element in counts):
        raise ValueError(f"cannot map chemical formula {formula!r} from {source}")
    return counts


def _is_oxide(
    counts: dict[str, Fraction], *, allow_complex_oxide: bool = False
) -> bool:
    """Recognize binary oxides or complex oxide components named by a source."""
    other_elements = set(counts) - {"O"}
    if "O" not in counts or "H" in counts or other_elements == {"F"}:
        return False
    return bool(other_elements) and (
        allow_complex_oxide or len(other_elements) == 1
    )


def _manifest_packs(prefix: str, *, role: str) -> tuple[Path, ...]:
    manifest = _read_json(PACK_MANIFEST)
    packs = manifest.get("packs")
    if not isinstance(packs, list):
        raise ValueError("pack manifest must contain a packs list")
    return tuple(
        PACK_DIR / str(record["file"])
        for record in packs
        if isinstance(record, dict)
        and record.get("role") == role
        and str(record.get("file", "")).startswith(prefix)
    )


def coverage_data() -> dict[str, object]:
    """Return source-derived per-element melt, oxide, gas, redox and score data.

    Oxides include oxygen-bearing formulas from the melt packs and registered
    trace-component rules, plus crystal phases with explicit oxide
    stoichiometry. Other sources contribute binary oxides (oxygen and one
    non-fluorine element, with no hydrogen). Temperature interval duplicates
    collapse by species name; liquid, crystal and gas phases remain distinct.
    Neutral default gas species are counted; ions and electrons are excluded
    because the gas API requires ``include_ions=True``.
    """
    default_melt = _read_json(PACK_DIR / DEFAULT_MELT_PACK_NAME)
    default_parents = tuple(str(item) for item in default_melt["parents"])
    candidate_melt_paths = _manifest_packs("imcc-sf04-d066-", role="opt-in")
    candidate_melts = tuple(_read_json(path) for path in candidate_melt_paths)
    redox_paths = tuple(
        dict.fromkeys(
            (
                _DEFAULT_REDOX_PACK_PATH,
                *_manifest_packs("openimcc-redox-", role="opt-in"),
            )
        )
    )
    redox_packs = tuple(_read_json(path) for path in redox_paths)

    oxide_species: set[str] = set()
    oxide_elements: dict[str, set[str]] = {}
    covered_elements: set[str] = set()
    oxidation_states: dict[str, set[int]] = {symbol: set() for symbol in SYMBOLS}

    def add_species(
        name: str, source: str, *, allow_complex_oxide: bool = False
    ) -> None:
        name = _canonical_species_name(name)
        formula = _formula_from_species_name(name)
        counts = _parse_formula(formula, source)
        elements = set(counts)
        covered_elements.update(elements)
        if _is_oxide(counts, allow_complex_oxide=allow_complex_oxide):
            oxide_species.add(name)
            oxide_elements[name] = elements

    for parent in default_parents:
        add_species(
            _species_name(parent, "l"),
            DEFAULT_MELT_PACK_NAME,
            allow_complex_oxide=True,
        )
    for row in default_melt["rows"]:
        add_species(
            _species_name(str(row["complex"]), "l"),
            DEFAULT_MELT_PACK_NAME,
            allow_complex_oxide=True,
        )

    default_parent_set = set(default_parents)
    candidate_parent_elements: set[str] = set()
    for path, pack in zip(candidate_melt_paths, candidate_melts):
        extra_parents = set(str(item) for item in pack["parents"]) - default_parent_set
        for parent in extra_parents:
            candidate_parent_elements.update(_parse_formula(parent, path.name))
        for parent in pack["parents"]:
            add_species(
                _species_name(str(parent), "l"),
                path.name,
                allow_complex_oxide=True,
            )
        for row in pack["rows"]:
            add_species(
                _species_name(str(row["complex"]), "l"),
                path.name,
                allow_complex_oxide=True,
            )

    trace_elements: set[str] = set()
    for component in supported_trace_oxides():
        trace_elements.update(_parse_formula(component.oxide, "trace-component rules"))
        add_species(
            _species_name(component.oxide, "l"),
            "trace-component rules",
            allow_complex_oxide=True,
        )

    with CONDENSATE_TABLE.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            add_species(str(row["species_name"]), CONDENSATE_TABLE.name)

    for path in CRYSTAL_TABLES:
        crystal_data = _read_json(path)
        for section in ("phases", "pure_oxide_controls"):
            records = crystal_data.get(section, [])
            if not isinstance(records, list):
                continue
            for record in records:
                formula = record.get("formula") if isinstance(record, dict) else None
                if formula:
                    add_species(
                        _species_name(str(formula), "cr"),
                        path.name,
                        allow_complex_oxide=bool(
                            isinstance(record, dict)
                            and record.get("oxide_stoichiometry")
                        ),
                    )

    neutral_gas_species: set[str] = set()
    opt_in_gas_species: set[str] = set()
    gas_elements: dict[str, set[str]] = defaultdict(set)
    with GAS_TABLE.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["state"] != "g":
                continue
            name = str(row["species_name"])
            formula = _formula_from_species_name(name)
            if formula == "e-" or formula.endswith(("+", "-")):
                opt_in_gas_species.add(name)
                continue
            counts = _parse_formula(formula, GAS_TABLE.name)
            neutral_gas_species.add(name)
            covered_elements.update(counts)
            for element in counts:
                gas_elements[element].add(name)
            if _is_oxide(counts):
                oxide_species.add(name)
                oxide_elements[name] = set(counts)

    for path, pack in zip(redox_paths, redox_packs):
        for species_name in pack.get("thermo_species", {}):
            add_species(str(species_name), path.name)
        for parent in pack.get("parent_registry", []):
            if parent.get("redox_thermochemistry_status") == "populated":
                element = str(parent["element"])
                states = parent.get("known_oxidation_states", [])
                oxidation_states[element].update(int(state) for state in states)

    for species_name in oxide_species:
        counts = _parse_formula(_formula_from_species_name(species_name), species_name)
        cations = set(counts) - {"O"}
        if len(cations) == 1 and "F" not in counts:
            element = next(iter(cations))
            formal_state = 2 * counts["O"] / counts[element]
            if formal_state.denominator == 1:
                oxidation_states[element].add(int(formal_state))
                oxidation_states["O"].add(-2)

    major_parent_elements: set[str] = set()
    for parent in default_parents:
        major_parent_elements.update(_parse_formula(parent, DEFAULT_MELT_PACK_NAME))
    gas_elements_set = set(gas_elements)

    elements: dict[str, dict[str, object]] = {}
    for symbol in SYMBOLS:
        if symbol in major_parent_elements:
            melt_role = "major_melt_parent"
        elif symbol in candidate_parent_elements:
            melt_role = "candidate_parent_only"
        elif symbol in trace_elements:
            melt_role = "trace_melt_component"
        elif symbol in gas_elements_set:
            melt_role = "gas_phase_only"
        else:
            melt_role = "not_covered"
        oxides = sorted(
            species_name
            for species_name in oxide_species
            if symbol in oxide_elements[species_name]
        )
        states = sorted(oxidation_states[symbol])
        elements[symbol] = {
            "melt_role": melt_role,
            "oxide_count": len(oxides),
            "oxide_species": oxides,
            "gas_species_count": len(gas_elements.get(symbol, ())),
            "oxidation_states": states,
            "scored": bool(
                symbol in ELEMENT_STATUS
                and ELEMENT_STATUS[symbol]["status"] == "complete"
                and ELEMENT_STATUS[symbol].get("validation") == "validated"
            ),
            "covered": symbol in covered_elements,
        }

    totals = {
        "covered_elements": sum(bool(record["covered"]) for record in elements.values()),
        "distinct_oxide_species": len(oxide_species),
        "neutral_gas_species": len(neutral_gas_species),
        "opt_in_ions_and_electrons": len(opt_in_gas_species),
        "multi_valence_elements": sum(
            len(record["oxidation_states"]) > 1 for record in elements.values()
        ),
        "scored_elements": sum(bool(record["scored"]) for record in elements.values()),
    }
    return {"elements": elements, "totals": totals}


def _format_oxidation_states(states: list[int]) -> str:
    formatted = (
        "0" if state == 0 else f"+{state}" if state > 0 else str(state)
        for state in states
    )
    return ", ".join(formatted) or "—"


def _coverage_doc_with_data(data: dict[str, object]) -> str:
    source = COVERAGE_DOC.read_text(encoding="utf-8")
    if source.count(COVERAGE_DATA_START) != 1 or source.count(COVERAGE_DATA_END) != 1:
        raise ValueError("element-coverage.md must contain one generated coverage-data block")
    start = source.index(COVERAGE_DATA_START) + len(COVERAGE_DATA_START)
    end = source.index(COVERAGE_DATA_END, start)
    elements = data["elements"]
    totals = data["totals"]
    role_labels = {
        "major_melt_parent": "Major melt parent",
        "candidate_parent_only": "Candidate parent only",
        "trace_melt_component": "Trace melt component",
        "gas_phase_only": "Gas-phase only",
        "not_covered": "Not covered",
    }
    summary = (
        f"\n**Totals:** {totals['covered_elements']} covered elements; "
        f"{totals['distinct_oxide_species']} distinct oxide species; "
        f"{totals['neutral_gas_species']} neutral default gas species; "
        f"{totals['opt_in_ions_and_electrons']} opt-in ions/electrons excluded; "
        f"{totals['multi_valence_elements']} multi-valence elements; "
        f"{totals['scored_elements']} scored "
        f"{'element' if totals['scored_elements'] == 1 else 'elements'}.\n\n"
        "Default and opt-in melt-pack parent and complex formulas and registered trace-component formulas "
        "count as oxide components when they contain oxygen and no hydrogen. Crystal rows with an explicit "
        "`oxide_stoichiometry` field count as oxide phases. Other crystal rows, condensates, default gas "
        "species, and default/opt-in redox thermochemical species count only when their formula contains "
        "oxygen and exactly one other element, excluding fluorine and hydrogen. This excludes carbonates, "
        "nitrates, sulfates, and multi-element oxyhalides from those non-melt sources. Duplicate names and "
        "temperature intervals collapse; phase labels remain distinct. The gas species count includes only "
        "neutral default gas-table species; charged ions and electrons are off by default and are reported "
        "separately.\n\n"
        "Oxidation states combine populated entries in the default and opt-in redox-pack parent registries "
        "with integral formal states derived from single-cation oxide species under the O = −2 convention. "
        "Mixed-cation oxides and oxygen-fluorine species do not imply a unique state and are omitted from "
        "this derivation. `Scored` is true only "
        "for `ELEMENT_STATUS` records with `status == complete` and `validation == validated`.\n\n"
        "| Element | Melt role | Oxides | Neutral gas species | Oxidation states | Scored | Oxide species |\n"
        "|---|---|---:|---:|---|:---:|---|\n"
    )
    rows = []
    for symbol in SYMBOLS:
        record = elements[symbol]
        oxides = ", ".join(f"`{name}`" for name in record["oxide_species"]) or "—"
        rows.append(
            f"| {symbol} | {role_labels[record['melt_role']]} | {record['oxide_count']} | "
            f"{record['gas_species_count']} | {_format_oxidation_states(record['oxidation_states'])} | "
            f"{'yes' if record['scored'] else 'no'} | {oxides} |"
        )
    generated = summary + "\n".join(rows) + "\n"
    return source[:start] + generated + source[end:]


def render(*, dark: bool = False) -> str:
    class_colors = DARK_COLORS if dark else COLORS
    background = "#0d1117" if dark else "#ffffff"
    text_color = "#e6edf3" if dark else "#222222"
    muted_text_color = "#8b949e" if dark else "#333333"
    stroke_color = "#8b949e" if dark else "#333333"
    positions = {
        symbol: (row, group)
        for row, elements in enumerate(MAIN_TABLE)
        for group, symbol in elements
    }
    for row, elements in DETACHED_TABLE:
        for offset, symbol in enumerate(elements, start=4):
            positions[symbol] = (row, offset)
    if set(positions) != set(SYMBOLS) or len(positions) != 118:
        raise ValueError("periodic table layout must contain each element exactly once")

    classes = {
        symbol: element_class(symbol, ELEMENT_STATUS.get(symbol)) for symbol in SYMBOLS
    }
    counts = Counter(classes.values())
    elements = "\n".join(
        _cell(
            symbol,
            *positions[symbol],
            classes[symbol],
            class_colors=class_colors,
            text_color=(
                "#0d1117"
                if dark and classes[symbol] in {"green", "yellow"}
                else text_color
            ),
            stroke_color=stroke_color,
        )
        for symbol in SYMBOLS
    )
    legend_items = []
    for index, (classification, label) in enumerate((
        ("green", "Covered and scored"),
        ("yellow", "Covered: limited/candidate/opt-in"),
        ("grey", "Not covered (no registry record)"),
    )):
        x = 20 + index * 325
        legend_items.append(
            f'<rect x="{x}" y="490" width="18" height="18" rx="2" '
            f'fill="{class_colors[classification]}" stroke="{stroke_color}"/>'
            f'<text x="{x + 25}" y="504" fill="{text_color}" font-family="sans-serif" font-size="13">'
            f'{label} ({counts[classification]})</text>'
        )
    return (
        '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="530" '
        'viewBox="0 0 1000 530" role="img" aria-labelledby="title desc">\n'
        '<title id="title">openimcc element-status coverage periodic table</title>\n'
        '<desc id="desc">118 elements. Green means covered and scored, yellow means covered but limited, '
        'candidate, opt-in, or unscored, and grey means not covered in this registry. Counts are shown in the legend.</desc>\n'
        f'<rect x="0" y="0" width="1000" height="530" fill="{background}"/>\n'
        f'<text x="20" y="28" fill="{text_color}" font-family="sans-serif" font-size="20" font-weight="700">'
        'Element-status coverage</text>\n'
        f'<text x="20" y="45" font-family="sans-serif" font-size="11" fill="{muted_text_color}">'
        'One cell per element; classifications come from ELEMENT_STATUS.</text>\n'
        f'{elements}\n'
        f'{"".join(legend_items)}\n'
        f'<text x="20" y="523" font-family="sans-serif" font-size="10" fill="{muted_text_color}">'
        'Grey means no entry in the element-status registry; it does not enumerate every '
        'trace-component helper.</text>\n'
        '</svg>\n'
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail if generated coverage files are stale")
    args = parser.parse_args()
    data = coverage_data()
    rendered_files = (
        (TARGET, render()),
        (DARK_TARGET, render(dark=True)),
        (COVERAGE_DOC, _coverage_doc_with_data(data)),
    )
    if args.check:
        stale = [
            path for path, expected in rendered_files
            if not path.is_file() or path.read_text(encoding="utf-8") != expected
        ]
        if stale:
            names = ", ".join(str(path.relative_to(ROOT)) for path in stale)
            print(f"generated coverage files are stale ({names}); run tools/render_species_coverage.py", file=sys.stderr)
            return 1
        print("species coverage assets and per-element data are current")
        return 0
    for path, rendered in rendered_files:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(rendered, encoding="utf-8")
    print("rendered species coverage assets and per-element data")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
