#!/usr/bin/env python3
"""Render the element-status registry as a periodic-table SVG."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from openimcc.gas_data import ELEMENT_STATUS  # noqa: E402


TARGET = ROOT / "docs" / "img" / "species-coverage.svg"
DARK_TARGET = ROOT / "docs" / "img" / "species-coverage-dark.svg"
COVERAGE_DOC = ROOT / "docs" / "validation" / "element-coverage.md"
GAS_TABLE = ROOT / "src" / "openimcc" / "data" / "gas" / "gas-shomate-default-v2.csv"
GAS_SUMMARY_START = "<!-- BEGIN GENERATED GAS TABLE SUMMARY -->"
GAS_SUMMARY_END = "<!-- END GENERATED GAS TABLE SUMMARY -->"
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


def gas_formula_counts() -> tuple[int, int]:
    """Count distinct default-table gas formulas and opt-in ions/electrons."""
    formulas: set[str] = set()
    opt_in_ions: set[str] = set()
    with GAS_TABLE.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["state"] != "g":
                continue
            match = re.fullmatch(r"(.+)\(g\)", row["species_name"])
            if match is None:
                raise ValueError(f"unexpected gas species name: {row['species_name']!r}")
            formula = match.group(1)
            formulas.add(formula)
            if formula == "e-" or formula.endswith(("+", "-")):
                opt_in_ions.add(formula)
    return len(formulas), len(opt_in_ions)


def _coverage_doc_with_gas_counts(formula_count: int, opt_in_count: int) -> str:
    source = COVERAGE_DOC.read_text(encoding="utf-8")
    if source.count(GAS_SUMMARY_START) != 1 or source.count(GAS_SUMMARY_END) != 1:
        raise ValueError("element-coverage.md must contain one generated gas-summary block")
    start = source.index(GAS_SUMMARY_START) + len(GAS_SUMMARY_START)
    end = source.index(GAS_SUMMARY_END, start)
    summary = (
        f"\nThe default gas table contains **{formula_count} distinct gas formulas**.\n"
        "Source: `src/openimcc/data/gas/gas-shomate-default-v2.csv`.\n"
        f"Of these, **{opt_in_count}** are ions or electrons, off by default and require "
        "`include_ions=True`.\n"
    )
    return source[:start] + summary + source[end:]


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
    formula_count, opt_in_count = gas_formula_counts()
    rendered_files = (
        (TARGET, render()),
        (DARK_TARGET, render(dark=True)),
        (COVERAGE_DOC, _coverage_doc_with_gas_counts(formula_count, opt_in_count)),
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
        print("species coverage assets and gas table count are current")
        return 0
    for path, rendered in rendered_files:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(rendered, encoding="utf-8")
    print("rendered species coverage assets and gas table count")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
