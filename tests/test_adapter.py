"""Adapter-level gates for IMCC-SF04 (chunk 3)."""

from __future__ import annotations

import csv
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

import openimcc as imcc_sf04
import openimcc.kernel as kernel
import openimcc.model as model_module
# The simulator this engine was extracted from owns a "fidelity vocabulary"
# deciding which label strings deny authority. That predicate is deny-by-default
# -- it returns True for almost any string, including "inside" -- so porting it
# would assert close to nothing. Every call site here sat next to an assertion
# on the label's exact VALUE, which is strictly stronger, so the checks below
# assert the value directly. This package has no view on which backends a host
# considers authoritative.
from openimcc import (
    ImccAdapterLabels,
    ImccComponentOutsideDomainError,
    ImccCompositionOutsideValidatedEnvelopeError,
    ImccCompositionIncompleteError,
    ImccDataframeUnavailableError,
    ImccDatapack,
    ImccFerricInputUnsupportedError,
    ImccLoadedDatapack,
    ImccMalformedDatapackError,
    ImccMQMCandidateOutOfScopeError,
    ImccNonconvergenceError,
    ImccSpeciesNotFoundError,
    ImccTOutsideDatapackDomainError,
    ImccUnprovenDatapackError,
    evaluate,
    label_research_datapack,
    load_datapack,
)
from openimcc.bench import composition_wt_pct_for_point, load_bench_set
from openimcc.kernel import (
    ImccRefusal,
    _label_loaded_datapack,
    solve_imcc_sf04,
)


DATAPACK_PATH = Path(
    "src/openimcc/data/packs/imcc-sf04-v1.0.2.json"
)
EXTENSION_DATAPACK_PATH = Path(
    "src/openimcc/data/packs/imcc-sf04-ext-v4.json"
)


def _make_uniform_composition(pack: ImccLoadedDatapack) -> dict[str, float]:
    return {name: 0.125 for name in pack.parent_oxides}


def _make_alkali_composition(
    pack: ImccLoadedDatapack, x_me2o: float, alkali_oxide: str = "Na2O"
) -> dict[str, float]:
    composition = {name: 0.0 for name in pack.parent_oxides}
    composition["SiO2"] = 1.0 - x_me2o
    composition[alkali_oxide] = x_me2o
    return composition


def test_load_datapack_roundtrip() -> None:
    pack = load_datapack(DATAPACK_PATH)
    assert isinstance(pack, ImccLoadedDatapack)
    assert pack.version == "1.0.2"
    assert pack.model_id == "IMCC-SF04"
    assert set(pack.kernel_datapack.coverage.values()) == {"A-published-imcc"}
    assert pack.parent_oxides == (
        "SiO2",
        "MgO",
        "FeO",
        "CaO",
        "Al2O3",
        "TiO2",
        "Na2O",
        "K2O",
    )
    assert len(pack.domain_basis) == 38
    assert set(pack.domain_basis) <= {
        "paper-demonstrated",
        "SF04-as-exercised",
        (
            "sf04-exercised-ADOPTED (v1.0.2: FC87 fits were exercised by "
            "SF04 over 1700-3000 K; the FC87-paper-demonstrated span is "
            "preserved in T_domain_paper_demonstrated_K)"
        ),
    }

    kernel = pack.kernel_datapack
    assert kernel.n_parents == 8
    assert kernel.n_complexes == 38
    assert kernel.n_species == 46
    assert kernel.version == "1.0.2"

    # Exact rationals: 0.5 survives as one-half (fractional Na/K/Al stoichiometry).
    half = Fraction(1, 2)
    by_name = {name: i for i, name in enumerate(kernel.reactions)}
    for complex_name in (
        "NaAlSiO4",
        "NaAlSi3O8",
        "NaAlO2",
        "NaAlSi2O6",
    ):
        idx = by_name[complex_name]
        assert Fraction(kernel.nu[pack.parent_oxides.index("Al2O3"), idx]) == half
        assert Fraction(kernel.nu[pack.parent_oxides.index("Na2O"), idx]) == half
        assert Fraction(kernel.nu[pack.parent_oxides.index("K2O"), idx]) == 0
    for complex_name in (
        "KAlSiO4",
        "KAlSi3O8",
        "KAlO2",
        "KAlSi2O6",
        "KCaAlSi2O7",
    ):
        idx = by_name[complex_name]
        assert Fraction(kernel.nu[pack.parent_oxides.index("Al2O3"), idx]) == half
        assert Fraction(kernel.nu[pack.parent_oxides.index("K2O"), idx]) == half
        assert Fraction(kernel.nu[pack.parent_oxides.index("Na2O"), idx]) == 0

    # The three corrected A signs from datapack v1.0.1 errata.
    assert kernel.A[by_name["Mg2SiO4"]] == pytest.approx(-0.94)
    assert kernel.A[by_name["CaTiO3"]] == pytest.approx(-0.08)
    assert kernel.A[by_name["Na2Si2O5"]] == pytest.approx(-1.39)


def test_pack_and_evaluate_default_to_the_shipped_resource() -> None:
    default_pack = load_datapack()
    explicit_pack = load_datapack(DATAPACK_PATH)
    assert default_pack.model_id == "IMCC-SF04-D066"
    assert default_pack.version == "1.0.6-d066-v4"
    assert explicit_pack.version == "1.0.2"

    result = evaluate({"SiO2": 1.0}, 2500.0)
    solver_path = result.convergence.solver_path
    assert solver_path in {
        "direct",
        "continuation",
        "composition-continuation",
        "temperature-continuation",
        "relative-log-x",
    }
    if solver_path == "direct":
        assert result.convergence.continuation_stages == 0
    elif solver_path != "relative-log-x":
        assert result.convergence.continuation_stages > 0
    assert result.convergence.residual_inf <= 1.0e-12
    assert result.labels.identity["model_id"] == "IMCC-SF04-D066"
    assert result.labels.identity["datapack_version"] == "1.0.6-d066-v4"
    assert result.labels.acid_sink_ratio == pytest.approx(1.0)

    legacy_result = evaluate({"SiO2": 1.0}, 2500.0, explicit_pack)
    assert legacy_result.labels.identity["model_id"] == "IMCC-SF04"
    assert legacy_result.labels.identity["datapack_version"] == "1.0.2"


def test_oprl2n_2200k_uses_continuation_without_root_jump() -> None:
    composition = {
        "SiO2": 46.2,
        "TiO2": 5.5,
        "Al2O3": 12.9,
        "FeO": 12.9,
        "MgO": 2.7,
        "CaO": 3.2,
        "Na2O": 3.0,
    }
    lower = evaluate(composition, 2175.0, basis_type="wt")
    result = evaluate(composition, 2200.0, basis_type="wt")
    upper = evaluate(composition, 2225.0, basis_type="wt")

    assert result.convergence.residual_inf <= 1.0e-12
    solver_path = result.convergence.solver_path
    assert solver_path in {
        "direct",
        "continuation",
        "composition-continuation",
        "temperature-continuation",
        "relative-log-x",
    }
    if solver_path == "direct":
        assert result.convergence.continuation_stages == 0
    elif solver_path != "relative-log-x":
        assert result.convergence.continuation_stages > 0
    # Use half of the neighbor-derived 50 K slope across the 25 K half-step;
    # this allows only local interpolation-sized curvature around the midpoint.
    for name in result.parent_oxides:
        left = lower.activity(name)
        center = result.activity(name)
        right = upper.activity(name)
        local_slope = abs(right - left) / 50.0
        tolerance = local_slope * 12.5 + np.finfo(float).eps * max(
            abs(left), abs(right), 1.0e-300
        ) * 8.0
        midpoint = (left + right) / 2.0
        assert abs(center - midpoint) <= tolerance, name


def test_result_lookup_dataframe_and_typed_unknown_name(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    pytest.importorskip("pandas")
    result = evaluate({"SiO2": 0.5, "Na2O": 0.5}, 2500.0)
    assert result.activity("SiO2") == pytest.approx(result.parent_activity[0])
    assert result.gamma("Na2O") == pytest.approx(result.parent_gamma[6])
    frame = result.to_dataframe()
    assert frame.loc["Na2O", "activity"] == pytest.approx(result.activity("Na2O"))
    with pytest.raises(ImccSpeciesNotFoundError):
        result.activity("not-a-species")

    real_import_module = kernel.importlib.import_module

    def no_pandas(name: str):
        if name == "pandas":
            raise ImportError("pandas intentionally absent")
        return real_import_module(name)

    monkeypatch.setattr(kernel.importlib, "import_module", no_pandas)
    with pytest.raises(ImccDataframeUnavailableError) as exc:
        result.to_dataframe()
    assert exc.value.code == "imcc_dataframe_unavailable"


def test_wt_boundary_rounding_is_inside_the_envelope() -> None:
    # The source's printed X_Na2O=.5 composition converts to .500003947...
    # in moles because the published wt% values are rounded decimals.
    result = evaluate(
        {"SiO2": 49.223532, "Na2O": 50.776468},
        1800.0,
        basis_type="wt",
    )
    assert result.labels.envelope_status == "inside"


@pytest.mark.parametrize(
    ("alkali_oxide", "x_me2o", "expected_edge", "expected_ratio"),
    [
        ("Na2O", 0.45, False, 4.97315669808e-2),
        ("Na2O", 0.498, True, 1.64430429930e-3),
        ("Na2O", 0.499, True, 8.22561734683e-4),
        ("Na2O", 0.50, True, 5.78368495446e-5),
        ("Na2O", 0.55, True, 8.20052153231e-8),
        ("K2O", 0.45, False, 1.92157652059e-2),
        ("K2O", 0.48, False, 6.58844770625e-3),
        ("K2O", 0.494, True, 1.86438232260e-3),
        ("K2O", 0.498, True, 6.12264076035e-4),
        ("K2O", 0.50, True, 1.35799396276e-5),
        ("K2O", 0.55, True, 1.21444656780e-8),
    ],
)
def test_species_coverage_edge_flag_is_predict_and_flag(
    alkali_oxide: str,
    x_me2o: float,
    expected_edge: bool,
    expected_ratio: float,
) -> None:
    pack = load_datapack(DATAPACK_PATH)
    result = evaluate(
        _make_alkali_composition(pack, x_me2o, alkali_oxide),
        1473.0,
        pack,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    edge_flags = [
        flag for flag in result.labels.flags if "species-coverage-edge" in flag
    ]
    assert bool(edge_flags) is expected_edge
    assert result.labels.acid_sink_ratio == pytest.approx(expected_ratio, rel=1e-10, abs=0)
    if expected_edge:
        family = alkali_oxide.removesuffix("2O")
        assert f"the {family} silicate ladder has exhausted its acidic sink" in edge_flags[0]
    assert result.labels.notices[0] == (
        "K predictions from IMCC-SF04 remain low against Hastie 1981 KEMS "
        "pressures (case 4: −1.20 to −1.26 dex); see "
        "https://github.com/simonrowland/openimcc; K2Si2O5 source choice: "
        "docs/validation/k2si2o5-disposition.md"
    )
    notices = result.labels.notices
    assert any(n.startswith("temperature-domain-extension:") for n in notices)
    if alkali_oxide == "Na2O":
        # Na2Si2O5 is active below its domain in these binary melts.
        assert any(
            n.startswith("low-temperature-uncertain-unscored:") for n in notices
        )
        # Binary melts at molar Na2O/SiO2 >= 1 (x >= 0.5) also carry the
        # unscored Na2O activity-bias notice on this legacy pack.
        na_bias = [n for n in notices if n.startswith("na2o-activity-bias-unscored:")]
        assert bool(na_bias) is (x_me2o >= 0.5)
        assert not any(n.startswith("na2o-activity-bias:") for n in notices)
        assert len(notices) == 3 + len(na_bias)
    else:
        assert len(notices) == 2


@pytest.mark.parametrize(
    ("pack_name", "expected_notice"),
    [
        (
            None,
            "K predictions from IMCC-SF04-D066 remain low against Hastie "
            "1981 KEMS pressures (case 4: −1.18 to −1.24 dex); see "
            "https://github.com/simonrowland/openimcc; K2Si2O5 source choice: "
            "docs/validation/k2si2o5-disposition.md",
        ),
        (
            "imcc-sf04-v1.0.2.json",
            "K predictions from IMCC-SF04 remain low against Hastie 1981 "
            "KEMS pressures (case 4: −1.20 to −1.26 dex); see "
            "https://github.com/simonrowland/openimcc; K2Si2O5 source choice: "
            "docs/validation/k2si2o5-disposition.md",
        ),
        (
            "imcc-sf04-ext-v4.json",
            "K predictions from IMCC-SF04-EXT remain low against Hastie "
            "1981 KEMS pressures (case 4: −1.20 to −1.26 dex); see "
            "https://github.com/simonrowland/openimcc; K2Si2O5 source choice: "
            "docs/validation/k2si2o5-disposition.md",
        ),
        (
            "imcc-sf04-d066-v1.json",
            "K predictions from IMCC-SF04-D066 remain low against Hastie "
            "1981 KEMS pressures (case 4: −1.17 to −1.22 dex); see "
            "https://github.com/simonrowland/openimcc; K2Si2O5 source choice: "
            "docs/validation/k2si2o5-disposition.md",
        ),
        (
            "imcc-sf04-d066-v2.json",
            "K predictions from IMCC-SF04-D066 remain low against Hastie "
            "1981 KEMS pressures (case 4: −1.18 to −1.24 dex); see "
            "https://github.com/simonrowland/openimcc; K2Si2O5 source choice: "
            "docs/validation/k2si2o5-disposition.md",
        ),
        (
            "imcc-sf04-d066-v3.json",
            "K predictions from IMCC-SF04-D066 remain low against Hastie "
            "1981 KEMS pressures (case 4: −1.18 to −1.24 dex); see "
            "https://github.com/simonrowland/openimcc; K2Si2O5 source choice: "
            "docs/validation/k2si2o5-disposition.md",
        ),
        (
            "imcc-sf04-d066-v1-kcaalsi2o7.json",
            "K predictions from IMCC-SF04-D066 remain low against Hastie "
            "1981 KEMS pressures (case 4: −1.17 to −1.22 dex); see "
            "https://github.com/simonrowland/openimcc; K2Si2O5 source choice: "
            "docs/validation/k2si2o5-disposition.md",
        ),
        (
            "imcc-sf04-d066-ext-v1.json",
            "K predictions from IMCC-SF04-D066 remain low against Hastie "
            "1981 KEMS pressures (case 4: −1.17 to −1.22 dex); see "
            "https://github.com/simonrowland/openimcc; K2Si2O5 source choice: "
            "docs/validation/k2si2o5-disposition.md",
        ),
    ],
)
def test_alkali_notice_uses_loaded_pack_identity(
    pack_name: str | None,
    expected_notice: str,
) -> None:
    pack_path = (
        None
        if pack_name is None
        else Path("src/openimcc/data/packs") / pack_name
    )
    pack = load_datapack(pack_path)
    result = evaluate(
        {"SiO2": 0.9, "K2O": 0.1},
        1473.0,
        pack,
        enable_sp_extension=bool(pack.extension_parents),
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

    assert result.labels.notices[0] == expected_notice
    assert result.labels.notices[1].startswith("temperature-domain-extension:")
    assert len(result.labels.notices) == 2


def test_alkali_notice_reports_unmeasured_pack_identity() -> None:
    published = load_datapack(DATAPACK_PATH)
    research_pack = label_research_datapack(
        published.kernel_datapack,
        model_id="IMCC-SF04-RE",
        coverage="test-pack",
    )
    result = evaluate(
        {"SiO2": 0.9, "K2O": 0.1},
        1473.0,
        research_pack,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

    assert result.labels.notices[0] == (
        "K predictions against Hastie 1981 KEMS pressures (case 4) have "
        "not been evaluated for this IMCC-SF04-RE pack; see "
        "https://github.com/simonrowland/openimcc"
    )
    assert result.labels.notices[1].startswith("temperature-domain-extension:")
    assert len(result.labels.notices) == 2


def test_species_coverage_threshold_uses_published_binary_and_validated_rows() -> None:
    pack = load_datapack(DATAPACK_PATH)
    fixture = load_bench_set(Path("benchmarks/sets/basalt-bench-set-v1.yaml"))

    def result_for(point_id: str, *, strict: bool) -> object:
        point = next(point for point in fixture["points"] if point["id"] == point_id)
        composition = composition_wt_pct_for_point(point, fixture["compositions"])
        return evaluate(
            composition,
            float(point["temperature_K"]),
            pack,
            basis_type="wt",
            allow_extrapolation=not strict,
            allow_out_of_envelope=not strict,
        )

    nearest_valid = result_for("kume2000_s145_a_al2o3_1823", strict=True)
    assert nearest_valid.labels.acid_sink_ratio == pytest.approx(
        1.95684635346e-3, rel=1e-10, abs=0
    )
    assert not any(
        "species-coverage-edge" in flag for flag in nearest_valid.labels.flags
    )

    published_edge = result_for(
        "yamaguchi1983_a_na2o_x0500_1673", strict=False
    )
    assert published_edge.labels.acid_sink_ratio == pytest.approx(
        2.36792688366e-4, rel=1e-10, abs=0
    )
    assert any("species-coverage-edge" in flag for flag in published_edge.labels.flags)


def test_species_coverage_threshold_spares_all_sf04_table5_rocks() -> None:
    pack = load_datapack(DATAPACK_PATH)
    reference_path = Path("benchmarks/references/schaefer-fegley-2004/compositions.csv")
    with reference_path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 5
    for row in rows:
        composition = {
            "SiO2": float(row["SiO2_wt_pct"]),
            "MgO": float(row["MgO_wt_pct"]),
            "FeO": float(row["FeO_wt_pct"])
            + float(row["Fe2O3_wt_pct"]) * (2.0 * 71.844 / 159.688),
            "CaO": float(row["CaO_wt_pct"]),
            "Al2O3": float(row["Al2O3_wt_pct"]),
            "TiO2": float(row["TiO2_wt_pct"]),
            "Na2O": float(row["Na2O_wt_pct"]),
            "K2O": float(row["K2O_wt_pct"]),
        }
        result = evaluate(
            composition,
            1900.0,
            pack,
            basis_type="wt",
        )
        assert not any(
            "species-coverage-edge" in flag for flag in result.labels.flags
        ), row["rock"]


def test_equimolar_edge_names_solved_dominant_cation_family() -> None:
    pack = load_datapack(DATAPACK_PATH)
    result = evaluate(
        _make_uniform_composition(pack),
        2500.0,
        pack,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    assert result.labels.acid_sink_ratio == pytest.approx(
        8.98861749854e-4, rel=1e-10, abs=0
    )
    edge_flags = [
        flag for flag in result.labels.flags if "species-coverage-edge" in flag
    ]
    assert len(edge_flags) == 1
    assert "K–Ca–Al silicate" in edge_flags[0]
    assert "mixed basic-oxide silicate" not in edge_flags[0]


def test_sodium_edge_with_trace_mg_names_solved_sodium_family() -> None:
    pack = load_datapack(DATAPACK_PATH)
    result = evaluate(
        {"SiO2": 0.4999, "Na2O": 0.50, "MgO": 1.0e-4},
        1473.0,
        pack,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    edge_flags = [
        flag for flag in result.labels.flags if "species-coverage-edge" in flag
    ]
    assert len(edge_flags) == 1
    assert "the Na silicate ladder has exhausted its acidic sink" in edge_flags[0]
    assert "mixed basic-oxide" not in edge_flags[0]


def test_species_coverage_edge_uses_solution_family_not_trace_sodium() -> None:
    pack = load_datapack(DATAPACK_PATH)
    pure_k = _make_alkali_composition(pack, 0.50, "K2O")
    trace_na = dict(pure_k)
    trace_na["SiO2"] -= 1.0e-8
    trace_na["Na2O"] = 1.0e-8

    pure_result = evaluate(
        pure_k,
        1473.0,
        pack,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    trace_result = evaluate(
        trace_na,
        1473.0,
        pack,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    pure_flags = [
        flag for flag in pure_result.labels.flags if "species-coverage-edge" in flag
    ]
    trace_flags = [
        flag for flag in trace_result.labels.flags if "species-coverage-edge" in flag
    ]
    assert len(pure_flags) == len(trace_flags) == 1
    assert "the K silicate ladder has exhausted its acidic sink" in pure_flags[0]
    assert "the K silicate ladder has exhausted its acidic sink" in trace_flags[0]
    assert "the Na silicate ladder" not in trace_flags[0]


@pytest.mark.parametrize(
    ("row_id", "composition", "temperature_K"),
    [
        ("Gornerup-T1-19.6", {"Al2O3": 41.5, "CaO": 58.5, "SiO2": 0.0}, 1873.15),
        ("Gornerup-T1-19.3", {"Al2O3": 39.1, "CaO": 60.9, "SiO2": 0.0}, 1973.15),
        ("Gornerup-T1-19.4", {"Al2O3": 39.5, "CaO": 60.5, "SiO2": 0.0}, 1973.15),
        ("Gornerup-T1-19.9", {"Al2O3": 37.0, "CaO": 63.0, "SiO2": 0.0}, 2023.15),
    ],
)
def test_species_coverage_edge_flags_silica_free_gornerup_aluminate_rows(
    row_id: str, composition: dict[str, float], temperature_K: float
) -> None:
    pack = load_datapack(DATAPACK_PATH)
    result = evaluate(
        composition,
        temperature_K,
        pack,
        basis_type="wt",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    edge_flags = [
        flag for flag in result.labels.flags if "species-coverage-edge" in flag
    ]
    assert len(edge_flags) == 1, row_id
    assert "free x*(Al2O3)" in edge_flags[0], row_id
    assert "Ca–Al complex ladder" in edge_flags[0], row_id

    alumina_index = pack.parent_oxides.index("Al2O3")
    sink_ratio = float(
        result.parent_x_star[alumina_index] / result.parent_x[alumina_index]
    )
    assert sink_ratio < 1.9100549074388355e-3, row_id
    assert result.labels.acid_sink_ratio is None


def test_species_coverage_edge_spares_composition_inside_aluminate_ladder() -> None:
    pack = load_datapack(DATAPACK_PATH)
    result = evaluate(
        {"CaO": 35.0, "Al2O3": 65.0, "SiO2": 0.0},
        1873.15,
        pack,
        basis_type="wt",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    alumina_index = pack.parent_oxides.index("Al2O3")
    sink_ratio = float(
        result.parent_x_star[alumina_index] / result.parent_x[alumina_index]
    )
    assert sink_ratio > 1.9100549074388355e-3
    assert not any("species-coverage-edge" in flag for flag in result.labels.flags)


@pytest.mark.parametrize(
    ("composition", "temperature_K", "expected_ratio", "expected_flag"),
    [
        (
            {"SiO2": 0.502, "Na2O": 0.498},
            1473.0,
            1.6443042992971442e-3,
            "species-coverage-edge: free x*(SiO2) is below 0.00191005 of nominal x(SiO2); the Na silicate ladder has exhausted its acidic sink",
        ),
        (
            {"SiO2": 0.506, "K2O": 0.494},
            1473.0,
            1.8643823225979984e-3,
            "species-coverage-edge: free x*(SiO2) is below 0.00191005 of nominal x(SiO2); the K silicate ladder has exhausted its acidic sink",
        ),
        (
            {name: 0.125 for name in load_datapack(DATAPACK_PATH).parent_oxides},
            2500.0,
            8.988617498544909e-4,
            "species-coverage-edge: free x*(SiO2) is below 0.00191005 of nominal x(SiO2); the K–Ca–Al silicate ladder has exhausted its acidic sink",
        ),
    ],
)
def test_silica_coverage_edge_labels_remain_byte_identical(
    composition: dict[str, float],
    temperature_K: float,
    expected_ratio: float,
    expected_flag: str,
) -> None:
    pack = load_datapack(DATAPACK_PATH)
    result = evaluate(
        composition,
        temperature_K,
        pack,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )
    assert result.labels.acid_sink_ratio == pytest.approx(expected_ratio, rel=1e-12, abs=0)
    assert tuple(
        flag for flag in result.labels.flags if "species-coverage-edge" in flag
    ) == (expected_flag,)


def test_coverage_edge_fires_for_each_exhausted_present_acid_sink() -> None:
    pack = load_datapack(DATAPACK_PATH)
    edge_threshold = 1.9100549074388355e-3
    mixed_sink_state_seen = False
    grid = [index / 10 for index in range(1, 10)]
    for cao in grid:
        for alumina in grid:
            silica = 1.0 - cao - alumina
            if silica < 0.0:
                continue
            composition = {"CaO": cao, "Al2O3": alumina, "SiO2": silica}
            result = evaluate(
                composition,
                1873.15,
                pack,
                allow_extrapolation=True,
                allow_out_of_envelope=True,
            )
            exhausted_sinks = []
            present_sinks = []
            for parent in ("SiO2", "Al2O3"):
                if composition[parent] <= 0.0:
                    continue
                index = pack.parent_oxides.index(parent)
                ratio = float(
                    result.parent_x_star[index] / result.parent_x[index]
                )
                present_sinks.append(parent)
                if ratio < edge_threshold:
                    exhausted_sinks.append(parent)
            edge_flags = [
                flag
                for flag in result.labels.flags
                if "species-coverage-edge" in flag
            ]
            flagged_sinks = [
                parent
                for parent in present_sinks
                if any(f"free x*({parent})" in flag for flag in edge_flags)
            ]
            assert set(flagged_sinks) == set(exhausted_sinks), composition
            assert len(edge_flags) == len(exhausted_sinks), composition
            if len(present_sinks) == 2 and len(exhausted_sinks) == 1:
                mixed_sink_state_seen = True
                assert edge_flags, composition
                assert f"free x*({exhausted_sinks[0]})" in edge_flags[0]
    assert mixed_sink_state_seen


def test_paper_demonstrated_window_flag_names_active_rows() -> None:
    pack = load_datapack()
    result = evaluate({name: 0.125 for name in pack.parent_oxides}, 1800.0, pack)
    paper_flags = [
        flag for flag in result.labels.flags if "paper-demonstrated-window" in flag
    ]
    assert len(paper_flags) == 1
    assert "Mg2SiO4" in paper_flags[0]
    assert "K2SiO3" not in paper_flags[0]
    assert sum(domain is not None for domain in pack.kernel_datapack.paper_domains) == 34


def test_wt_to_mol_known_value() -> None:
    # Derivation: molar mass SiO2 = 60.0843 g/mol, FeO = 71.844 g/mol.
    # 60.0843 g SiO2 = 1.0000 mol SiO2; 71.844 g FeO = 1.0000 mol FeO.
    # A 60.0843 g + 71.844 g feed at 100 wt-% basis therefore yields exactly
    # 1 mol SiO2 + 1 mol FeO = 2 mol total, with the other six parents zero.
    pack = load_datapack(DATAPACK_PATH)
    composition = {
        "SiO2": 60.0843,
        "MgO": 0.0,
        "FeO": 71.844,
        "CaO": 0.0,
        "Al2O3": 0.0,
        "TiO2": 0.0,
        "Na2O": 0.0,
        "K2O": 0.0,
    }
    result = evaluate(
        composition,
        2500.0,
        pack,
        basis=60.0843 + 71.844,
        basis_type="wt",
    )
    # parent_oxides order: SiO2=0, MgO=1, FeO=2, ...
    assert np.isclose(result.parent_mol[0], 1.0, rtol=1.0e-12, atol=0)
    assert np.isclose(result.parent_mol[1], 0.0, atol=1.0e-15)
    assert np.isclose(result.parent_mol[2], 1.0, rtol=1.0e-12, atol=0)
    assert np.isclose(result.basis, 2.0, rtol=1.0e-12, atol=0)
    assert result.labels.identity["datapack_version"] == "1.0.2"


def test_mol_basis_with_declared_basis() -> None:
    pack = load_datapack(DATAPACK_PATH)
    composition = {name: 0.125 for name in pack.parent_oxides}
    result = evaluate(composition, 2500.0, pack, basis=1.0, basis_type="mol")
    assert np.isclose(result.basis, 1.0, rtol=1.0e-12, atol=0)
    assert np.isclose(result.parent_mol.sum(), 1.0, rtol=1.0e-12, atol=0)


def test_sparse_composition_outside_validated_envelope_evaluates() -> None:
    pack = load_datapack(DATAPACK_PATH)
    composition = _make_alkali_composition(pack, 0.51)
    default = evaluate(composition, 2500.0, pack)
    opted_in = evaluate(
        composition, 2500.0, pack, allow_out_of_envelope=True
    )

    assert default.labels.envelope_status == "outside_validated"
    assert opted_in.labels.envelope_status == "outside_validated"
    for field in ("parent_activity", "parent_gamma", "complex_x", "species_x"):
        assert getattr(default, field).tobytes() == getattr(opted_in, field).tobytes()
    assert default.D == opted_in.D


def test_full_basis_composition_outside_validated_envelope_is_flagged() -> None:
    pack = load_datapack(DATAPACK_PATH)
    # A quarter each as Na2O and K2O, with the remaining half across six
    # non-alkali oxides, puts every parent on a full-basis X(Me2O)=0.5 feed.
    inside_composition = {
        name: (0.25 if name in {"Na2O", "K2O"} else 0.5 / 6.0)
        for name in pack.parent_oxides
    }
    inside_default = evaluate(inside_composition, 2500.0, pack)
    inside_opt_out = evaluate(
        inside_composition, 2500.0, pack, allow_out_of_envelope=False
    )
    assert inside_default.labels.envelope_status == "inside"
    for field in ("parent_activity", "parent_gamma", "complex_x", "species_x"):
        assert getattr(inside_default, field).tobytes() == getattr(
            inside_opt_out, field
        ).tobytes()
    assert inside_default.D == inside_opt_out.D

    composition = {
        name: (0.51 if name == "Na2O" else 0.49 / 7.0)
        for name in pack.parent_oxides
    }
    default = evaluate(composition, 2500.0, pack)
    opted_in = evaluate(
        composition, 2500.0, pack, allow_out_of_envelope=True
    )
    assert default.labels.envelope_status == "outside_validated"
    assert any(
        flag.startswith("composition-envelope-extrapolation:")
        for flag in default.labels.flags
    )
    assert "composition_envelope_extrapolation" in (
        default.uncertainty["Na2O"].unquantified
    )
    for field in ("parent_activity", "parent_gamma", "complex_x", "species_x"):
        assert getattr(default, field).tobytes() == getattr(opted_in, field).tobytes()
    assert default.D == opted_in.D

    with pytest.raises(ImccCompositionOutsideValidatedEnvelopeError) as exc:
        evaluate(
            composition, 2500.0, pack, allow_out_of_envelope=False
        )
    assert exc.value.code == "imcc_composition_outside_validated_envelope"
    assert "X_Me2O=" in str(exc.value)
    assert "bound 0.5" in str(exc.value)


@pytest.mark.parametrize(
    ("composition", "envelope_status"),
    (
        ({"SiO2": 1.0}, "inside"),
        ({"MgO": 1.0}, "inside"),
        ({"CaO": 1.0}, "inside"),
        ({"Al2O3": 1.0}, "inside"),
        ({"FeO": 1.0}, "inside"),
        ({"TiO2": 1.0}, "inside"),
        ({"Na2O": 1.0}, "outside_validated"),
        ({"K2O": 1.0}, "outside_validated"),
        ({"MgO": 1.0, "SiO2": 1.0}, "inside"),
        ({"CaO": 1.0, "SiO2": 1.0}, "inside"),
        ({"Al2O3": 1.0, "SiO2": 1.0}, "inside"),
        ({"CaO": 1.0, "Al2O3": 1.0}, "inside"),
        ({"MgO": 1.0, "Al2O3": 1.0}, "inside"),
    ),
)
@pytest.mark.parametrize("temperature", (1873.0, 2073.0))
def test_pure_oxide_and_binary_inputs_are_stable_with_envelope_option(
    composition: dict[str, float], envelope_status: str, temperature: float,
) -> None:
    default = evaluate(composition, temperature)
    opted_in = evaluate(
        composition, temperature, allow_out_of_envelope=True
    )

    assert default.labels.envelope_status == envelope_status
    assert opted_in.labels.envelope_status == envelope_status
    for field in ("parent_activity", "parent_gamma", "complex_x", "species_x"):
        assert getattr(default, field).tobytes() == getattr(opted_in, field).tobytes()
    assert default.D == opted_in.D


def test_composition_envelope_boundary_is_inside() -> None:
    pack = load_datapack(DATAPACK_PATH)
    result = evaluate(_make_alkali_composition(pack, 0.5), 2500.0, pack)
    assert result.labels.envelope_status == "inside"


def test_allow_out_of_envelope_labels_result() -> None:
    pack = load_datapack(DATAPACK_PATH)
    result = evaluate(
        _make_alkali_composition(pack, 0.51),
        2500.0,
        pack,
        allow_out_of_envelope=True,
    )
    assert result.labels.envelope_status == "outside_validated"


def test_in_envelope_composition_labels_result() -> None:
    pack = load_datapack(DATAPACK_PATH)
    result = evaluate(_make_uniform_composition(pack), 2500.0, pack)
    assert result.labels.envelope_status == "inside"


def test_known_alkali_notice_only_applies_to_nonzero_alkali() -> None:
    result = evaluate({"SiO2": 1.0}, 2500.0)
    assert result.labels.notices == ()


def test_refusal_ferric_input_in_composition() -> None:
    pack = load_datapack(DATAPACK_PATH)
    composition = {"SiO2": 1.0, "Fe2O3": 0.1}
    with pytest.raises(ImccFerricInputUnsupportedError):
        evaluate(composition, 2500.0, pack)


def test_refusal_component_outside_domain_in_composition() -> None:
    pack = load_datapack(DATAPACK_PATH)
    composition = {"SiO2": 1.0, "ZrO2": 0.1}
    with pytest.raises(ImccComponentOutsideDomainError) as exc:
        evaluate(composition, 2500.0, pack)
    assert exc.value.code == "imcc_component_outside_domain"


def test_refusal_composition_incomplete_basis_mismatch() -> None:
    pack = load_datapack(DATAPACK_PATH)
    composition = {"SiO2": 0.5, "FeO": 0.6}
    with pytest.raises(ImccCompositionIncompleteError):
        evaluate(composition, 2500.0, pack, basis=1.0)


def test_refusal_composition_incomplete_negative_value() -> None:
    pack = load_datapack(DATAPACK_PATH)
    composition = {"SiO2": -0.1, "FeO": 1.1}
    with pytest.raises(ImccCompositionIncompleteError):
        evaluate(composition, 2500.0, pack)


def test_refusal_T_outside_domain_when_extrapolation_is_disabled() -> None:
    pack = load_datapack(DATAPACK_PATH)
    composition = _make_uniform_composition(pack)
    with pytest.raises(ImccTOutsideDatapackDomainError):
        evaluate(composition, 500.0, pack, allow_extrapolation=False)
    with pytest.raises(ImccTOutsideDatapackDomainError, match="not a positive finite"):
        evaluate(composition, 0.0, pack)


def test_refusal_nonconvergence() -> None:
    pack = load_datapack(DATAPACK_PATH)
    composition = _make_uniform_composition(pack)
    with pytest.raises(ImccNonconvergenceError) as exc:
        evaluate(composition, 2500.0, pack, max_iter=0)
    assert exc.value.diagnostics["iterations"] == 0


def test_refusal_malformed_datapack(tmp_path: Path) -> None:
    bad_path = tmp_path / "bad.json"
    bad_path.write_text(json.dumps({"invalid": True}))
    with pytest.raises(ImccMalformedDatapackError):
        load_datapack(bad_path)


def test_refusal_malformed_datapack_bad_json(tmp_path: Path) -> None:
    bad_path = tmp_path / "bad.json"
    bad_path.write_text("not json")
    with pytest.raises(ImccMalformedDatapackError):
        load_datapack(bad_path)


def test_refusal_contaminated_published_core_extension_row(tmp_path: Path) -> None:
    data = json.loads(DATAPACK_PATH.read_text())
    data["rows"][0].update(
        {
            "complex": "FeS",
            "nu": {"FeO": 1, "S": 1},
            "provenance_class": "extension-compound-thermo",
        }
    )
    bad_path = tmp_path / "contaminated.json"
    bad_path.write_text(json.dumps(data))

    with pytest.raises(ImccMalformedDatapackError) as exc:
        load_datapack(bad_path)
    assert exc.value.code == "imcc_malformed_datapack"
    assert "canonical hash mismatch" in str(exc.value)


def test_refusal_published_core_unknown_nu_key(tmp_path: Path) -> None:
    data = json.loads(DATAPACK_PATH.read_text())
    data["rows"][1]["nu"]["MnO"] = 1
    bad_path = tmp_path / "unknown-nu.json"
    bad_path.write_text(json.dumps(data))

    with pytest.raises(ImccMalformedDatapackError) as exc:
        load_datapack(bad_path)
    assert "canonical hash mismatch" in str(exc.value)


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("complex", "FeS"),
        (
            "nu",
            {
                "SiO2": 1,
                "MgO": 3,
                "FeO": 0,
                "CaO": 0,
                "Al2O3": 0,
                "TiO2": 0,
                "Na2O": 0,
                "K2O": 0,
            },
        ),
    ],
)
def test_refusal_published_core_manifest_deviation(
    tmp_path: Path, field: str, value: object
) -> None:
    data = json.loads(DATAPACK_PATH.read_text())
    data["rows"][0][field] = value
    bad_path = tmp_path / "manifest-deviation.json"
    bad_path.write_text(json.dumps(data))

    with pytest.raises(ImccMalformedDatapackError) as exc:
        load_datapack(bad_path)
    assert "canonical hash mismatch" in str(exc.value)


@pytest.mark.parametrize(("field", "delta"), [("A", 0.5), ("B", -12.0)])
def test_refusal_published_core_altered_thermochemistry(
    tmp_path: Path, field: str, delta: float
) -> None:
    data = json.loads(DATAPACK_PATH.read_text())
    data["rows"][0][field] += delta
    bad_path = tmp_path / f"altered-{field}.json"
    bad_path.write_text(json.dumps(data))

    with pytest.raises(ImccMalformedDatapackError) as exc:
        load_datapack(bad_path)
    assert "canonical hash mismatch" in str(exc.value)


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("provenance_class", "extension-compound-thermo"),
        ("T_domain_K", [1.0, 1.0e9]),
        ("T_domain_basis", "forged-domain"),
        ("source", "forged-source"),
        ("future_identity_field", "forged-future-value"),
    ],
)
def test_refusal_published_core_any_row_field_hash_deviation(
    tmp_path: Path, field: str, value: object
) -> None:
    data = json.loads(DATAPACK_PATH.read_text())
    data["rows"][0][field] = value
    bad_path = tmp_path / f"altered-{field}.json"
    bad_path.write_text(json.dumps(data))

    with pytest.raises(ImccMalformedDatapackError) as exc:
        load_datapack(bad_path)
    assert exc.value.code == "imcc_malformed_datapack"
    assert "canonical hash mismatch" in str(exc.value)


def test_refusal_published_core_extra_row_hash_deviation(tmp_path: Path) -> None:
    data = json.loads(DATAPACK_PATH.read_text())
    extra = dict(data["rows"][0])
    extra["complex"] = "forged-row-39"
    data["rows"].append(extra)
    bad_path = tmp_path / "extra-row.json"
    bad_path.write_text(json.dumps(data))

    with pytest.raises(ImccMalformedDatapackError) as exc:
        load_datapack(bad_path)
    assert "exactly 38 published-core rows" in str(exc.value)


def test_refusal_published_datapack_version_hash_deviation(tmp_path: Path) -> None:
    data = json.loads(DATAPACK_PATH.read_text())
    data["imcc_sf04_datapack_version"] = "1.0.3"
    bad_path = tmp_path / "altered-version.json"
    bad_path.write_text(json.dumps(data))

    with pytest.raises(ImccMalformedDatapackError) as exc:
        load_datapack(bad_path)
    assert "canonical hash mismatch" in str(exc.value)


def test_canonical_manifest_normalizes_equivalent_json_numbers(
    tmp_path: Path,
) -> None:
    data = json.loads(DATAPACK_PATH.read_text())
    data["rows"][0]["row"] = 1.0
    data["rows"][0]["nu"]["SiO2"] = 1.0
    data["rows"][0]["T_domain_K"] = [1700.0, 3000.0]
    equivalent_path = tmp_path / "equivalent-numbers.json"
    equivalent_path.write_text(json.dumps(data))

    pack = load_datapack(equivalent_path)
    assert pack.version == "1.0.2"
    assert pack.model_id == "IMCC-SF04"
    assert set(pack.kernel_datapack.coverage.values()) == {"A-published-imcc"}


def test_refusal_raw_datapack_through_adapter() -> None:
    loaded = load_datapack(DATAPACK_PATH)
    source = loaded.kernel_datapack
    raw = ImccDatapack(
        reactions=source.reactions,
        nu=source.nu,
        A=source.A,
        B=source.B,
        domains=source.domains,
        version=source.version,
        parent_oxides=source.parent_oxides,
    )

    with pytest.raises(ImccUnprovenDatapackError) as exc:
        evaluate(_make_uniform_composition(loaded), 2500.0, raw)
    assert exc.value.code == "imcc_unproven_datapack"


def test_explicit_research_datapack_labels_survive_adapter() -> None:
    loaded = load_datapack(DATAPACK_PATH)
    source = loaded.kernel_datapack
    raw = ImccDatapack(
        reactions=source.reactions,
        nu=source.nu,
        A=source.A,
        B=source.B,
        domains=source.domains,
        version="research-test",
        parent_oxides=source.parent_oxides,
    )
    labelled = label_research_datapack(
        raw,
        model_id="IMCC-SF04-RE",
        coverage="RE-research",
    )

    result = evaluate(_make_uniform_composition(loaded), 2500.0, labelled)
    assert result.labels.identity["model_id"] == "IMCC-SF04-RE"
    assert set(result.labels.coverage.values()) == {"RE-research"}
    assert not hasattr(result.labels, "trust")


@pytest.mark.parametrize(
    ("model_id", "coverage"),
    [
        ("IMCC-SF04", "RE-research"),
        ("IMCC-SF04-RE", "A-published-imcc"),
    ],
)
def test_research_labelling_helper_cannot_claim_published_identity(
    model_id: str, coverage: str
) -> None:
    loaded = load_datapack(DATAPACK_PATH)
    with pytest.raises(ValueError, match="cannot claim published"):
        label_research_datapack(
            loaded.kernel_datapack,
            model_id=model_id,
            coverage=coverage,
        )


def test_loaded_published_pack_carries_identity_into_kernel() -> None:
    pack = load_datapack(DATAPACK_PATH)
    result = solve_imcc_sf04(
        [0.125] * len(pack.parent_oxides),
        2500.0,
        pack.kernel_datapack,
    )
    assert result.labels.model_id == "IMCC-SF04"
    assert set(result.labels.coverage.values()) == {"A-published-imcc"}
    assert result.labels.evidence_class == "internal-analytical"


def test_loaded_pack_identity_inputs_are_immutable() -> None:
    kernel = load_datapack(DATAPACK_PATH).kernel_datapack
    assert isinstance(kernel.reactions, tuple)
    for array in (kernel.nu, kernel.A, kernel.B):
        assert not array.flags.writeable
        with pytest.raises(ValueError, match="WRITEABLE"):
            array.setflags(write=True)
    with pytest.raises(ValueError, match="read-only"):
        kernel.A[0] += 0.5


def test_kernel_identity_issuer_refuses_altered_published_pack() -> None:
    source = load_datapack(DATAPACK_PATH).kernel_datapack
    altered_A = np.array(source.A, copy=True)
    altered_A[0] += 0.5
    altered = ImccDatapack(
        reactions=source.reactions,
        nu=source.nu,
        A=altered_A,
        B=source.B,
        domains=source.domains,
        version=source.version,
        parent_oxides=source.parent_oxides,
    )
    coverage = {
        name: "A-published-imcc"
        for name in (*altered.parent_oxides, *altered.reactions)
    }

    with pytest.raises(ValueError, match="complete canonical datapack hash"):
        _label_loaded_datapack(
            altered,
            model_id="IMCC-SF04",
            coverage=coverage,
        )


def test_kernel_identity_issuer_rejects_stale_published_hash_for_altered_pack() -> None:
    source = load_datapack(DATAPACK_PATH).kernel_datapack
    altered_A = np.array(source.A, copy=True)
    altered_A[0] += 0.5
    altered = ImccDatapack(
        reactions=source.reactions,
        nu=source.nu,
        A=altered_A,
        B=source.B,
        domains=source.domains,
        version=source.version,
        parent_oxides=source.parent_oxides,
    )
    coverage = {
        name: "A-published-imcc"
        for name in (*altered.parent_oxides, *altered.reactions)
    }

    with pytest.raises(ValueError, match="kernel content matching"):
        _label_loaded_datapack(
            altered,
            model_id="IMCC-SF04",
            coverage=coverage,
            published_manifest_sha256=source.binding_digest,
            binding_digest=source.binding_digest,
        )


def test_kernel_identity_issuer_rejects_stale_extension_digest_for_changed_coefficient() -> None:
    loaded = load_datapack(EXTENSION_DATAPACK_PATH)
    source = loaded.kernel_datapack
    altered_A = np.array(source.A, copy=True)
    altered_A[0] += 0.5
    altered = ImccDatapack(
        reactions=source.reactions,
        nu=source.nu,
        A=altered_A,
        B=source.B,
        domains=source.domains,
        version=source.version,
        parent_oxides=source.parent_oxides,
        paper_domains=source.paper_domains,
    )

    with pytest.raises(ValueError, match="kernel content matching"):
        _label_loaded_datapack(
            altered,
            model_id=loaded.model_id,
            coverage=source.coverage,
            published_manifest_sha256=kernel._PUBLISHED_DATAPACK_SHA256,
            binding_digest=source.binding_digest,
        )


def test_kernel_identity_issuer_rejects_extension_parent_in_published_column() -> None:
    loaded = load_datapack(EXTENSION_DATAPACK_PATH)
    source = loaded.kernel_datapack
    altered_nu = np.array(source.nu, copy=True)
    extension_parent_row = len(kernel._PUBLISHED_PARENT_OXIDES)
    altered_nu[extension_parent_row, 0] += 0.5
    altered = ImccDatapack(
        reactions=source.reactions,
        nu=altered_nu,
        A=source.A,
        B=source.B,
        domains=source.domains,
        version=source.version,
        parent_oxides=source.parent_oxides,
        paper_domains=source.paper_domains,
    )

    with pytest.raises(ValueError, match="kernel content matching"):
        _label_loaded_datapack(
            altered,
            model_id=loaded.model_id,
            coverage=source.coverage,
            published_manifest_sha256=kernel._PUBLISHED_DATAPACK_SHA256,
            binding_digest=source.binding_digest,
        )


def test_kernel_identity_issuer_rejects_stale_nonpublished_digest() -> None:
    loaded = load_datapack()
    source = loaded.kernel_datapack
    altered_A = np.array(source.A, copy=True)
    altered_A[0] += 0.5
    altered = ImccDatapack(
        reactions=source.reactions,
        nu=source.nu,
        A=altered_A,
        B=source.B,
        domains=source.domains,
        version=source.version,
        parent_oxides=source.parent_oxides,
        paper_domains=source.paper_domains,
    )

    with pytest.raises(ValueError, match="binding digest does not match"):
        _label_loaded_datapack(
            altered,
            model_id=loaded.model_id,
            coverage=source.coverage,
            binding_digest=source.binding_digest,
        )


def test_kernel_identity_rejects_modified_nonpublished_pack_with_original_manifest(
    monkeypatch,
) -> None:
    original_label = model_module._label_loaded_datapack
    loader_arguments = []

    def capture_manifest(datapack, **kwargs):
        if kwargs.get("binding_manifest") is not None:
            loader_arguments.append(kwargs.copy())
        return original_label(datapack, **kwargs)

    monkeypatch.setattr(model_module, "_label_loaded_datapack", capture_manifest)
    loaded = load_datapack()
    assert loader_arguments
    original_manifest_arguments = loader_arguments[-1]
    assert original_manifest_arguments["binding_manifest"].content_digest

    source = loaded.kernel_datapack
    unrecorded_manifest_arguments = original_manifest_arguments.copy()
    unrecorded_manifest_arguments["binding_manifest"] = dict(
        original_manifest_arguments["binding_manifest"]
    )
    with pytest.raises(ValueError, match="binding manifest does not match"):
        _label_loaded_datapack(source, **unrecorded_manifest_arguments)

    altered_A = np.array(source.A, copy=True)
    altered_A[0] += 0.5
    altered = ImccDatapack(
        reactions=source.reactions,
        nu=source.nu,
        A=altered_A,
        B=source.B,
        domains=source.domains,
        version=source.version,
        parent_oxides=source.parent_oxides,
        paper_domains=source.paper_domains,
    )

    with pytest.raises(ValueError, match="binding manifest does not match"):
        _label_loaded_datapack(altered, **original_manifest_arguments)


def test_evaluate_reuses_loaded_content_identity(monkeypatch) -> None:
    loaded = load_datapack(DATAPACK_PATH)

    def reject_rehash(*args, **kwargs):
        pytest.fail("evaluate() recomputed a loaded pack's content identity")

    monkeypatch.setattr(kernel, "_kernel_datapack_binding_payload", reject_rehash)
    evaluate(_make_uniform_composition(loaded), 2500.0, loaded)
    evaluate(_make_uniform_composition(loaded), 2500.0, loaded)


def test_kernel_identity_issuer_refuses_extension_nu_in_published_core() -> None:
    source = load_datapack(DATAPACK_PATH).kernel_datapack
    extended_nu = np.vstack([source.nu, np.zeros(source.n_complexes)])
    extended_nu[-1, 0] = 1.0
    altered = ImccDatapack(
        reactions=source.reactions,
        nu=extended_nu,
        A=source.A,
        B=source.B,
        domains=source.domains,
        version=f"{source.version}-forged-ext",
        parent_oxides=(*source.parent_oxides, "S"),
    )
    coverage = {
        name: ("EXT-SP" if name == "S" else "A-published-imcc")
        for name in (*altered.parent_oxides, *altered.reactions)
    }

    with pytest.raises(ValueError, match="complete canonical datapack hash"):
        _label_loaded_datapack(
            altered,
            model_id="IMCC-SF04-EXT",
            coverage=coverage,
        )


def test_kernel_identity_issuer_refuses_duplicate_extension_name() -> None:
    source = load_datapack(DATAPACK_PATH).kernel_datapack
    duplicate = ImccDatapack(
        reactions=source.reactions,
        nu=np.vstack([source.nu, np.zeros(source.n_complexes)]),
        A=source.A,
        B=source.B,
        domains=source.domains,
        version=f"{source.version}-duplicate",
        parent_oxides=(*source.parent_oxides, "SiO2"),
    )
    coverage = {
        name: "A-published-imcc"
        for name in (*duplicate.parent_oxides, *duplicate.reactions)
    }

    with pytest.raises(ValueError, match="globally unique"):
        _label_loaded_datapack(
            duplicate,
            model_id="IMCC-SF04-EXT",
            coverage=coverage,
        )


def test_refusal_classes_inherit_from_imcc_refusal() -> None:
    for cls in (
        ImccComponentOutsideDomainError,
        ImccCompositionOutsideValidatedEnvelopeError,
        ImccCompositionIncompleteError,
        ImccFerricInputUnsupportedError,
        ImccMQMCandidateOutOfScopeError,
        ImccNonconvergenceError,
        ImccTOutsideDatapackDomainError,
        ImccMalformedDatapackError,
        ImccUnprovenDatapackError,
    ):
        assert issubclass(cls, ImccRefusal)


def test_label_block_fields_and_denylist() -> None:
    pack = load_datapack(DATAPACK_PATH)
    composition = _make_uniform_composition(pack)
    result = evaluate(composition, 2500.0, pack)
    labels = result.labels
    assert isinstance(labels, ImccAdapterLabels)
    assert labels.identity["model_id"] == "IMCC-SF04"
    assert labels.identity["datapack_version"] == "1.0.2"
    assert not hasattr(labels, "trust")
    for name in result.species_names:
        assert labels.coverage[name] == "A-published-imcc"


def test_package_exports_only_denied_adapter_solve_path() -> None:
    assert not any(name.startswith("solve_") for name in imcc_sf04.__all__)
    assert not any(name.startswith("solve_") for name in dir(imcc_sf04))
    assert not hasattr(imcc_sf04, "solve_imcc_sf04")
    assert "ImccAdapterLabels" in imcc_sf04.__all__
    assert "ImccLabels" not in imcc_sf04.__all__
    for name in (
        "IMCC_GAS_CHANNEL_SPECIES",
        "IMCC_GAS_UNAVAILABLE_SPECIES",
        "IMCC_GAS_WORKBOOK_IN_DOMAIN_SPECIES",
        "IMCC_PARENT_OXIDES",
        "R_J_MOL_K",
    ):
        assert name not in imcc_sf04.__all__

    pack = load_datapack(DATAPACK_PATH)
    result = imcc_sf04.evaluate(_make_uniform_composition(pack), 2500.0, pack)
    assert not hasattr(result.labels, "trust")


def test_extrapolation_flag() -> None:
    pack = load_datapack(DATAPACK_PATH)
    # Binary MgO-SiO2 at 1600 K: only Mg-silicate complexes are active, and
    # 1600 K is just below the SF04-exercised domain [1700, 3000] K.
    composition = {
        "SiO2": 0.5,
        "MgO": 0.5,
        "FeO": 0.0,
        "CaO": 0.0,
        "Al2O3": 0.0,
        "TiO2": 0.0,
        "Na2O": 0.0,
        "K2O": 0.0,
    }
    # The default and explicit continuation preserve the same point values.
    result = evaluate(composition, 1600.0, pack)
    explicit = evaluate(composition, 1600.0, pack, allow_extrapolation=True)
    assert result.extrapolated is True
    for field in ("parent_activity", "parent_gamma", "complex_x", "species_x"):
        assert getattr(result, field).tobytes() == getattr(explicit, field).tobytes()
    assert result.D == explicit.D
    assert "temperature_extrapolation" in result.uncertainty["MgO"].unquantified
    assert isinstance(result.labels, ImccAdapterLabels)

    with pytest.raises(ImccTOutsideDatapackDomainError):
        evaluate(composition, 1600.0, pack, allow_extrapolation=False)

    in_domain = evaluate(composition, 1800.0, pack)
    in_domain_opt_out = evaluate(
        composition, 1800.0, pack, allow_extrapolation=False
    )
    assert in_domain.extrapolated is False
    for field in ("parent_activity", "parent_gamma", "complex_x", "species_x"):
        assert getattr(in_domain, field).tobytes() == getattr(
            in_domain_opt_out, field
        ).tobytes()
    assert in_domain.D == in_domain_opt_out.D
