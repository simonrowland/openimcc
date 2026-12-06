from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import pytest
import yaml

from openimcc import evaluate, load_datapack, load_profile


ROOT = Path(__file__).resolve().parents[1]
PACKS = ROOT / "src/openimcc/data/packs"
V4 = PACKS / "imcc-sf04-d066-v4.json"
V5 = PACKS / "imcc-sf04-d066-v5.json"
CANDIDATE = PACKS / "imcc-sf04-d066-casio3-hess-candidate-v1.json"
PROFILE = "casio3-hess-candidate"
DEFAULT_PACK_SHA256 = "5ad550f626a49ebd683211b6f5fd6d0269eb3f2eec93d714bf7ccb2475e82d29"
DEFAULT_BINDING_DIGEST = "0879f5a8e94dfd844ed5cfcd900677b496a89e717a85f320b3e0b374ebcdc3b0"

_JOIN_PINS = {
    0.35: {
        "default": {"CaO": 0.081868445841248, "SiO2": 0.0007942348423569523},
        "candidate": {"CaO": 0.05340497651099281, "SiO2": 0.0020094417339705005},
    },
    0.45: {
        "default": {"CaO": 0.008113935833911312, "SiO2": 0.027464567246128144},
        "candidate": {"CaO": 0.005655897373041829, "SiO2": 0.06641436581185185},
    },
    0.55: {
        "default": {"CaO": 0.0010712553056232731, "SiO2": 0.21548639337561112},
        "candidate": {"CaO": 0.001488035799300476, "SiO2": 0.259117756376466},
    },
}


def _rows(path: Path) -> dict[str, dict]:
    return {
        row["complex"]: row
        for row in json.loads(path.read_text(encoding="utf-8"))["rows"]
    }


def test_candidate_replaces_only_the_casio3_row_with_v5_provenance() -> None:
    base_rows = _rows(V4)
    hess_rows = _rows(V5)
    candidate_rows = _rows(CANDIDATE)

    assert candidate_rows.keys() == base_rows.keys() == hess_rows.keys()
    for name, base_row in base_rows.items():
        if name == "CaSiO3":
            assert candidate_rows[name] == hess_rows[name]
        else:
            assert candidate_rows[name] == base_row

    candidate_pack = json.loads(CANDIDATE.read_text(encoding="utf-8"))
    hess_pack = json.loads(V5.read_text(encoding="utf-8"))
    for source_ref in hess_rows["CaSiO3"]["source_refs"]:
        assert candidate_pack["sources"][source_ref] == hess_pack["sources"][
            source_ref
        ]


def test_default_pack_hash_and_profile_outputs_stay_pinned() -> None:
    default = load_profile("openimcc").melt_pack
    assert hashlib.sha256(V4.read_bytes()).hexdigest() == DEFAULT_PACK_SHA256
    assert default.binding_digest == DEFAULT_BINDING_DIGEST

    for x_sio2, pins in _JOIN_PINS.items():
        result = evaluate(
            {"CaO": 1.0 - x_sio2, "SiO2": x_sio2},
            1873.15,
            profile="openimcc",
            basis_type="mol",
        )
        for oxide, expected in pins["default"].items():
            assert result.activity(oxide) == pytest.approx(
                expected, rel=1e-12, abs=0.0
            )


def test_candidate_join_outputs_are_pinned_and_cao_slope_is_flatter() -> None:
    """Compare model log10(a(CaO)) slopes against X(SiO2), not residuals."""
    default_cao = []
    candidate_cao = []
    for x_sio2, pins in _JOIN_PINS.items():
        composition = {"CaO": 1.0 - x_sio2, "SiO2": x_sio2}
        default = evaluate(
            composition,
            1873.15,
            profile="openimcc",
            basis_type="mol",
        )
        candidate = evaluate(
            composition,
            1873.15,
            profile=PROFILE,
            basis_type="mol",
        )
        default_cao.append(default.activity("CaO"))
        candidate_cao.append(candidate.activity("CaO"))
        for oxide, expected in pins["candidate"].items():
            assert candidate.activity(oxide) == pytest.approx(
                expected, rel=1e-12, abs=0.0
            )
        assert candidate.activity("SiO2") > default.activity("SiO2")

    default_slope = (
        math.log10(default_cao[-1]) - math.log10(default_cao[0])
    ) / (0.55 - 0.35)
    candidate_slope = (
        math.log10(candidate_cao[-1]) - math.log10(candidate_cao[0])
    ) / (0.55 - 0.35)
    assert candidate_slope > default_slope
    # The candidate note prints these slopes to two decimals.
    assert round(default_slope, 2) == -9.42
    assert round(candidate_slope, 2) == -7.77


def _kume_rmse(points: list[dict], oxide: str, *, candidate: bool) -> float:
    pack = None if candidate else load_datapack(V4)
    residuals = []
    for point in points:
        result = (
            evaluate(
                point["composition_wt_pct"],
                point["temperature_K"],
                profile=PROFILE,
                basis_type="wt",
            )
            if candidate
            else evaluate(
                point["composition_wt_pct"],
                point["temperature_K"],
                pack=pack,
                basis_type="wt",
            )
        )
        residuals.append(
            math.log10(result.activity(oxide) / point["measured"])
        )
    return math.sqrt(sum(value * value for value in residuals) / len(residuals))


def test_kume_binary_silica_rmse_is_pinned() -> None:
    benchmark = yaml.safe_load(
        (ROOT / "benchmarks/sets/basalt-bench-set-v1.yaml").read_text(
            encoding="utf-8"
        )
    )
    points = [
        point
        for point in benchmark["points"]
        if point.get("population") == "kume2000_slag_si_alloy"
        and point.get("temperature_K") == 1873.0
        and point.get("parent_oxide") == "SiO2"
        and set(point.get("composition_wt_pct", {})) <= {"CaO", "SiO2"}
        and point.get("score") is True
    ]
    assert len(points) == 7

    assert round(_kume_rmse(points, "SiO2", candidate=False), 3) == 0.481
    assert round(_kume_rmse(points, "SiO2", candidate=True), 3) == 0.273


def test_kume_slag_rmse_is_mixed_on_public_benchmark_rows() -> None:
    benchmark = yaml.safe_load(
        (ROOT / "benchmarks/sets/basalt-bench-set-v1.yaml").read_text(
            encoding="utf-8"
        )
    )
    points = [
        point
        for point in benchmark["points"]
        if point.get("population") == "kume2000_slag_si_alloy"
        and point.get("temperature_K") in {1823.0, 1873.0}
        and point.get("score") is True
    ]
    cao_points = [point for point in points if point["parent_oxide"] == "CaO"]
    mgo_points = [point for point in points if point["parent_oxide"] == "MgO"]
    assert len(cao_points) == 99
    assert len(mgo_points) == 45

    assert round(_kume_rmse(cao_points, "CaO", candidate=False), 3) == 0.839
    assert round(_kume_rmse(cao_points, "CaO", candidate=True), 3) == 0.761
    assert round(_kume_rmse(mgo_points, "MgO", candidate=False), 3) == 1.146
    assert round(_kume_rmse(mgo_points, "MgO", candidate=True), 3) == 1.248


def test_profile_registers_the_candidate_pack() -> None:
    profile = load_profile(PROFILE)
    assert profile.melt_pack.version == "1.0.0-d066-casio3-hess-candidate-v1"
    assert profile.melt_pack.binding_digest == load_datapack(
        CANDIDATE
    ).binding_digest
    assert "Opt-in" in profile.provenance
