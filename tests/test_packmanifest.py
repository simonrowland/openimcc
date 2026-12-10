"""Regression tests for datapack manifest validation."""

from __future__ import annotations

import json
from pathlib import Path

from tools import packmanifest


def test_current_pack_manifest_matches_packaged_data() -> None:
    assert packmanifest.main(["--check"]) == 0


def test_check_rejects_duplicate_bad_record_and_wrong_pack_count(
    tmp_path, monkeypatch, capsys
) -> None:
    pack_dir = tmp_path / "packs"
    pack_dir.mkdir()
    (pack_dir / "one.json").write_text('{"rows": []}\n', encoding="utf-8")
    manifest_path = pack_dir / "MANIFEST.json"
    monkeypatch.setattr(packmanifest, "PACK_DIR", pack_dir)
    monkeypatch.setattr(packmanifest, "MANIFEST", manifest_path)

    manifest = packmanifest.build()
    bad_record = {**manifest["packs"][0], "sha256": "0" * 64}
    manifest["packs"].insert(0, bad_record)
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    assert packmanifest.main(["--check"]) == 1
    assert "duplicate filename(s) in manifest: one.json" in capsys.readouterr().err

    manifest["packs"] = []
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    assert packmanifest.main(["--check"]) == 1
    assert (
        "manifest has 0 pack record(s); found 1 pack(s) on disk"
        in capsys.readouterr().err
    )


def _isolated_manifest(tmp_path, monkeypatch) -> tuple[Path, Path]:
    pack_dir = tmp_path / "packs"
    gas_dir = tmp_path / "gas"
    pack_dir.mkdir()
    gas_dir.mkdir()
    (pack_dir / "one.json").write_text('{"rows": []}\n', encoding="utf-8")
    manifest_path = pack_dir / "MANIFEST.json"
    monkeypatch.setattr(packmanifest, "PACK_DIR", pack_dir)
    monkeypatch.setattr(packmanifest, "GAS_DIR", gas_dir)
    monkeypatch.setattr(packmanifest, "MANIFEST", manifest_path)
    monkeypatch.setattr(
        packmanifest,
        "_runtime_default_versions",
        lambda: {"melt": "melt-v1", "redox": "redox-v1"},
    )
    monkeypatch.setattr(packmanifest, "_runtime_default_combination", lambda: {})
    return pack_dir, manifest_path


def test_write_refuses_corrupt_existing_manifest_without_overwriting(
    tmp_path, monkeypatch, capsys
) -> None:
    _pack_dir, manifest_path = _isolated_manifest(tmp_path, monkeypatch)
    corrupt = "{ not valid JSON\n"
    manifest_path.write_text(corrupt, encoding="utf-8")

    result = packmanifest.main(["--write"])

    assert result != 0
    assert manifest_path.read_text(encoding="utf-8") == corrupt
    assert "existing manifest" in capsys.readouterr().err


def test_write_refuses_invalid_rebuilt_metadata_without_overwriting(
    tmp_path, monkeypatch, capsys
) -> None:
    _pack_dir, manifest_path = _isolated_manifest(tmp_path, monkeypatch)
    original = json.dumps(
        {
            "packs": [
                {"file": "one.json", "role": "opt-in", "family": "candidate"}
            ],
            "tables": [],
            "DEFAULT-COMBINATION": {},
        }
    )
    manifest_path.write_text(original, encoding="utf-8")

    result = packmanifest.main(["--write"])

    assert result != 0
    assert manifest_path.read_text(encoding="utf-8") == original
    assert "invalid manifest metadata" in capsys.readouterr().err


def _lifecycle_manifest() -> dict:
    return {
        "packs": [
            {
                "file": "melt-default.json",
                "datapack_version": "melt-v2",
                "role": "default",
            },
            {
                "file": "openimcc-redox-default.json",
                "datapack_version": "redox-v4",
                "role": "historical",
                "superseded_by": "openimcc-redox-cr-v2.json",
            },
            {
                "file": "openimcc-redox-cr-v1.json",
                "role": "historical",
                "family": "redox-cr",
                "superseded_by": "openimcc-redox-cr-v2.json",
            },
            {
                "file": "openimcc-redox-cr-v2.json",
                "datapack_version": "redox-v4",
                "role": "default",
                "family": "redox-cr",
            },
        ]
    }


def test_lifecycle_roles_validate_defaults_history_and_candidate_family() -> None:
    issues = packmanifest._validate_roles(
        _lifecycle_manifest(), {"melt": "melt-v2", "redox": "redox-v4"}
    )

    assert issues == []


def test_lifecycle_roles_reject_invalid_metadata() -> None:
    manifest = _lifecycle_manifest()
    manifest["packs"][0]["role"] = "primary"
    manifest["packs"][2]["superseded_by"] = "absent.json"
    manifest["packs"].append(
        {"file": "openimcc-redox-cr-v3.json", "role": "opt-in", "family": "redox-cr"}
    )
    manifest["packs"].append(
        {"file": "openimcc-redox-cr-v4.json", "role": "opt-in", "family": "redox-cr"}
    )

    issues = packmanifest._validate_roles(
        manifest, {"melt": "melt-v2", "redox": "redox-v4"}
    )

    assert any("invalid or missing role" in issue for issue in issues)
    assert any("not in the manifest" in issue for issue in issues)
    assert any("at most one current opt-in" in issue for issue in issues)


def test_lifecycle_roles_reject_self_supersession() -> None:
    manifest = _lifecycle_manifest()
    manifest["packs"][2]["superseded_by"] = "openimcc-redox-cr-v1.json"

    issues = packmanifest._validate_roles(
        manifest, {"melt": "melt-v2", "redox": "redox-v4"}
    )

    assert any("cannot supersede itself" in issue for issue in issues)


def test_lifecycle_roles_reject_cross_family_supersession() -> None:
    manifest = _lifecycle_manifest()
    manifest["packs"][2]["superseded_by"] = "melt-default.json"

    issues = packmanifest._validate_roles(
        manifest, {"melt": "melt-v2", "redox": "redox-v4"}
    )

    assert any("must stay within candidate family" in issue for issue in issues)


def test_lifecycle_roles_reject_supersession_cycle() -> None:
    manifest = _lifecycle_manifest()
    manifest["packs"][2]["superseded_by"] = "openimcc-redox-cr-v0.json"
    manifest["packs"].append(
        {
            "file": "openimcc-redox-cr-v0.json",
            "role": "historical",
            "family": "redox-cr",
            "superseded_by": "openimcc-redox-cr-v1.json",
        }
    )

    issues = packmanifest._validate_roles(
        manifest, {"melt": "melt-v2", "redox": "redox-v4"}
    )

    assert any("superseded_by cycle" in issue for issue in issues)


def test_lifecycle_defaults_must_match_runtime_versions() -> None:
    manifest = _lifecycle_manifest()

    issues = packmanifest._validate_roles(
        manifest, {"melt": "melt-v1", "redox": "redox-v4"}
    )

    assert any("does not match the runtime default version" in issue for issue in issues)


def test_build_preserves_existing_lifecycle_metadata(tmp_path, monkeypatch) -> None:
    pack_dir = tmp_path / "packs"
    pack_dir.mkdir()
    (pack_dir / "one.json").write_text('{"rows": []}\n', encoding="utf-8")
    manifest_path = pack_dir / "MANIFEST.json"
    manifest_path.write_text(
        json.dumps(
            {
                "packs": [
                    {
                        "file": "one.json",
                        "role": "opt-in",
                        "family": "example",
                    }
                ],
                "tables": [],
            }
        ),
        encoding="utf-8",
    )
    monkeypatch.setattr(packmanifest, "PACK_DIR", pack_dir)
    monkeypatch.setattr(packmanifest, "MANIFEST", manifest_path)

    entry = packmanifest.build()["packs"][0]

    assert entry["role"] == "opt-in"
    assert entry["family"] == "example"


def test_default_combination_has_one_reasoned_default_per_kind() -> None:
    manifest = json.loads(packmanifest.MANIFEST.read_text(encoding="utf-8"))
    entries = [*manifest["packs"], *manifest["tables"]]
    defaults = {
        kind: [
            entry for entry in entries
            if entry["kind"] == kind and entry["role"] == "default"
        ]
        for kind in packmanifest.MANIFEST_KINDS
    }

    assert all(len(kind_defaults) == 1 for kind_defaults in defaults.values())
    assert packmanifest._validate_kind_defaults(manifest) == []
    expected_combination = {
        kind: {
            "file": kind_defaults[0]["file"],
            "sha256": kind_defaults[0]["sha256"],
        }
        for kind, kind_defaults in defaults.items()
    }
    assert manifest["DEFAULT-COMBINATION"] == expected_combination
    assert expected_combination == packmanifest._runtime_default_combination()
    gas_tables = {
        entry["file"]: entry
        for entry in manifest["tables"]
        if entry["kind"] == "gas"
    }
    assert gas_tables["gas-shomate-default-v2.csv"]["role"] == "default"
    assert gas_tables["gas-shomate-default-v1.csv"]["role"] == "reproduction"
    assert all(
        isinstance(entry.get("not_default_reason"), str)
        and entry["not_default_reason"].strip()
        and "\n" not in entry["not_default_reason"]
        and "\r" not in entry["not_default_reason"]
        for entry in entries if entry["role"] != "default"
    )

    duplicated = json.loads(json.dumps(manifest))
    gas_default = next(
        entry for entry in duplicated["tables"]
        if entry["kind"] == "gas" and entry["role"] == "default"
    )
    duplicated["tables"].append({**gas_default, "file": "second-gas-default.csv"})
    assert any(
        "exactly one gas default" in issue
        for issue in packmanifest._validate_kind_defaults(duplicated)
    )

    missing_reason = json.loads(json.dumps(manifest))
    non_default = next(
        entry for entry in missing_reason["tables"]
        if entry["role"] != "default"
    )
    non_default.pop("not_default_reason")
    assert any(
        "one-line not_default_reason" in issue
        for issue in packmanifest._validate_kind_defaults(missing_reason)
    )
