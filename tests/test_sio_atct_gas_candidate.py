from __future__ import annotations

import csv
import hashlib
import json
import math
from decimal import Decimal
from pathlib import Path
import subprocess
import sys

import pytest

from openimcc._constants import R_PUBLISHED_GAS_J_MOL_K
from openimcc.gas import evaluate_gas, load_gas_datapack, species_thermo


ROOT = Path(__file__).resolve().parents[1]
GAS_DIR = ROOT / "src/openimcc/data/gas"
DEFAULT_GAS = GAS_DIR / "gas-shomate-default-v2.csv"
CANDIDATE_GAS = GAS_DIR / "gas-shomate-sio-atct-candidate.csv"
CONDENSATE = GAS_DIR / "condensate-default-v1.csv"


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def _output_bytes(result) -> bytes:
    return json.dumps(
        {
            "pressures": {
                name: float(value).hex() for name, value in result.items()
            },
            "domain_flags": dict(result.domain_flags),
            "provenance_class": dict(result.provenance_class),
            "omitted_channels": dict(result.omitted_channels),
        },
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")


def test_sio_atct_candidate_builder_check_mode_is_current() -> None:
    result = subprocess.run(
        [sys.executable, "tools/build_sio_atct_gas_candidate.py", "--check"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    assert "2 SiO(g) intervals" in result.stdout


def test_sio_atct_candidate_changes_only_sio_g_rows() -> None:
    default_rows = _rows(DEFAULT_GAS)
    candidate_rows = _rows(CANDIDATE_GAS)
    assert len(candidate_rows) == len(default_rows)

    changed_species = set()
    for default, candidate in zip(default_rows, candidate_rows, strict=True):
        if default["species_name"] != "SiO(g)":
            assert candidate == default
            continue

        changed_species.add("SiO|g")
        assert {
            key for key in default if default[key] != candidate[key]
        } == {"F", "Ref"}
        assert candidate["A"] == default["A"]
        assert candidate["B"] == default["B"]
        assert candidate["C"] == default["C"]
        assert candidate["D"] == default["D"]
        assert candidate["E"] == default["E"]
        assert candidate["G"] == default["G"]
        assert candidate["H"] == default["H"]
        assert (
            Decimal(candidate["F"]) - Decimal(default["F"])
            == Decimal("3.216")
        )
        assert candidate["Ref"] == "ATcT-v1.222-SiO"
        assert candidate["table_id"] == default["table_id"]
        assert candidate["construction_method"] == default["construction_method"]

    assert changed_species == {"SiO|g"}


def test_sio_atct_gibbs_shift_and_formation_anchor() -> None:
    default = load_gas_datapack(gas_path=DEFAULT_GAS, oxide_path=CONDENSATE)
    candidate = load_gas_datapack(gas_path=CANDIDATE_GAS, oxide_path=CONDENSATE)
    anchor = json.loads(
        (GAS_DIR / "gas-formation-enthalpy-298.json").read_text(encoding="utf-8")
    )["rows"]["ATcT-v1.222-SiO"]
    assert anchor["formation_enthalpy_298_kJ_mol"] == -97.20
    assert anchor["uncertainty_kJ_mol"] == 0.54
    assert anchor["thermal_function_source_id"] == "O-012"

    for temperature in (1500.0, 1873.0, 2500.0):
        old = species_thermo("SiO", "g", temperature, default)
        new = species_thermo("SiO", "g", temperature, candidate)
        assert new.G_J_mol - old.G_J_mol == pytest.approx(3216.0, abs=1.0e-9)
        assert new.Cp_J_molK == old.Cp_J_molK
        assert new.S_J_molK == old.S_J_molK
        assert new.H_app_kJ_mol - old.H_app_kJ_mol == pytest.approx(
            3.216, abs=1.0e-12
        )
        assert old.formation_enthalpy_298_kJ_mol == -100.416
        assert new.formation_enthalpy_298_kJ_mol == -97.20
        assert new.formation_enthalpy_source_id == "ATcT-v1.222-SiO"


def test_packaged_default_outputs_remain_byte_identical() -> None:
    manifest = json.loads(
        (ROOT / "src/openimcc/data/packs/MANIFEST.json").read_text(encoding="utf-8")
    )
    gas_entry = next(
        entry
        for entry in manifest["tables"]
        if entry["file"] == DEFAULT_GAS.name
    )
    default_sha = hashlib.sha256(DEFAULT_GAS.read_bytes()).hexdigest()
    assert default_sha == (
        "36bce1368cd67457d61c48658a50ea5e584cddadc56ef4ae050a86664af33d72"
    )
    assert default_sha == gas_entry["sha256"]

    packaged = load_gas_datapack()
    explicit = load_gas_datapack(gas_path=DEFAULT_GAS, oxide_path=CONDENSATE)
    activities = {
        "SiO2": 0.55,
        "MgO": 0.05,
        "FeO": 0.10,
        "Al2O3": 0.16,
    }
    for temperature in (1500.0, 1873.0, 2500.0):
        packaged_result = evaluate_gas(activities, temperature, 1.0e-8, packaged)
        explicit_result = evaluate_gas(activities, temperature, 1.0e-8, explicit)
        assert _output_bytes(packaged_result) == _output_bytes(explicit_result)


def test_sio_pressure_uses_the_fixed_melt_gibbs_offset() -> None:
    default = load_gas_datapack(gas_path=DEFAULT_GAS, oxide_path=CONDENSATE)
    candidate = load_gas_datapack(gas_path=CANDIDATE_GAS, oxide_path=CONDENSATE)
    activities = {
        "SiO2": 0.55,
        "MgO": 0.05,
        "FeO": 0.10,
        "Al2O3": 0.16,
    }
    old = evaluate_gas(
        activities,
        1873.0,
        1.0e-8,
        default,
        parent_oxides=("SiO2", "MgO", "FeO", "Al2O3"),
        gas_species=("SiO",),
        allow_extrapolation=False,
    )
    new = evaluate_gas(
        activities,
        1873.0,
        1.0e-8,
        candidate,
        parent_oxides=("SiO2", "MgO", "FeO", "Al2O3"),
        gas_species=("SiO",),
        allow_extrapolation=False,
    )
    delta_log10_pressure = math.log10(float(new["SiO"]) / float(old["SiO"]))
    expected = -3216.0 / (R_PUBLISHED_GAS_J_MOL_K * 1873.0 * math.log(10.0))
    assert delta_log10_pressure == pytest.approx(expected, abs=1.0e-10)
    assert delta_log10_pressure == pytest.approx(-0.0897, abs=2.0e-4)


def test_candidate_gas_table_is_registered_as_opt_in() -> None:
    manifest = json.loads(
        (ROOT / "src/openimcc/data/packs/MANIFEST.json").read_text(encoding="utf-8")
    )
    entry = next(
        table
        for table in manifest["tables"]
        if table["file"] == CANDIDATE_GAS.name
    )
    assert entry["kind"] == "gas"
    assert entry["role"] == "opt-in"
    assert entry["not_default_reason"]
