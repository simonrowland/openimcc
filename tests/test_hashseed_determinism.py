from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys


_TRACE_EVALUATION = r'''
import json
from collections.abc import Mapping

from openimcc import evaluate, gas

composition = {
    "SiO2": 45.0,
    "TiO2": 2.5,
    "Al2O3": 10.0,
    "FeO": 18.0,
    "MgO": 10.0,
    "CaO": 10.5,
    "Na2O": 0.4,
    "K2O": 0.1,
    "MnO": 0.25,
    "Cr2O3": 0.35,
    "P2O5": 0.1,
    "NiO": 0.03,
    "CoO": 0.01,
    "V2O3": 0.02,
    "Cl": 0.02,
}

def stable(value):
    if isinstance(value, float):
        return value.hex()
    if isinstance(value, Mapping):
        return {
            str(key): stable(item)
            for key, item in sorted(value.items(), key=lambda pair: str(pair[0]))
        }
    if isinstance(value, (tuple, list)):
        return [stable(item) for item in value]
    return value

melt = evaluate(composition, 1800.0, basis_type="wt")
activities = {
    name: float(activity)
    for name, activity in zip(melt.parent_oxides, melt.parent_activity, strict=True)
}
vapor = gas.evaluate_gas(
    activities,
    1800.0,
    1e-9,
    gas.load_gas_datapack(),
    composition_wt_pct=composition,
)
al_sio_flag = vapor.domain_flags["AlSiO"]
al_sio_major_flags = (al_sio_flag, *al_sio_flag.additional_major_flags)
al_sio_coefficients = {"Al2O3": 0.5, "SiO2": 1.0}
assert {flag.major_oxide for flag in al_sio_major_flags} == set(al_sio_coefficients)
assert al_sio_major_flags[0].major_oxide == min(
    al_sio_major_flags,
    key=lambda flag: (
        -abs(al_sio_coefficients[flag.major_oxide]) * flag.bias_bound_dex,
        flag.major_oxide,
    ),
).major_oxide
assert all(
    flag.major_oxide in str(al_sio_flag)
    and f"bias_bound_dex={flag.bias_bound_dex:.12g}" in str(al_sio_flag)
    for flag in al_sio_major_flags
)

refusal_composition = {**composition, "SO3": 0.02}
refusal_activities = {**activities, "P2O5": 0.123}
refusal_gas = gas.evaluate_gas(
    refusal_activities,
    1800.0,
    1e-9,
    gas.load_gas_datapack(),
    composition_wt_pct=refusal_composition,
    gas_species=("PS", "O2"),
)
ps_refusal = refusal_gas.omitted_channels["PS"]
assert "P2O5" in ps_refusal.reason and "S2" in ps_refusal.reason
assert ps_refusal.reason.index("P2O5:") < ps_refusal.reason.index("S2:")
assert ps_refusal.triggers == ("P2O5", "SO3")
payload = {
    "melt": {
        "basis": melt.basis.hex(),
        "D": melt.D.hex(),
        "parent_mol": [float(value).hex() for value in melt.parent_mol],
        "parent_x": [float(value).hex() for value in melt.parent_x],
        "parent_x_star": [float(value).hex() for value in melt.parent_x_star],
        "parent_activity": [float(value).hex() for value in melt.parent_activity],
        "parent_gamma": [float(value).hex() for value in melt.parent_gamma],
        "complex_x": [float(value).hex() for value in melt.complex_x],
        "species_x": [float(value).hex() for value in melt.species_x],
        "flags": [str(flag) for flag in melt.labels.flags],
        "notices": [str(notice) for notice in melt.labels.notices],
        "receipt_request": stable(melt.receipt.request),
    },
    "gas": {
        "pressures": stable(dict(vapor)),
        "flags": stable({name: str(flag) if flag is not None else None
                         for name, flag in vapor.domain_flags.items()}),
        "multi_parent_flag": {
            "primary": al_sio_major_flags[0].major_oxide,
            "primary_bound": al_sio_major_flags[0].bias_bound_dex.hex(),
            "parents": [
                [flag.major_oxide, flag.bias_bound_dex.hex()]
                for flag in al_sio_major_flags
            ],
            "text": str(al_sio_flag),
        },
        "al_sio_systematic": [
            [low.hex(), high.hex(), source]
            for low, high, source in vapor.uncertainty["AlSiO"].systematic
        ],
        "notices": [str(notice) for notice in vapor.notices],
        "receipt_request": stable(vapor.receipt.request),
    },
    "refusal_gas": {
        "omitted_channels": {
            name: {
                "text": str(refusal),
                "reason": refusal.reason,
                "triggers": list(refusal.triggers),
            }
            for name, refusal in sorted(refusal_gas.omitted_channels.items())
        },
    },
}
print(json.dumps(payload, sort_keys=True, separators=(",", ":")))
'''


def test_trace_evaluate_and_gas_are_identical_across_hash_seeds() -> None:
    source_root = Path(__file__).resolve().parents[1] / "src"
    outputs: list[bytes] = []
    for seed in ("1", "2", "8675309"):
        env = os.environ.copy()
        env["PYTHONHASHSEED"] = seed
        existing_pythonpath = env.get("PYTHONPATH")
        env["PYTHONPATH"] = (
            str(source_root)
            if not existing_pythonpath
            else os.pathsep.join((str(source_root), existing_pythonpath))
        )
        completed = subprocess.run(
            [sys.executable, "-c", _TRACE_EVALUATION],
            cwd=source_root.parent,
            env=env,
            check=True,
            capture_output=True,
        )
        outputs.append(completed.stdout)

    differences = []
    payloads = [json.loads(output) for output in outputs]
    for left_index in range(len(payloads)):
        for right_index in range(left_index + 1, len(payloads)):
            for section in payloads[left_index]:
                for field in payloads[left_index][section]:
                    if (
                        payloads[left_index][section][field]
                        != payloads[right_index][section][field]
                    ):
                        differences.append(
                            f"seeds {('1', '2', '8675309')[left_index]} and "
                            f"{('1', '2', '8675309')[right_index]} differ at "
                            f"{section}.{field}"
                        )

    assert outputs[0] == outputs[1] == outputs[2], "; ".join(differences)
