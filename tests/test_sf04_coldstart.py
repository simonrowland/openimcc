"""Public SF04 cold starts for strongly depleted trace-parent melts."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from openimcc import ImccInvalidWarmStartError, evaluate, load_datapack
from openimcc.kernel import ImccNonconvergenceError, ImccRefusal
from openimcc import model


CASES = (
    # Expected silica activities are pinned to the D066 v4 default; the
    # continuation behavior remains the same across these depleted cases.
    (
        {
            "SiO2": 0.011138886562497141,
            "MgO": 2288.8042997487846,
            "FeO": 87.38220230346212,
            "CaO": 2014.8644234379233,
            "Al2O3": 1360.0091131723866,
            "TiO2": 192.82496476933426,
            "Na2O": 5.3731722769972105e-09,
            "K2O": 8.844980280923895,
        },
        2445.65,
        3.4974271192541507e-09,
    ),
    (
        {
            "SiO2": 196.99908214824137,
            "MgO": 2291.7546219084725,
            "FeO": 175.85697827570334,
            "CaO": 2014.8648153917845,
            "Al2O3": 1360.008634090145,
            "TiO2": 192.88986671222364,
            "Na2O": 5.3662996336774405e-09,
            "K2O": 8.96629272065383,
        },
        2400.65,
        6.786596702235709e-05,
    ),
    (
        {
            "SiO2": 196.99908214823887,
            "MgO": 2291.754621908471,
            "FeO": 175.8569782757039,
            "CaO": 2014.8648153917845,
            "Al2O3": 1360.008634090145,
            "TiO2": 192.88986671222364,
            "Na2O": 5.366760660756533e-09,
            "K2O": 8.966292720650552,
        },
        2400.65,
        6.786596702235624e-05,
    ),
)


def _cai_mole_vector(ti_fraction: float) -> np.ndarray:
    oxides = (
        "SiO2", "MgO", "FeO", "CaO", "Al2O3", "TiO2", "Na2O", "K2O"
    )
    weight = {
        "SiO2": 29.1,
        "MgO": 10.2,
        "FeO": 0.6,
        "CaO": 28.8,
        "Al2O3": 29.6,
        "TiO2": 1.3,
        "Na2O": 0.18,
        "K2O": 0.1,
    }
    mole = {
        name: weight[name] / model._OXIDE_MOLAR_MASS_G_MOL[name]
        for name in oxides
    }
    vector = np.asarray([mole[name] for name in oxides])
    vector /= vector.sum()
    ti_index = oxides.index("TiO2")
    total_other = float(vector.sum() - vector[ti_index])
    vector[ti_index] = ti_fraction
    for name in oxides:
        if name != "TiO2":
            vector[oxides.index(name)] *= (1.0 - ti_fraction) / total_other
    return vector


@pytest.mark.parametrize(
    ("composition", "temperature", "expected_silica_activity"), CASES
)
def test_depleted_melt_cold_start_converges(
    composition: dict[str, float],
    temperature: float,
    expected_silica_activity: float,
) -> None:
    result = evaluate(composition, temperature)

    solver_path = result.convergence.solver_path
    assert solver_path in {
        "direct",
        "direct-newton-polish",
        "continuation",
        "composition-continuation",
        "temperature-continuation",
        "relative-log-x",
    }
    if solver_path in {"direct", "direct-newton-polish"}:
        assert result.convergence.continuation_stages == 0
    elif solver_path != "relative-log-x":
        assert result.convergence.continuation_stages > 0
    assert result.convergence.residual_inf <= 1.0e-12
    assert math.isclose(
        result.parent_activity[result.parent_oxides.index("SiO2")],
        expected_silica_activity,
        rel_tol=2.0e-12,
    )


def test_lunar_trace_state_converges_with_corrected_default_pack() -> None:
    composition = {
        "SiO2": 1489.5026789257954,
        "MgO": 2292.1310472268683,
        "FeO": 0.044418319238703666,
        "CaO": 2014.8649752615986,
        "Al2O3": 1360.0091164074408,
        "TiO2": 192.89908941162028,
        "Na2O": 1.9086093358233833e-07,
        "K2O": 8.337651502659869,
    }

    result = evaluate(
        composition,
        2385.65,
        basis_type="mol",
        enable_sp_extension=False,
        allow_extrapolation=False,
        allow_out_of_envelope=False,
    )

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
    # The D066 v4 default changes this composition's silica activity.
    assert result.parent_activity[result.parent_oxides.index("SiO2")] == pytest.approx(
        0.005834462351477136, rel=2.0e-5
    )


def test_evaluate_accepts_a_validated_warm_start() -> None:
    composition, temperature, _expected = CASES[0]
    cold = evaluate(composition, temperature)
    active = [name for name in cold.parent_oxides if composition.get(name, 0.0) > 0.0]
    y_init = [
        math.log(cold.parent_x_star[cold.parent_oxides.index(name)])
        for name in active
    ]

    warm = evaluate(composition, temperature + 1.0, y_init=y_init)

    assert warm.convergence.residual_inf <= 1.0e-12
    assert all(math.isfinite(value) for value in warm.parent_activity)

    invalid_seeds = (
        [0.0],
        [float("nan")] * len(y_init),
        [-201.0] * len(y_init),
        [101.0] * len(y_init),
        "not-a-vector",
        [[0.0], [0.0, 1.0]],
    )
    for seed in invalid_seeds:
        with pytest.raises(ImccInvalidWarmStartError, match="y_init"):
            evaluate(composition, temperature, y_init=seed)
    assert issubclass(ImccInvalidWarmStartError, ImccRefusal)


def test_non_silica_trace_parent_uses_corrected_direct_root() -> None:
    composition = {
        "SiO2": 197.0,
        "MgO": 1.0e-12
        * (197.0 + 175.85 + 2014.86 + 1360.0 + 192.88 + 5.3 + 8.96),
        "FeO": 175.85,
        "CaO": 2014.86,
        "Al2O3": 1360.0,
        "TiO2": 192.88,
        "Na2O": 5.3,
        "K2O": 8.96,
    }

    result = evaluate(
        composition,
        2400.65,
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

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
    assert result.parent_x[result.parent_oxides.index("MgO")] < 1.0e-10


def test_association_root_converges_above_floor_feo_trace(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    oxides = (
        "SiO2", "MgO", "FeO", "CaO", "Al2O3", "TiO2", "Na2O", "K2O"
    )
    feo_fraction = 1.2e-3
    composition = {
        oxide: (feo_fraction if oxide == "FeO" else (1.0 - feo_fraction) / 7.0)
        for oxide in oxides
    }

    calls: list[np.ndarray] = []
    solve = model._solve_imcc_sf04_with_seed

    def record(parent_mol: np.ndarray, *args: object, **kwargs: object) -> object:
        calls.append(parent_mol.copy())
        return solve(parent_mol, *args, **kwargs)

    monkeypatch.setattr(model, "_solve_imcc_sf04_with_seed", record)
    result = evaluate(
        composition,
        2288.0,
        basis_type="mol",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

    # Numerical library versions may solve this trace directly or through
    # kernel or model recovery; every returned path must certify the same result.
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
    if solver_path in {"direct", "continuation"}:
        assert len(calls) == 1
    else:
        assert len(calls) > 1
    assert np.array_equal(calls[0], calls[-1])
    assert result.parent_mol[oxides.index("FeO")] / result.basis == pytest.approx(
        feo_fraction
    )


def test_composition_continuation_recovers_depleted_cai_tio2(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    vector = _cai_mole_vector(1.0e-5)
    calls: list[np.ndarray] = []
    solve = model._solve_imcc_sf04_with_seed

    def record(parent_mol: np.ndarray, *args: object, **kwargs: object) -> object:
        calls.append(parent_mol.copy())
        return solve(parent_mol, *args, **kwargs)

    monkeypatch.setattr(model, "_solve_imcc_sf04_with_seed", record)
    result = evaluate(
        vector,
        1710.0,
        basis_type="mol",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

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
    assert np.array_equal(calls[-1], vector)
    assert result.parent_mol[5] / result.basis == pytest.approx(1.0e-5)


def test_composition_continuation_recovers_cai_trace_with_corrected_pack(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    vector = _cai_mole_vector(1.414213562373095e-7)
    calls: list[np.ndarray] = []
    solve = model._solve_imcc_sf04_with_seed

    def record(parent_mol: np.ndarray, *args: object, **kwargs: object) -> object:
        calls.append(parent_mol.copy())
        return solve(parent_mol, *args, **kwargs)

    monkeypatch.setattr(model, "_solve_imcc_sf04_with_seed", record)
    result = evaluate(
        vector,
        1710.0,
        basis_type="mol",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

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
    assert np.array_equal(calls[-1], vector)
    assert result.parent_mol[5] / result.basis == pytest.approx(vector[5], rel=1e-6, abs=0)


def test_depleted_feo_trace_root_is_polished_to_inventory_tolerance() -> None:
    composition = {name: 1.0 / 8.0 for name in (
        "SiO2", "MgO", "FeO", "CaO", "Al2O3", "TiO2", "Na2O", "K2O"
    )}
    composition["FeO"] = 1.0e-12
    remaining = (1.0 - 1.0e-12) / 7.0
    for name in composition:
        if name != "FeO":
            composition[name] = remaining

    result = evaluate(
        composition,
        1710.0,
        basis_type="mol",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

    solver_path = result.convergence.solver_path
    assert solver_path in {
        "direct",
        "direct-newton-polish",
        "continuation",
        "composition-continuation",
        "temperature-continuation",
        "relative-log-x",
    }
    if solver_path in {"direct", "direct-newton-polish"}:
        assert result.convergence.continuation_stages == 0
    elif solver_path != "relative-log-x":
        assert result.convergence.continuation_stages > 0
    assert result.convergence.residual_inf <= 1.0e-12
    assert result.parent_activity[result.parent_oxides.index("FeO")] == pytest.approx(
        1.58214085064706e-12, rel=2.0e-5, abs=0
    )


def test_trace_anchor_recovers_depleted_feo_at_2288k() -> None:
    feo_fraction = float(np.geomspace(2.0e-2, 1.0e-12, 9)[7])
    composition = {
        name: (
            feo_fraction
            if name == "FeO"
            else (1.0 - feo_fraction) / 7.0
        )
        for name in ("SiO2", "MgO", "FeO", "CaO", "Al2O3", "TiO2", "Na2O", "K2O")
    }

    result = evaluate(
        composition,
        2288.0,
        basis_type="mol",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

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
    assert result.parent_mol[result.parent_oxides.index("FeO")] / result.basis == pytest.approx(
        feo_fraction, rel=2.0e-5, abs=0
    )


def test_failed_composition_continuation_preserves_original_diagnostics(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls = 0
    failures = []

    def refuse(*_args: object, **_kwargs: object) -> None:
        nonlocal calls
        calls += 1
        diagnostics = {
            "attempt": calls,
            "iterations": 17,
            "residual_inf": calls / 10.0,
            "residual_l2": 0.4,
            "final_y": [0.0] * 8,
            "solver_path": "failed",
            "continuation_stages": 2,
            "scipy_message": "fixture failure",
        }
        error = ImccNonconvergenceError(f"fixture refuses at {calls}", diagnostics)
        failures.append(error)
        raise error

    monkeypatch.setattr(model, "_solve_imcc_sf04_with_seed", refuse)
    composition, temperature, _expected = CASES[0]
    with pytest.raises(ImccNonconvergenceError, match="fixture refuses at 1") as caught:
        evaluate(composition, temperature)

    assert calls == 15
    assert caught.value is failures[0]
    recovery_attempts = caught.value.diagnostics["recovery_attempts"]
    assert len(recovery_attempts) == calls - 1
    assert [item["diagnostics"]["attempt"] for item in recovery_attempts] == list(
        range(2, calls + 1)
    )
    assert all("final_y" not in item["diagnostics"] for item in recovery_attempts)
    routes = {item["route"] for item in recovery_attempts}
    assert routes == {"trace", "silica", "relative_log_x"}
    assert all(item["stage"] for item in recovery_attempts)


@pytest.mark.parametrize(
    ("composition", "trace_name", "trace_fraction", "expected_solver_path"),
    (
        (_cai_mole_vector(1.0e-10), "TiO2", 1.0e-10, "composition-continuation"),
        (_cai_mole_vector(1.0e-12), "TiO2", 1.0e-12, "composition-continuation"),
        (
            np.full(8, 1.0 / 8.0),
            "FeO",
            1.0e-12,
            "direct-newton-polish",
        ),
    ),
)
def test_low_temperature_depletions_keep_certified_roots(
    composition: np.ndarray,
    trace_name: str,
    trace_fraction: float,
    expected_solver_path: str,
) -> None:
    if trace_name == "FeO":
        composition = composition.copy()
        composition[2] = trace_fraction
        composition[np.arange(8) != 2] *= (1.0 - trace_fraction) / (
            7.0 / 8.0
        )

    result = evaluate(
        composition,
        1500.0,
        basis_type="mol",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

    if trace_name == "FeO":
        assert result.convergence.solver_path == expected_solver_path
        assert result.convergence.continuation_stages == 0
    else:
        assert result.convergence.solver_path == expected_solver_path
        assert result.convergence.continuation_stages > 1
    assert result.convergence.residual_inf <= 1.0e-12
    assert np.array_equal(result.parent_mol, composition)
    trace_amount = result.parent_mol[result.parent_oxides.index(trace_name)]
    assert trace_amount / result.basis == pytest.approx(trace_fraction, rel=1e-6, abs=0)


def test_temperature_continuation_refusal_call_count_is_bounded(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls = 0
    calls_by_temperature: dict[float, int] = {}
    composition = _cai_mole_vector(1.0e-12)
    diagnostics = {
        "iterations": 0,
        "residual_inf": 1.0,
        "residual_l2": 1.0,
        "final_y": [0.0] * 8,
        "solver_path": "failed",
        "continuation_stages": 0,
        "scipy_message": "fixture failure",
    }
    warm_result = evaluate(
        composition,
        1710.0,
        basis_type="mol",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

    def refuse(*args: object, **_kwargs: object) -> object:
        nonlocal calls
        calls += 1
        temperature = float(args[1])
        calls_by_temperature[temperature] = (
            calls_by_temperature.get(temperature, 0) + 1
        )
        if temperature == 1710.0 and calls_by_temperature[temperature] == 14:
            # The final silica stage at the warm temperature returns its
            # independently computed root, allowing the target solve to run.
            return (
                warm_result,
                np.log(warm_result.parent_x_star[composition > 0.0]),
            )
        raise ImccNonconvergenceError("fixture refuses", diagnostics)

    monkeypatch.setattr(model, "_solve_imcc_sf04_with_seed", refuse)
    with pytest.raises(ImccNonconvergenceError) as caught:
        evaluate(
            composition,
            1500.0,
            basis_type="mol",
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )

    # Both temperatures execute direct solve + seven trace stages + six
    # silica stages; the final warm-started target solve makes call 29, and
    # the relative log-x retry at the target makes call 30. This exact bound
    # fails if the last-resort stage is removed.
    assert calls == 30
    assert calls_by_temperature == {1500.0: 16, 1710.0: 14}
    assert {
        key: value for key, value in caught.value.diagnostics.items()
        if key != "recovery_attempts"
    } == diagnostics
    assert caught.value.diagnostics["recovery_attempts"]


@pytest.mark.parametrize(
    "pack_file",
    ("imcc-sf04-d066-ext-v1.json", "imcc-sf04-ext-v4.json"),
)
def test_extension_temperature_refusal_preserves_original_diagnostics(
    pack_file: str,
) -> None:
    pack = load_datapack(
        Path(__file__).parents[1]
        / "src"
        / "openimcc"
        / "data"
        / "packs"
        / pack_file
    )
    core_names = (
        "SiO2", "MgO", "FeO", "CaO", "Al2O3", "TiO2", "Na2O", "K2O"
    )
    core_vector = _cai_mole_vector(1.0e-12)
    composition = np.array(
        [
            core_vector[core_names.index(name)] if name in core_names else 0.0
            for name in pack.parent_oxides
        ]
    )
    options = {
        "pack": pack,
        "basis_type": "mol",
        "enable_sp_extension": True,
        "allow_extrapolation": True,
        "allow_out_of_envelope": True,
    }

    with pytest.raises(ImccNonconvergenceError) as original:
        model.solve_imcc_sf04(
            composition,
            1500.0,
            pack.kernel_datapack,
            basis=float(composition.sum()),
            allow_extrapolation=True,
            max_iter=1,
        )
    with pytest.raises(ImccNonconvergenceError) as caught:
        evaluate(composition, 1500.0, max_iter=1, **options)

    assert {
        key: value for key, value in caught.value.diagnostics.items()
        if key != "recovery_attempts"
    } == original.value.diagnostics
    assert caught.value.diagnostics["recovery_attempts"]


@pytest.mark.parametrize(
    "pack_file",
    ("imcc-sf04-d066-ext-v1.json", "imcc-sf04-ext-v4.json"),
)
def test_extension_temperature_max_iter_zero_preserves_did_not_run(
    pack_file: str,
) -> None:
    pack = load_datapack(
        Path(__file__).parents[1]
        / "src"
        / "openimcc"
        / "data"
        / "packs"
        / pack_file
    )
    composition = np.full(len(pack.parent_oxides), 1.0 / 8.0)
    composition[8:] = 0.0
    options = {
        "pack": pack,
        "basis_type": "mol",
        "enable_sp_extension": True,
        "allow_extrapolation": True,
        "allow_out_of_envelope": True,
        "max_iter": 0,
    }

    with pytest.raises(ImccNonconvergenceError) as original:
        model.solve_imcc_sf04(
            composition,
            1500.0,
            pack.kernel_datapack,
            basis=float(composition.sum()),
            allow_extrapolation=True,
            max_iter=0,
        )
    with pytest.raises(ImccNonconvergenceError, match="did not run") as caught:
        evaluate(composition, 1500.0, **options)

    assert {
        key: value for key, value in caught.value.diagnostics.items()
        if key != "recovery_attempts"
    } == original.value.diagnostics


def test_none_warm_start_is_bit_identical_to_omitted_default() -> None:
    composition = {
        "SiO2": 51.85068,
        "MgO": 4.78527,
        "FeO": 13.77307,
        "CaO": 9.02862,
        "Al2O3": 14.80572,
        "TiO2": 1.73824,
        "Na2O": 3.23108,
        "K2O": 0.78732,
    }
    omitted = evaluate(composition, 1800.0)
    explicit = evaluate(composition, 1800.0, y_init=None)

    for name in (
        "parent_mol",
        "parent_x",
        "parent_x_star",
        "parent_activity",
        "parent_gamma",
        "complex_x",
        "species_x",
    ):
        assert getattr(omitted, name).tobytes() == getattr(explicit, name).tobytes()
    assert omitted.temperature_K.hex() == explicit.temperature_K.hex()
    assert omitted.basis.hex() == explicit.basis.hex()
    assert omitted.D.hex() == explicit.D.hex()
    assert omitted.parent_oxides == explicit.parent_oxides
    assert omitted.species_names == explicit.species_names
    assert omitted.convergence == explicit.convergence
    assert omitted.labels == explicit.labels
    assert omitted.extrapolated == explicit.extrapolated


def test_staged_recovery_keeps_trace_oxide_moles(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # A cold-solve failure with a dilute major parent runs the staged
    # composition recovery. That loop once rebound the name holding the
    # trace-oxide mole mapping to a numpy scalar, so a later trace-activity
    # step raised TypeError instead of returning a result.
    composition = {
        "SiO2": 0.48, "MgO": 0.12, "FeO": 0.16, "CaO": 0.12,
        "Al2O3": 0.10, "TiO2": 2.0e-5, "Na2O": 0.005, "K2O": 0.001,
        "Cr2O3": 0.002,
    }
    solve = model._solve_imcc_sf04_with_seed
    calls = {"n": 0}

    def fail_cold_once(parent_mol: np.ndarray, *args: object, **kwargs: object) -> object:
        calls["n"] += 1
        if calls["n"] == 1:
            raise ImccNonconvergenceError("forced cold-start failure", {})
        return solve(parent_mol, *args, **kwargs)

    monkeypatch.setattr(model, "_solve_imcc_sf04_with_seed", fail_cold_once)
    result = evaluate(
        composition,
        2328.15,
        basis_type="mol",
        allow_extrapolation=True,
        allow_out_of_envelope=True,
    )

    assert calls["n"] > 1
    assert result.convergence.residual_inf <= 1.0e-12
