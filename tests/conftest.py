"""Suite-wide test isolation."""

from __future__ import annotations

import builtins
import inspect
import os
from collections.abc import Iterator
from numbers import Number
from pathlib import Path

import numpy as np
import pytest

# OPENIMCC_VAPOROCK_ROOT redirects load_gas_datapack()'s defaults to an external
# checkout's tables. Left set, every test of the packaged tables -- including
# module-scoped fixtures, which load before any function-level fixture runs --
# would silently test those tables instead. So it is removed once, before any
# test module is imported, and its value is handed to the legacy comparisons
# under a test-only name. Tests that exercise the override set it themselves
# with monkeypatch.
LEGACY_ENV = "OPENIMCC_TEST_LEGACY_VAPOROCK_ROOT"


def pytest_configure(config: pytest.Config) -> None:
    selected = os.environ.pop("OPENIMCC_VAPOROCK_ROOT", None)
    if selected and LEGACY_ENV not in os.environ:
        os.environ[LEGACY_ENV] = selected

    tests_root = Path(__file__).resolve().parent

    def materialize(value):
        if isinstance(value, Iterator):
            return [materialize(item) for item in value]
        if isinstance(value, list):
            return [materialize(item) for item in value]
        if isinstance(value, tuple):
            return tuple(materialize(item) for item in value)
        if isinstance(value, dict):
            return {key: materialize(item) for key, item in value.items()}
        return value

    def values(value):
        if isinstance(value, np.ndarray):
            for item in value.flat:
                yield from values(item)
        elif isinstance(value, dict):
            for item in value.values():
                yield from values(item)
        elif isinstance(value, (list, tuple)):
            for item in value:
                yield from values(item)
        elif isinstance(value, Number):
            yield value

    def floor_exceeds_relative_allowance(expected, floor, relative, include_zero):
        return any(
            (include_zero or item != 0)
            and floor > float(relative) * float(builtins.abs(item))
            for item in values(expected)
        )

    original_approx = pytest.approx

    def checked_approx(expected, rel=None, abs=None, nan_ok=False):
        expected = materialize(expected)
        if abs is None and floor_exceeds_relative_allowance(
            expected, 1e-12, 1e-6 if rel is None else rel, include_zero=False
        ):
            pytest.fail("Specify abs explicitly for trace values in pytest.approx")
        return original_approx(expected, rel=rel, abs=abs, nan_ok=nan_ok)

    pytest.approx = checked_approx

    def wrap_numpy_close(original, name):
        def checked(*args, **kwargs):
            frame = inspect.currentframe().f_back
            try:
                caller = Path(frame.f_code.co_filename).resolve()
            finally:
                del frame
            try:
                caller.relative_to(tests_root)
            except ValueError:
                caller_is_test = False
            else:
                caller_is_test = True

            has_atol = "atol" in kwargs or len(args) > 3
            if caller_is_test and not has_atol:
                expected = args[1] if len(args) > 1 else kwargs.get("b")
                relative = kwargs.get(
                    "rtol", args[2] if len(args) > 2 else 1e-5
                )
                if floor_exceeds_relative_allowance(
                    expected, 1e-8, relative, include_zero=True
                ):
                    pytest.fail(
                        f"Specify atol explicitly for trace values in numpy.{name}"
                    )
            return original(*args, **kwargs)

        return checked

    np.isclose = wrap_numpy_close(np.isclose, "isclose")
    np.allclose = wrap_numpy_close(np.allclose, "allclose")


@pytest.fixture(params=[
    pytest.param(False, id="accuracy"),
    pytest.param(True, id="pins", marks=pytest.mark.bit_exact),
])
def check_fit_pins(request: pytest.FixtureRequest) -> bool:
    """Separate generated coefficient and residual pins from accuracy checks."""
    return request.param


@pytest.fixture(scope="session")
def packaged_gas_pack():
    """Load the packaged gas and condensate tables once for read-only tests."""
    from openimcc.gas import load_gas_datapack

    return load_gas_datapack()


@pytest.fixture(scope="session")
def legacy_packaged_gas_pack():
    """Load the immutable tables that preceded the versioned default."""
    from openimcc.gas import load_gas_datapack

    root = Path(__file__).resolve().parents[1]
    data = root / "src/openimcc/data/gas"
    return load_gas_datapack(
        gas_path=data / "gas-shomate.csv",
        oxide_path=data / "condensate.csv",
    )


@pytest.fixture(scope="session")
def sf04_gas_pack():
    """Load the preserved LAM parent rows with the shared JANAF gas table."""
    from openimcc.gas import load_gas_datapack

    root = Path(__file__).resolve().parents[1]
    data = root / "src/openimcc/data"
    return load_gas_datapack(
        gas_path=data / "gas/gas-shomate.csv",
        oxide_path=data / "packs/sf04-published/condensate.csv",
    )
