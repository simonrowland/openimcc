"""Suite-wide test isolation."""

from __future__ import annotations

import builtins
import os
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


@pytest.fixture(autouse=True)
def require_trace_tolerance(monkeypatch: pytest.MonkeyPatch) -> None:
    """Keep pytest's default absolute tolerance from masking trace errors."""
    original = pytest.approx

    def checked(expected, rel=None, abs=None, nan_ok=False):
        if abs is None:
            values = expected.values() if isinstance(expected, dict) else expected
            if isinstance(values, np.ndarray):
                values = values.flat
            elif isinstance(values, Number):
                values = (values,)
            if any(isinstance(x, Number) and 0 < builtins.abs(x) < 1e-9 for x in values):
                pytest.fail("Specify abs explicitly for trace values in pytest.approx")
        return original(expected, rel=rel, abs=abs, nan_ok=nan_ok)

    monkeypatch.setattr(pytest, "approx", checked)
