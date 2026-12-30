"""Regression tests for suite-wide approximate-comparison guards."""

import inspect
from decimal import Decimal
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from pytest import approx as imported_approx


try:
    pytest.approx(1e-8)
except pytest.fail.Exception:
    _IMPORT_TIME_GUARD_RAN = True
else:
    _IMPORT_TIME_GUARD_RAN = False


def test_pytest_approx_uses_exact_relative_threshold():
    with pytest.raises(pytest.fail.Exception, match="Specify abs explicitly"):
        pytest.approx(1e-8)

    assert 1e-6 == pytest.approx(1e-6)
    assert 1.0 == pytest.approx(1.0)


def test_pytest_approx_handles_decimal():
    assert Decimal("1") == pytest.approx(Decimal("1"))
    with pytest.raises(pytest.fail.Exception, match="Specify abs explicitly"):
        pytest.approx(Decimal("1e-8"))


def test_pytest_approx_accepts_explicit_abs():
    assert 1e-8 == pytest.approx(1e-8, abs=0)


@pytest.mark.parametrize(
    "expected",
    [
        [1.0, [1e-8]],
        (1.0, (1e-8,)),
        {"outer": {"inner": 1e-8}},
        np.array([1.0, 1e-8]),
    ],
    ids=["nested-list", "nested-tuple", "nested-dict", "array"],
)
def test_pytest_approx_walks_nested_expected_values(expected):
    with pytest.raises(pytest.fail.Exception, match="Specify abs explicitly"):
        pytest.approx(expected)


def test_import_bound_and_import_time_approx_are_guarded():
    assert _IMPORT_TIME_GUARD_RAN
    with pytest.raises(pytest.fail.Exception, match="Specify abs explicitly"):
        imported_approx(1e-8)


def test_pytest_approx_materializes_generators_before_comparison():
    expected = (value for value in (1.0, 2.0))
    assert [1.0, 2.0] == pytest.approx(expected)
    assert list(expected) == []


def test_numpy_close_guards_missing_atol_and_accepts_explicit_atol(monkeypatch):
    with pytest.raises(pytest.fail.Exception, match="Specify atol explicitly"):
        np.isclose(1e-12, 0.0)
    with pytest.raises(pytest.fail.Exception, match="Specify atol explicitly"):
        np.allclose([1e-4], [1e-4])

    assert np.isclose(1e-12, 1e-12, atol=0)
    assert np.allclose([1e-4], [1e-4], atol=0)
    assert np.isclose(1.0, 1.0)
    assert np.allclose([1.0], [1.0])

    package_caller = SimpleNamespace(
        f_code=SimpleNamespace(
            co_filename=str(
                Path(__file__).resolve().parents[1] / "src/openimcc/model.py"
            )
        )
    )
    with monkeypatch.context() as patch:
        patch.setattr(
            inspect,
            "currentframe",
            lambda: SimpleNamespace(f_back=package_caller),
        )
        package_comparison = np.isclose(1e-12, 0.0)
    assert package_comparison
