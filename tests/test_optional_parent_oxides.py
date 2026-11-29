"""Coverage for research packs that omit optional core parent oxides."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from openimcc import (
    ImccComponentOutsideDomainError,
    ImccDatapack,
    ImccNonconvergenceError,
    evaluate,
    evaluate_redox,
    label_research_datapack,
    load_datapack,
)
from openimcc.gas import evaluate_gas
from openimcc.profiles import load_profile
import openimcc.model as model


ROOT = Path(__file__).resolve().parents[1]
PACKS = ROOT / "src/openimcc/data/packs"


def _research_pack_without_parents(
    removed_parent_names: set[str], version_suffix: str,
) -> ImccDatapack:
    source = load_datapack(
        PACKS / "imcc-sf04-d066-v5.json"
    ).kernel_datapack
    parent_indices = tuple(
        index
        for index, name in enumerate(source.parent_oxides)
        if name not in removed_parent_names
    )
    removed_indices = tuple(
        index
        for index, name in enumerate(source.parent_oxides)
        if name in removed_parent_names
    )
    row_indices = tuple(
        index
        for index in range(len(source.reactions))
        if not np.any(source.nu[list(removed_indices), index] > 0.0)
    )
    copied = ImccDatapack(
        reactions=tuple(source.reactions[index] for index in row_indices),
        nu=source.nu[np.ix_(parent_indices, row_indices)],
        A=source.A[list(row_indices)],
        B=source.B[list(row_indices)],
        domains=tuple(source.domains[index] for index in row_indices),
        paper_domains=tuple(
            source.paper_domains[index] for index in row_indices
        ),
        version=f"{source.version}-{version_suffix}",
        parent_oxides=tuple(source.parent_oxides[index] for index in parent_indices),
    )
    species = (*copied.parent_oxides, *copied.reactions)
    return label_research_datapack(
        copied,
        model_id="IMCC-SF04-RESEARCH-OPTIONAL-PARENT",
        coverage={name: "research-fixture" for name in species},
    )


@pytest.fixture
def alkali_free_pack() -> ImccDatapack:
    """Copy the shipped D066 pack without its Na/K parents or dependent rows."""
    return _research_pack_without_parents(
        {"Na2O", "K2O"}, "alkali-free-test"
    )


def test_alkali_free_pack_evaluates_a_na_k_free_melt(
    alkali_free_pack: ImccDatapack,
) -> None:
    result = evaluate(
        {"MgO": 40.0, "SiO2": 60.0},
        1800.0,
        alkali_free_pack,
        allow_extrapolation=True,
    )

    assert "Na2O" not in result.parent_oxides
    assert "K2O" not in result.parent_oxides
    assert result.convergence.status == "converged"


def test_alkali_free_pack_refuses_a_missing_na_parent(
    alkali_free_pack: ImccDatapack,
) -> None:
    with pytest.raises(ImccComponentOutsideDomainError) as refusal:
        evaluate(
            {"Na2O": 1.0e-9, "SiO2": 1.0 - 1.0e-9},
            1800.0,
            alkali_free_pack,
            allow_extrapolation=True,
        )

    assert refusal.value.code == "imcc_component_outside_domain"


def test_small_nonalkali_parent_missing_from_pack_is_refused() -> None:
    pack = _research_pack_without_parents(
        {"Na2O", "K2O", "SiO2"}, "without-silica-test"
    )

    with pytest.raises(ImccComponentOutsideDomainError) as refusal:
        evaluate(
            {"MgO": 1.0, "CaO": 1.0, "SiO2": 1.0e-9},
            1800.0,
            pack,
            allow_extrapolation=True,
        )

    assert refusal.value.code == "imcc_component_outside_domain"


def test_siO2_recovery_is_skipped_when_pack_has_no_siO2(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    pack = _research_pack_without_parents({"SiO2"}, "without-silica-test")

    def refuse_solve(*args, **kwargs):
        raise ImccNonconvergenceError("forced recovery-path refusal", {})

    monkeypatch.setattr(model, "_solve_imcc_sf04_with_seed", refuse_solve)
    with pytest.raises(ImccNonconvergenceError, match="forced recovery-path refusal"):
        evaluate(
            {"MgO": 1.0, "CaO": 1.0},
            3500.0,
            pack,
            allow_extrapolation=True,
        )


def test_gas_composition_refuses_oxide_missing_from_selected_profile() -> None:
    pack = _research_pack_without_parents({"SiO2"}, "without-silica-test")
    profile = replace(load_profile("openimcc"), melt_pack=pack)

    with pytest.raises(ImccComponentOutsideDomainError) as refusal:
        evaluate_gas(
            {},
            2000.0,
            1.0e-10,
            profile=profile,
            composition_wt_pct={"SiO2": 100.0},
            gas_species=("O2",),
        )

    assert refusal.value.code == "imcc_component_outside_domain"


def test_redox_skips_zero_sr_missing_from_selected_redox_registry() -> None:
    melt_profile = load_profile("sr-candidate")
    result = evaluate_redox(
        {"Fe": 1.0, "Sr": 0.0},
        2200.0,
        "imposed",
        lambda_imposed=-4.0,
        melt_pack=melt_profile.melt_pack,
        redox_pack_path=PACKS / "openimcc-redox-v4.json",
    )

    assert "SrO" not in result.parent_activity
    assert result.parent_activity["FeO"] > 0.0


def test_redox_refuses_positive_element_missing_from_selected_registry() -> None:
    melt_profile = load_profile("sr-candidate")

    with pytest.raises(ImccComponentOutsideDomainError) as refusal:
        evaluate_redox(
            {"Fe": 1.0, "Sr": 1.0e-9},
            2200.0,
            "imposed",
            lambda_imposed=-4.0,
            melt_pack=melt_profile.melt_pack,
            redox_pack_path=PACKS / "openimcc-redox-v4.json",
        )

    assert refusal.value.code == "imcc_component_outside_domain"


def test_default_outputs_remain_pinned() -> None:
    result = evaluate(
        {"Na2O": 33.0, "SiO2": 67.0},
        1699.0,
        allow_extrapolation=True,
    )

    assert result.parent_activity[result.parent_oxides.index("SiO2")] == pytest.approx(
        0.2795921623351865, rel=1e-12, abs=0.0
    )
    assert result.parent_activity[result.parent_oxides.index("Na2O")] == pytest.approx(
        1.3724549799095924e-7, rel=1e-12, abs=0.0
    )
