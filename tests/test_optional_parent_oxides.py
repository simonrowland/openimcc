"""Coverage for research packs that omit optional core parent oxides."""

from __future__ import annotations

import numpy as np
import pytest

from openimcc import (
    ImccComponentOutsideDomainError,
    ImccDatapack,
    evaluate,
    label_research_datapack,
    load_datapack,
)


@pytest.fixture
def alkali_free_pack() -> ImccDatapack:
    """Copy the shipped D066 pack without its Na/K parents or dependent rows."""
    source = load_datapack(
        "src/openimcc/data/packs/imcc-sf04-d066-v5.json"
    ).kernel_datapack
    removed_parents = {"Na2O", "K2O"}
    parent_indices = tuple(
        index
        for index, name in enumerate(source.parent_oxides)
        if name not in removed_parents
    )
    removed_indices = tuple(
        index
        for index, name in enumerate(source.parent_oxides)
        if name in removed_parents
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
        version=f"{source.version}-alkali-free-test",
        parent_oxides=tuple(source.parent_oxides[index] for index in parent_indices),
    )
    species = (*copied.parent_oxides, *copied.reactions)
    return label_research_datapack(
        copied,
        model_id="IMCC-SF04-RESEARCH-ALKALI-FREE",
        coverage={name: "research-fixture" for name in species},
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
            {"Na2O": 0.1, "SiO2": 0.9},
            1800.0,
            alkali_free_pack,
            allow_extrapolation=True,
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
