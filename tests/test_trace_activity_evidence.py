import pytest

from openimcc.trace_activity_evidence import (
    load_trace_activity_evidence,
    validate_trace_activity_evidence,
)


def test_trace_activity_evidence_rows_validate_and_derived_ids_exist() -> None:
    document = load_trace_activity_evidence()
    validate_trace_activity_evidence(document)

    ids = {record["evidence_id"] for record in document["evidence"]}
    assert len(ids) == len(document["evidence"])
    for record in document["evidence"]:
        assert set(record) >= {
            "evidence_id",
            "component",
            "quantity",
            "value",
            "unit",
            "species_basis",
            "composition",
            "temperature_K",
            "fO2",
            "valence",
            "reference_state",
            "uncertainty",
            "evidence_class",
            "citation",
        }
        assert all(source_id in ids for source_id in record.get("derived_from", []))


@pytest.mark.parametrize("quantity", ["activity", "partition_co"])
def test_trace_activity_evidence_rejects_unused_quantities(quantity: str) -> None:
    document = load_trace_activity_evidence()
    document["evidence"][0]["quantity"] = quantity

    with pytest.raises(ValueError, match="unsupported quantity"):
        validate_trace_activity_evidence(document)


def test_trace_activity_evidence_requires_and_checks_the_chromium_valence_split() -> None:
    document = load_trace_activity_evidence()
    row = next(
        record
        for record in document["evidence"]
        if record["evidence_id"] == "pretorius-muan-1992:ccrs5-high-fo2"
    )
    composition = row["composition"]

    # The old 3–54× records had total Cr2O3 equivalent plus only the CrO1.5 value.
    legacy_composition = dict(composition)
    legacy_composition.pop("reported_mole_fraction_CrO")
    row["composition"] = legacy_composition
    with pytest.raises(ValueError, match="needs both CrO and CrO1.5 fractions"):
        validate_trace_activity_evidence(document)

    row["composition"] = composition
    composition["reported_mole_fraction_CrO"] *= 1.5
    with pytest.raises(ValueError, match="composition-derived total Cr mole fraction"):
        validate_trace_activity_evidence(document)


def test_trace_activity_evidence_uses_ccrs12_corrected_fraction_and_keeps_printed_value() -> None:
    document = load_trace_activity_evidence()
    row = next(
        record
        for record in document["evidence"]
        if record["evidence_id"] == "pretorius-muan-1992:ccrs12-high-fo2"
    )
    composition = row["composition"]
    assert row["evidence_class"] == "measured"
    assert composition["reported_mole_fraction_CrO1.5"] == 0.0005
    assert composition["corrected_mole_fraction_CrO1.5"] == 0.0049
    assert "0.054/11.08 = 0.00487" in composition["correction_basis"]

    corrected = composition.pop("corrected_mole_fraction_CrO1.5")
    composition.pop("correction_basis")
    with pytest.raises(ValueError, match="composition-derived total Cr mole fraction"):
        validate_trace_activity_evidence(document)

    composition["corrected_mole_fraction_CrO1.5"] = corrected
    composition["correction_basis"] = "0.054/11.08 = 0.00487"
    validate_trace_activity_evidence(document)


def test_trace_activity_evidence_requires_row_specific_rounding_exception() -> None:
    document = load_trace_activity_evidence()
    row = next(
        record
        for record in document["evidence"]
        if record["evidence_id"] == "pretorius-muan-1992:cacrs-07:logfo2-neg11.50"
    )
    composition = row["composition"]
    allowance = composition.pop("cr_mole_fraction_absolute_allowance")
    assert "2.04% difference" in row["source_consistency_note"]
    with pytest.raises(ValueError, match="composition-derived total Cr mole fraction"):
        validate_trace_activity_evidence(document)

    composition["cr_mole_fraction_absolute_allowance"] = allowance
    validate_trace_activity_evidence(document)
