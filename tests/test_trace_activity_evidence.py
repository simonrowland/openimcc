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
