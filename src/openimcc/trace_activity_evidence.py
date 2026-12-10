"""Load and validate portable trace-activity evidence."""

from __future__ import annotations

from importlib.resources import files
import json
import math
from numbers import Real
from typing import Any

from openimcc.trace_components import trace_component_rule


_SCHEMA = "openimcc.trace-activity-evidence.v1"
_REQUIRED_FIELDS = {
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


def _finite_number(value: Any) -> bool:
    return isinstance(value, Real) and not isinstance(value, bool) and math.isfinite(value)


def _validate_value(value: Any, field: str, record: dict[str, Any]) -> None:
    if _finite_number(value):
        return
    if (
        isinstance(value, list)
        and len(value) == 2
        and all(_finite_number(bound) for bound in value)
        and value[0] <= value[1]
    ):
        return
    if value is None and (
        isinstance(record.get(f"{field}_reason"), str)
        or (field == "value" and isinstance(record.get("coefficients"), dict))
    ):
        return
    raise ValueError(f"{record.get('evidence_id')}: {field} must be a finite number, interval, or explained null")


def validate_trace_activity_evidence(document: Any) -> None:
    """Raise ``ValueError`` if a trace-evidence document is malformed."""
    if not isinstance(document, dict) or document.get("schema") != _SCHEMA:
        raise ValueError(f"expected {_SCHEMA} document")
    records = document.get("evidence")
    if not isinstance(records, list) or not records:
        raise ValueError("evidence must be a non-empty list")

    ids: set[str] = set()
    for index, record in enumerate(records):
        if not isinstance(record, dict):
            raise ValueError(f"evidence[{index}] must be an object")
        missing = _REQUIRED_FIELDS - record.keys()
        if missing:
            raise ValueError(f"evidence[{index}] missing fields: {sorted(missing)}")

        evidence_id = record["evidence_id"]
        if not isinstance(evidence_id, str) or not evidence_id:
            raise ValueError(f"evidence[{index}].evidence_id must be non-empty")
        if evidence_id in ids:
            raise ValueError(f"duplicate evidence_id: {evidence_id}")
        ids.add(evidence_id)

        component = record["component"]
        if not isinstance(component, str) or trace_component_rule(component) is None:
            raise ValueError(f"{evidence_id}: component is not a registered trace key")
        quantity = record["quantity"]
        if quantity != "gamma_infinity":
            raise ValueError(f"{evidence_id}: unsupported quantity {quantity!r}")
        if not isinstance(record["unit"], str) or not record["unit"]:
            raise ValueError(f"{evidence_id}: unit must be non-empty")
        if not isinstance(record["species_basis"], str) or not record["species_basis"]:
            raise ValueError(f"{evidence_id}: species_basis must be non-empty")

        composition = record["composition"]
        if not isinstance(composition, dict) or composition.get("basis") not in {"mol", "wt_pct"}:
            raise ValueError(f"{evidence_id}: composition needs a mol or wt_pct basis")
        oxide_composition = composition.get("oxide_composition")
        if oxide_composition is None:
            if not isinstance(composition.get("reason"), str) or not composition["reason"]:
                raise ValueError(f"{evidence_id}: missing composition needs a reason")
        elif not isinstance(oxide_composition, dict) or not oxide_composition:
            raise ValueError(f"{evidence_id}: oxide_composition must be a non-empty object or null")

        _validate_value(record["value"], "value", record)
        if record["temperature_K"] is not None and not _finite_number(record["temperature_K"]):
            raise ValueError(f"{evidence_id}: temperature_K must be finite or null")
        fugacity = record["fO2"]
        if not isinstance(fugacity, dict) or not {"value", "unit", "buffer_or_reference"} <= fugacity.keys():
            raise ValueError(f"{evidence_id}: fO2 needs value, unit, and buffer_or_reference")
        if fugacity["value"] is not None and not _finite_number(fugacity["value"]):
            raise ValueError(f"{evidence_id}: fO2 value must be finite or null")
        if record["valence"] is not None and (
            not isinstance(record["valence"], int) or isinstance(record["valence"], bool)
        ):
            raise ValueError(f"{evidence_id}: valence must be an integer or null")

        reference_state = record["reference_state"]
        if not isinstance(reference_state, dict) or not isinstance(reference_state.get("standard"), str):
            raise ValueError(f"{evidence_id}: reference_state needs a standard")
        if "pressure" not in reference_state:
            raise ValueError(f"{evidence_id}: reference_state needs pressure information")
        uncertainty = record["uncertainty"]
        if not isinstance(uncertainty, dict) or "value" not in uncertainty:
            raise ValueError(f"{evidence_id}: uncertainty needs a value")
        if uncertainty["value"] is None and not isinstance(uncertainty.get("reason"), str):
            raise ValueError(f"{evidence_id}: null uncertainty needs a reason")
        if uncertainty["value"] is not None:
            _validate_value(uncertainty["value"], "uncertainty_value", {**record, "uncertainty_value_reason": uncertainty.get("reason")})

        if record["evidence_class"] not in {"measured", "model_derived"}:
            raise ValueError(f"{evidence_id}: invalid evidence_class")
        citation = record["citation"]
        if not isinstance(citation, dict) or not isinstance(citation.get("source"), str) or not isinstance(citation.get("locator"), str):
            raise ValueError(f"{evidence_id}: citation needs source and locator")
        if citation.get("doi") is None and not isinstance(citation.get("doi_reason"), str):
            raise ValueError(f"{evidence_id}: citation without a DOI needs a reason")
        if citation.get("doi") is not None and not isinstance(citation.get("doi"), str):
            raise ValueError(f"{evidence_id}: DOI must be a string or null")

        if record["evidence_class"] == "model_derived" and not isinstance(record.get("domain"), dict):
            raise ValueError(f"{evidence_id}: model-derived evidence needs a domain")
        derived_from = record.get("derived_from", [])
        if not isinstance(derived_from, list) or any(not isinstance(item, str) for item in derived_from):
            raise ValueError(f"{evidence_id}: derived_from must be a list of evidence ids")

    for record in records:
        for source_id in record.get("derived_from", []):
            if source_id not in ids:
                raise ValueError(f"{record['evidence_id']}: unknown derived_from id {source_id}")


def load_trace_activity_evidence() -> dict[str, Any]:
    """Return the packaged trace evidence after validating its schema."""
    resource = files("openimcc").joinpath("data/trace_activity_evidence.json")
    document = json.loads(resource.read_text(encoding="utf-8"))
    validate_trace_activity_evidence(document)
    return document
