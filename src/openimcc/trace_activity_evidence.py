"""Load and validate portable trace-activity evidence."""

from __future__ import annotations

from importlib.resources import files
from itertools import product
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
# Table II/III report each X term to 0.01 × 10^-2, so their summed absolute
# rounding allowance is 2 × 0.00005. Appendix oxide wt% values are rounded to
# 0.01 wt%; propagate ±0.005 wt% on each oxide through the Cr half-formula x.
_CR_MOLE_FRACTION_TERM_HALF_DIGIT = 0.00005
_OXIDE_WEIGHT_PERCENT_HALF_DIGIT = 0.005
_OXIDE_MOLAR_MASS_G_PER_MOL = {
    "SiO2": 60.0843,
    "Al2O3": 101.9613,
    "CaO": 56.0774,
    "Cr2O3": 151.9904,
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


def _cr_mole_fraction_from_oxide_amounts(
    evidence_id: str, oxide_amounts: dict[str, float], basis: str
) -> float:
    oxide_moles: dict[str, float] = {}
    for oxide, amount in oxide_amounts.items():
        if oxide not in _OXIDE_MOLAR_MASS_G_PER_MOL:
            raise ValueError(f"{evidence_id}: unsupported oxide for chromium mole-fraction check: {oxide}")
        if not _finite_number(amount) or amount < 0:
            raise ValueError(f"{evidence_id}: {oxide} composition must be a finite non-negative number")
        if basis == "wt_pct":
            oxide_moles[oxide] = amount / _OXIDE_MOLAR_MASS_G_PER_MOL[oxide]
        elif basis == "mol":
            oxide_moles[oxide] = float(amount)
        else:
            raise ValueError(f"{evidence_id}: chromium mole-fraction check needs wt_pct or mol composition")

    half_formula_moles = sum(
        moles * (2 if oxide in {"Al2O3", "Cr2O3"} else 1)
        for oxide, moles in oxide_moles.items()
    )
    if half_formula_moles <= 0:
        raise ValueError(f"{evidence_id}: oxide composition has no positive mole total")
    return 2 * oxide_moles["Cr2O3"] / half_formula_moles


def _validate_cr_mole_fraction_consistency(evidence_id: str, record: dict[str, Any]) -> None:
    composition = record["composition"]
    oxide_composition = composition.get("oxide_composition")
    reported_cr3 = composition.get("reported_mole_fraction_CrO1.5")
    corrected_cr3 = composition.get("corrected_mole_fraction_CrO1.5")
    reported_cr2 = composition.get("reported_mole_fraction_CrO")
    if reported_cr3 is None and corrected_cr3 is None and reported_cr2 is None:
        return
    if not isinstance(oxide_composition, dict) or "Cr2O3" not in oxide_composition:
        return
    if reported_cr3 is None or reported_cr2 is None:
        raise ValueError(
            f"{evidence_id}: total chromium composition with a reported mole fraction "
            "needs both CrO and CrO1.5 fractions to account for the valence split"
        )
    if not _finite_number(reported_cr3) or not _finite_number(reported_cr2):
        raise ValueError(f"{evidence_id}: reported chromium mole fractions must be finite numbers")
    if corrected_cr3 is not None and (
        not _finite_number(corrected_cr3)
        or not isinstance(composition.get("correction_basis"), str)
        or not composition["correction_basis"]
    ):
        raise ValueError(f"{evidence_id}: corrected CrO1.5 fraction needs a finite value and correction_basis")
    checked_cr3 = corrected_cr3 if corrected_cr3 is not None else reported_cr3
    if reported_cr3 < 0 or checked_cr3 < 0 or reported_cr2 < 0 or checked_cr3 + reported_cr2 > 1:
        raise ValueError(f"{evidence_id}: reported chromium mole fractions must sum to at most one")

    basis = composition.get("basis")
    # The source reports total Cr as Cr2O3 equivalent, then splits it between
    # CrO and CrO1.5. In the half-formula basis, Cr is 2*n(Cr2O3) and Al is
    # 2*n(Al2O3), so x(Cr) = 2*n(Cr2O3)/sum(n_i). Wt% divided by g/mol gives
    # moles; the resulting ratio is dimensionless and should equal x(CrO)+x(CrO1.5).
    composition_cr = _cr_mole_fraction_from_oxide_amounts(evidence_id, oxide_composition, basis)
    reported_cr = reported_cr2 + checked_cr3

    # Evaluate all corners of the ±0.005 wt% input box. With only the oxides
    # used here this gives the propagated worst-case change in composition x.
    rounding_tolerance = 2 * _CR_MOLE_FRACTION_TERM_HALF_DIGIT
    if basis == "wt_pct":
        oxide_names = tuple(oxide_composition)
        wt_rounding_changes = (
            abs(
                _cr_mole_fraction_from_oxide_amounts(
                    evidence_id,
                    {
                        oxide: amount + sign * _OXIDE_WEIGHT_PERCENT_HALF_DIGIT
                        for oxide, amount, sign in zip(oxide_names, oxide_composition.values(), signs)
                    },
                    basis,
                )
                - composition_cr
            )
            for signs in product((-1, 1), repeat=len(oxide_names))
        )
        rounding_tolerance += max(wt_rounding_changes)

    row_allowance = composition.get("cr_mole_fraction_absolute_allowance", 0.0)
    if not _finite_number(row_allowance) or row_allowance < 0:
        raise ValueError(f"{evidence_id}: Cr mole-fraction allowance must be finite and non-negative")
    source_note = record.get("source_consistency_note")
    if row_allowance and (not isinstance(source_note, str) or not source_note.strip()):
        raise ValueError(f"{evidence_id}: source-specific Cr allowance needs a source_consistency_note")

    absolute_error = abs(composition_cr - reported_cr)
    if absolute_error > rounding_tolerance + row_allowance:
        relative_error = absolute_error / reported_cr if reported_cr else math.inf
        raise ValueError(
            f"{evidence_id}: composition-derived total Cr mole fraction {composition_cr:.6g} "
            f"disagrees with reported CrO + CrO1.5 fraction {reported_cr:.6g} "
            f"by {relative_error:.1%} (absolute tolerance "
            f"{rounding_tolerance + row_allowance:.6g})"
        )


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
        else:
            _validate_cr_mole_fraction_consistency(evidence_id, record)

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
