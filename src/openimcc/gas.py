"""IMCC-SF04 thin gas mass-action layer.

Given melt parent activities from the IMCC-SF04 kernel/adapter plus gas-species
G(T) rows from the JANAF tables, compute equilibrium partial pressures for the
SF04 vaporization reaction set.

This module is intentionally thin: it performs no fO2 modeling (fO2 is pinned by
the caller), no melt equilibrium solve (activities are inputs), and does not
silently upgrade data authority.  It is a diagnostic shadow, consistent with
the IMCC-SF04 spec r2.1.
"""

from __future__ import annotations

import csv
from contextvars import ContextVar
from copy import deepcopy
import hashlib
import json
import math
import os
import re
import warnings
from collections.abc import Mapping as MappingABC
from dataclasses import InitVar, dataclass, field, replace
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from functools import lru_cache
from importlib import resources
from numbers import Number
from pathlib import Path
from types import MappingProxyType
from typing import Any, TYPE_CHECKING, Callable, Iterable, Literal, Mapping, NamedTuple, Sequence
from weakref import WeakValueDictionary

import numpy as np
from scipy.optimize import brentq

from openimcc._constants import (
    ATOMIC_MASS_G_MOL as _ATOMIC_MASS_G_MOL,
    R_PUBLISHED_GAS_J_MOL_K as R_J_MOL_K,
)
from openimcc.activity_fragments import load_activity_fragment
from openimcc.crystal_species import (
    CrystalSpeciesPolymorphError,
    CrystalSpeciesTemperatureError,
    ELEMENTAL_REFERENCE_CARD_SPECIES,
    is_element_formula,
    is_reference_polymorph,
    continue_constant_cp,
    evaluate_crystal_species,
    _evaluate_rh_liquid_species,
    _formula_element_counts,
)
from openimcc.kernel import (
    ImccComponentOutsideDomainError,
    ImccCompositionIncompleteError,
    ImccRefusal,
    _canonical_published_serialization,
)
from openimcc.liquid_reference import (
    CertificationStatus,
    LiquidReferenceAuthority,
    liquid_reference_authority,
    liquid_reference_records,
)
from openimcc.janaf_crystals import (
    _JanafLiquidSpeciesAmbiguityError,
    JanafRowTemperatureError,
    _evaluate_janaf_liquid_species,
)
from openimcc.receipt import CalculationReceipt, build_calculation_receipt
from openimcc.scalar_boundary import is_declared_real_scalar
from openimcc.standards import (
    PackStandardNotice,
    _cached_check_pack_standards,
    _pack_standard_notices,
    _raise_for_strict_pack_standards,
)
from openimcc.trace_components import (
    TraceActivityEstimate,
    TraceActivityFlag,
    TraceGasChannelRefusal,
    TraceMajorBiasFlag,
    _single_cation_oxide_counts,
    ParentLiquidStandardOffset,
    _TraceParentNotEvaluated,
    _TraceRedoxMemo,
    _UnavailableTraceActivity,
    _resolve_trace_activity,
    supported_trace_oxides,
    trace_component_rule,
    trace_fractions_from_wt,
)
from openimcc.uncertainty import (
    UncertaintyRecord,
    scale_systematic_intervals,
    uncertainty_record,
)
from openimcc.gas_data import (
    ELEMENT_STATUS,
    IMCC_GAS_CHANNEL_SPECIES,
    IMCC_GAS_INCOMPLETE_PARENT_SPECIES,
    IMCC_GAS_NO_JANAF_ROWS,
    IMCC_GAS_UNAVAILABLE_SPECIES,
    IMCC_GAS_WORKBOOK_EXTRAPOLATION_LABELS,
    IMCC_GAS_WORKBOOK_IN_DOMAIN_SPECIES,
    IMCC_PARENT_OXIDES,
    IMCC_SF04_WORKBOOK_GRID_K,
    _GAS_FORMATION_ENTHALPY_BANDS_J_MOL,
    _SIDE_REACTION_OXIDES,
    _CONDENSED_PARENT_PHASE_ROWS,
    _CONDENSED_PARENT_ROWS,
    _CONSTRUCTED_SAHA_C3_RESULTS,
    _CONSTRUCTED_SAHA_PARENT_SPECIES,
    _DATAPACK_OPTIONAL_CHANNELS,
    _GAS_ELECTRON_ATTACHMENTS,
    _GAS_IONIZATION_PAIRS,
    _GAS_PHASE_PARENT_ROWS,
    _GAS_PRESSURE_COLUMNS,
    _GAS_PROVENANCE_AUTHORITY,
    _GAS_REACTIONS,
    _HALIDE_REACTIONS,
    _HYDROGEN_HALIDE_PARENTS,
    _ION_PROVENANCE_CLASS,
    _ION_GAS_SPECIES,
    _LAM1987_SOURCE_TABLE_IDS,
    _LAM_PARENT_REF_AUTHORITIES,
    _MIXED_GAS_REACTION_SIDE_PARENTS,
    _OPT_IN_GAS_TABLE_CHANNELS,
    _NASA_ION_GAS_SPECIES,
    _OXIDE_PRESSURE_COLUMNS,
    _OXIDE_PROVENANCE_AUTHORITY,
    _OXIDE_SOURCE_TABLE_IDS,
    _PROVENANCE_AUTHORITY_RANK,
    _REACTION_PARENT_OXIDES,
    _SF04_REACTIONS,
    _anion,
    _c2_candidates,
    _c3,
    _c3_passes,
    _cation,
    _element,
    _fusion,
    _gas_table,
    _hashes,
    _ion_routes,
    _liquid_note,
    _max_ratio,
    _melt_temperature,
    _neutral,
    _note,
    _parent,
    _parent_table,
    _phase_marker,
    _products,
    _reference,
    _saha_note,
    _species,
    _status,
    _tsiv_table,
    _apply_constructed_saha_status,
)

if TYPE_CHECKING:
    import pandas as pd
    from openimcc.profiles import Profile


# --------------------------------------------------------------------------- #
# Physical constants and reference states
# --------------------------------------------------------------------------- #

# R_J_MOL_K retains the shared published-gas value for pinned table outputs.

_SUPERCOOLED_EXTENSION_REF_SUFFIX = "-SC-CP"
_SUPPRESS_TRIAL_RECEIPTS: ContextVar[bool] = ContextVar(
    "openimcc_suppress_trial_receipts", default=False
)


def _consume_trial_receipt_suppression() -> bool:
    """Consume one trial marker; the solver's finally block restores its token."""
    suppress = _SUPPRESS_TRIAL_RECEIPTS.get()
    if suppress:
        _SUPPRESS_TRIAL_RECEIPTS.set(False)
    return suppress


_SOURCE_CP_EXTENSION_RE = re.compile(r"-CP-EXT-(?P<limit>[0-9]+(?:\.[0-9]+)?)$")
_HIGH_TEMPERATURE_CANDIDATE_NOTICE_RE = re.compile(
    r"^(?P<source>.+-HT-CANDIDATE)\|tier=(?P<tier>[^;|]+);"
    r"dg=(?P<dg>[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?);"
    r"band=(?P<band>[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?);"
    r"limit=(?P<limit>[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)"
    r"(?:;basis=(?P<basis>[^;|]+))?$"
)
_HIGH_TEMPERATURE_LEGACY_NOTICE_RE = re.compile(
    r"^(?P<source>[A-Za-z0-9()._-]+)-HT-CANDIDATE$"
)
_LIQUID_FROM_SOLID_REF_RE = re.compile(
    r"^LFS\[(?P<source>[^;\]]+);Tf=(?P<temperature>[0-9]+(?:\.[0-9]+)?)\]$"
)
BAR = 1.0
"""Numerical value of the JANAF gas standard pressure p° = 1 bar.

``evaluate_gas`` stores each gas pressure as the dimensionless ratio
``p_i / p°``. With p° = 1 bar that ratio equals the pressure in bar, so
the mass-action algebra uses the stored floats directly and does not
divide by this constant.
"""


# --------------------------------------------------------------------------- #
# Typed refusal
# --------------------------------------------------------------------------- #


class ImccGasSpeciesNotFoundError(ImccRefusal):
    """Raised when a requested gas species or oxide has no G(T) row at T."""

    code = "imcc_gas_species_not_found"


class ImccGasDuplicateIntervalError(ImccRefusal):
    """Raised when one table has competing rows with the same interval start."""

    code = "imcc_gas_duplicate_interval"


class ImccGasInvalidIntervalError(ImccRefusal):
    """Raised when a table interval has invalid or non-finite bounds."""

    code = "imcc_gas_invalid_interval"


class ImccGasValidityMetadataError(ImccRefusal):
    """Raised when typed source-validity facts are incomplete or inconsistent."""

    code = "imcc_gas_validity_metadata_missing"


class ImccP2O5AssociatesIncompleteError(ImccComponentOutsideDomainError):
    """Legacy P-candidate refusal type retained for API compatibility."""

    code = "p2o5_associates_incomplete"

    def __init__(self, species: str, reason: str) -> None:
        self.species = species
        self.reason = reason
        super().__init__(f"{self.code}: {species}: {reason}")


@dataclass(frozen=True)
class _HighTemperatureCandidateNotice:
    tier: str
    dg_kj_mol: float
    band_dex: float
    limit_K: float
    basis: str | None


@dataclass(frozen=True)
class _HighTemperatureLegacyNotice:
    source: str
    kind: Literal["extension", "bridge", "constant_cp"]


_HighTemperatureNotice = _HighTemperatureCandidateNotice | _HighTemperatureLegacyNotice


def _parse_high_temperature_candidate_notice(
    table_name: str, table_path: Path, species: str, source_ref: str
) -> _HighTemperatureNotice:
    match = _HIGH_TEMPERATURE_CANDIDATE_NOTICE_RE.fullmatch(source_ref)
    if match is not None:
        tier = match.group("tier")
        basis = match.group("basis")
        if tier in {"corroborated_calculation", "rough_extrapolated"} and basis in {
            None, "unavailable", "internal", "paired_sources"
        }:
            dg = float(match.group("dg"))
            band = float(match.group("band"))
            limit = float(match.group("limit"))
            if (
                all(math.isfinite(value) for value in (dg, band, limit))
                and dg >= 0.0
                and band >= 0.0
                and limit >= 3000.0
            ):
                return _HighTemperatureCandidateNotice(tier, dg, band, limit, basis)

    legacy_match = _HIGH_TEMPERATURE_LEGACY_NOTICE_RE.fullmatch(source_ref)
    if legacy_match is not None:
        source = legacy_match.group("source")
        kind = "extension"
        if source.endswith("-BRIDGE"):
            source = source.removesuffix("-BRIDGE")
            kind = "bridge"
        source = source.removeprefix("CEA-")
        if source == "FeO-constant-Cp":
            kind = "constant_cp"
        if source:
            return _HighTemperatureLegacyNotice(source, kind)

    raise ImccGasValidityMetadataError(
        f"{table_name} high-temperature candidate table {table_path.name} "
        f"has malformed notice metadata for {species!r}"
    )


def _high_temperature_candidate_notice_records(
    table: "pd.DataFrame", table_name: str, table_path: Path, *, phase: str
) -> dict[tuple[str, str, float], _HighTemperatureNotice]:
    # Candidate markers identify rows even when a table was filtered down to a
    # standalone interval. A reworded 3000 K candidate keeps its JANAF/CEA
    # namespace; plain source-table IDs remain published rows.
    source_window_species = {
        str(species)
        for species, row in table.iterrows()
        if float(row["T_min"]) < 3000.0 and float(row["T_max"]) == 3000.0
    }
    candidate_species = source_window_species | {
        str(species)
        for species, row in table.iterrows()
        if float(row["T_min"]) == 3000.0
    }
    records = {}
    for species, row in table.iterrows():
        t_min = float(row["T_min"])
        source_ref = str(row["Ref"])
        has_candidate_marker = "HT-CANDIDATE" in source_ref
        is_boundary_continuation = (
            t_min >= 3000.0
            and str(species) in candidate_species
            and source_ref.startswith(("JANAF-", "CEA-"))
        )
        if not has_candidate_marker and not is_boundary_continuation:
            continue
        key = phase, str(species), t_min
        records[key] = _parse_high_temperature_candidate_notice(
            table_name, table_path, str(species), source_ref
        )
    return records


class ImccGasTemperatureOutsideDomainError(ImccRefusal):
    """Raised outside the declared G(T) interval, with selected-row metadata."""

    code = "imcc_gas_T_outside_domain"

    def __init__(
        self,
        *args: object,
        declared_interval_K: tuple[float, float] | None = None,
        species: str | None = None,
        source_row_id: str | None = None,
    ) -> None:
        super().__init__(*args)
        self.declared_interval_K = declared_interval_K
        self.species = species
        self.source_row_id = source_row_id


class ImccGasCrystalPolymorphError(ImccRefusal):
    """Raised when a requested crystal polymorph is unavailable."""

    code = "imcc_gas_crystal_polymorph_unavailable"

    def __init__(
        self, message: str, *, available_polymorphs: Sequence[str] = ()
    ) -> None:
        super().__init__(message)
        self.available_polymorphs = tuple(available_polymorphs)


class ImccGasInvalidFugacityError(ImccRefusal):
    """Raised when the caller's bar-relative oxygen fugacity is invalid."""

    code = "imcc_gas_invalid_fO2"


class ImccGasUnknownActivityError(ImccRefusal):
    """Raised when an activity map names a parent this layer does not recognise."""

    code = "imcc_gas_unknown_activity"


class ImccGasUnrecognizedSourceError(ImccRefusal):
    """Raised when a condensate reference is not a packaged table id."""

    code = "imcc_gas_unrecognized_source"


def element_to_parent_oxide(
    element: str, amount_mol: float
) -> tuple[str, float, int]:
    """Convert moles of an element to its registered parent-oxide formula units.

    The returned tuple is ``(oxide, oxide_amount_mol, cations_per_formula)``;
    the oxide amount is ``amount_mol / cations_per_formula``. This returns
    AMOUNTS on the oxide basis, NOT activities. The caller still needs the melt
    model to obtain the oxide activity.
    """
    if not isinstance(element, str):
        raise ImccComponentOutsideDomainError(
            f"element {element!r} has no unique registered parent oxide"
        )

    parent_oxides = set(IMCC_PARENT_OXIDES)
    for item in supported_trace_oxides():
        rule = trace_component_rule(item.oxide)
        if rule is not None and rule.gas_parent_oxide == item.oxide:
            parent_oxides.add(item.oxide)

    matches = []
    for oxide in parent_oxides:
        if not oxide.startswith(element):
            continue
        suffix = oxide[len(element):]
        if re.fullmatch(r"\d*O\d*", suffix) is None:
            continue
        counts = _single_cation_oxide_counts(oxide)
        if counts is not None:
            matches.append((oxide, counts[0]))
    if len(matches) != 1:
        raise ImccComponentOutsideDomainError(
            f"element {element!r} has no unique registered parent oxide"
        )
    oxide, cations_per_formula = matches[0]
    if not is_declared_real_scalar(amount_mol):
        raise ImccCompositionIncompleteError(
            f"element amount for {element} must be a finite non-negative number"
        )
    try:
        amount = float(amount_mol)
    except (OverflowError, TypeError, ValueError) as exc:
        raise ImccCompositionIncompleteError(
            f"element amount for {element} must be a finite non-negative number"
        ) from exc
    if not math.isfinite(amount) or amount < 0.0:
        raise ImccCompositionIncompleteError(
            f"element amount for {element} must be a finite non-negative number"
        )
    return oxide, amount / cations_per_formula, cations_per_formula


class ImccGasEquilibriumRangeError(ImccRefusal):
    """Raised when an equilibrium exponential is not a finite float."""

    code = "imcc_gas_equilibrium_out_of_range"


class ImccGasOxygenBalanceError(ImccRefusal):
    """Raised when an oxygen-balance root cannot be certified or refined."""

    code = "imcc_gas_oxygen_balance_failed"

    def __init__(
        self,
        message: str,
        *,
        diagnostics: Mapping[str, object] | None = None,
    ) -> None:
        self.diagnostics = MappingProxyType(dict(diagnostics or {}))
        super().__init__(message)


class ImccGasSaturationError(ImccRefusal):
    """Raised when a fixed-composition saturation root is not unique or bracketed."""

    code = "imcc_gas_saturation_failed"


class ImccGasIngestionWarning(UserWarning):
    """A CSV load discarded one or more columns with empty headers."""


class ImccGasSourceOverrideWarning(UserWarning):
    """``OPENIMCC_VAPOROCK_ROOT`` replaced a packaged gas table."""


# --------------------------------------------------------------------------- #
# Packaged data and explicit VapoRock override
# --------------------------------------------------------------------------- #


_VAPOROCK_ENV_VAR = "OPENIMCC_VAPOROCK_ROOT"
_GAS_TABLE_RELPATH = Path("src") / "vaporock" / "data" / "JANAF-vapor-data-full.csv"
_CONDENSATE_TABLE_RELPATH = Path("data") / "condensate-thermo-data.csv"
_PACKAGED_DATA_PACKAGE = "openimcc.data.gas"
_PACKAGED_GAS_NAME = "gas-shomate-default-v2.csv"
_PACKAGED_CONDENSATE_NAME = "condensate-default-v1.csv"
_GAS_SPECIES_SPELLING_ALIASES = {"HO": "OH"}
_CRYSTAL_PHASE_IDENTITY_NAME = "condensate-phase-identity.json"
_GAS_FORMATION_ENTHALPY_298_NAME = "gas-formation-enthalpy-298.json"
_SOURCE_VALIDITY_TEXT_COLUMNS = (
    "validity_kind", "continuation_kind", "cp_extension", "construction_method",
    "table_id", "source_label", "source_liquid_marker", "supercooled_continuation",
)
_SOURCE_VALIDITY_NUMERIC_COLUMNS = (
    "source_fit_min_K", "source_fit_max_K", "source_limit_K",
    "fusion_temperature_K", "supercooled_segment_min_K",
    "supercooled_segment_max_K", "construction_tier", "glass_join_temperature_K",
)
_GAS_TABLE_SCHEMA = frozenset(
    {
        "species_name", "state", "T_interval", "cation", "cat_num", "oxy_num",
        "T_min", "T_max", "A", "B", "C", "D", "E", "F", "G", "H", "Ref",
        *_SOURCE_VALIDITY_TEXT_COLUMNS, *_SOURCE_VALIDITY_NUMERIC_COLUMNS,
    }
)
_CONDENSATE_TABLE_SCHEMA = frozenset(
    {
        "species_name", "state", "cation", "cat_num", "oxy_num", "T_min", "T_max",
        "dH298_R", "dG_A", "dG_B", "dG_C", "dG_D", "dG_E", "Ref",
        *_SOURCE_VALIDITY_TEXT_COLUMNS, *_SOURCE_VALIDITY_NUMERIC_COLUMNS,
    }
)
_GAS_NUMERIC_COLUMNS = (
    "T_interval", "cat_num", "oxy_num", "T_min", "T_max", *tuple("ABCDEFGH"),
    *_SOURCE_VALIDITY_NUMERIC_COLUMNS,
)
_CONDENSATE_NUMERIC_COLUMNS = (
    "cat_num", "oxy_num", "T_min", "T_max", "dH298_R", "dG_A", "dG_B", "dG_C",
    "dG_D", "dG_E", *_SOURCE_VALIDITY_NUMERIC_COLUMNS,
)
_GAS_TEXT_COLUMNS = ("state", "cation", "Ref", *_SOURCE_VALIDITY_TEXT_COLUMNS)
_CONDENSATE_TEXT_COLUMNS = ("state", "cation", "Ref", *_SOURCE_VALIDITY_TEXT_COLUMNS)


class ImccGasDataUnavailableError(ImccRefusal):
    """The gas thermodynamic tables have not been located."""

    code = "imcc_gas_data_unavailable"


@dataclass(frozen=True)
class PGasPressureNotice:
    """Typed warning that dilute fixed-composition P-gas pressures exceed 1 bar."""

    code: str
    message: str
    species: tuple[str, ...]
    total_pressure_bar: float


@dataclass(frozen=True)
class LiquidReferenceNotice:
    """Typed evidence notice for a calculated, unmeasured liquid reference."""

    code: str
    message: str
    status: CertificationStatus


def _gas_result_notices(
    values: Mapping[str, float],
    domain_flags: Mapping[str, str | None],
    liquid_reference_status: Mapping[str, CertificationStatus],
) -> tuple[PGasPressureNotice | LiquidReferenceNotice, ...]:
    p_species = tuple(
        name for name in ("P", "P2", "P4", "PO", "PO2", "P4O6", "P4O10", "PS")
        if name in values
    )
    code = "p_gas_exceeds_one_bar_complete_volatilisation"
    affected = tuple(
        name for name in p_species if code in (domain_flags.get(name) or "")
    )
    notices = []
    if affected:
        total = math.fsum(values[name] for name in p_species)
        notices.append(PGasPressureNotice(
            code,
            "P would leave essentially completely; the fixed-composition dilute "
            "equilibrium is not physical above 1 bar.",
            affected,
            total,
        ))
    seen_reference_species = set()
    for status in liquid_reference_status.values():
        if status.species in seen_reference_species:
            continue
        seen_reference_species.add(status.species)
        if status.authority is LiquidReferenceAuthority.CORROBORATED_CALCULATION:
            notices.append(LiquidReferenceNotice(
                "liquid-reference-corroborated-calculation",
                "Liquid reference is corroborated by independent calculation, not measured.",
                status,
            ))
        elif (
            status.species == "K2O(l)"
            and status.authority is LiquidReferenceAuthority.EXTRAPOLATED
            and status.certified_T_K == (1765, 2473)
            and status.band_value is not None
        ):
            notices.append(LiquidReferenceNotice(
                "liquid-reference-source-construction-envelope",
                "K2O liquid reference remains extrapolated; compilation bridge "
                "from NASA Glenn/Gurvich and LH84. Reason: source/construction "
                "spread is asymmetric, envelope_dex=-0.15/+0.33 log10 pK; "
                "band_value=0.33 dex is the symmetric outward bound, not a "
                "confidence interval or validated accuracy bound.",
                status,
            ))
        if status.in_composition_scope is False:
            evidence = status.evidence_ref[0]
            key, (low, high) = next(iter(status.composition_scope.items()))
            notices.append(LiquidReferenceNotice(
                "liquid-reference-outside-evidence-composition-scope",
                f"{status.species} composition is outside the evidence range "
                f"{key} {low:g}–{high:g}; {evidence.author} ({evidence.year}): "
                f"{evidence.basis}.",
                status,
            ))
    return tuple(notices)


def _gas_pack_standard_notices(
    datapack: ImccGasDatapack,
    profile: str | Profile | None,
    strict: bool,
) -> tuple[PackStandardNotice, ...]:
    if profile is None:
        return ()
    from openimcc.profiles import Profile as LoadedProfile, _resolve_profile

    selected = (
        profile if isinstance(profile, LoadedProfile) else _resolve_profile(profile)
    )
    melt_pack = selected.melt_pack
    records = _cached_check_pack_standards(
        melt_pack, profile, gas_pack=datapack
    )
    _raise_for_strict_pack_standards(records, strict)
    return _pack_standard_notices(records)


@dataclass(frozen=True)
class ImccGasResult(MappingABC[str, float]):
    """Immutable gas pressures and channel metadata, including default omissions."""

    _values: Mapping[str, float]
    unit: str
    domain_flags: Mapping[str, str | None]
    provenance_class: Mapping[str, str]
    omitted_channels: Mapping[str, str] = field(default_factory=dict)
    liquid_reference_status: Mapping[str, CertificationStatus] = field(default_factory=dict)
    _profile_identity: InitVar[tuple[str | None, str, str] | None] = None
    receipt: CalculationReceipt | None = field(
        default=None, compare=False, hash=False
    )
    _pack_standard_notices: InitVar[tuple[PackStandardNotice, ...]] = ()
    _envelope_status: InitVar[str | None] = None
    uncertainty: Mapping[str, UncertaintyRecord | None] = field(default_factory=dict)
    uncertainty_reasons: Mapping[str, str] = field(default_factory=dict)

    def __post_init__(
        self,
        _profile_identity: tuple[str | None, str, str] | None,
        _pack_standard_notices: tuple[PackStandardNotice, ...],
        _envelope_status: str | None,
    ) -> None:
        object.__setattr__(self, "_pack_standard_notices", _pack_standard_notices)
        object.__setattr__(self, "_values", MappingProxyType(dict(self._values)))
        object.__setattr__(
            self, "domain_flags", MappingProxyType(dict(self.domain_flags))
        )
        object.__setattr__(
            self,
            "provenance_class",
            MappingProxyType(dict(self.provenance_class)),
        )
        object.__setattr__(
            self,
            "omitted_channels",
            MappingProxyType(dict(self.omitted_channels)),
        )
        object.__setattr__(
            self, "liquid_reference_status",
            MappingProxyType(dict(self.liquid_reference_status)),
        )
        uncertainty = dict(self.uncertainty)
        reasons = dict(self.uncertainty_reasons)
        for species, pressure in self._values.items():
            if species not in uncertainty:
                if pressure == 0.0:
                    uncertainty[species] = None
                    reasons.setdefault(
                        species,
                        "pressure is exactly zero; log10 uncertainty is undefined",
                    )
                else:
                    uncertainty[species] = uncertainty_record(
                        unquantified=(
                            "thermo_data",
                            "caller_fo2",
                            "caller_temperature",
                        )
                    )
        object.__setattr__(self, "uncertainty", MappingProxyType(uncertainty))
        object.__setattr__(self, "uncertainty_reasons", MappingProxyType(reasons))
        if _profile_identity is not None:
            object.__setattr__(self, "_loaded_profile_identity", _profile_identity)
        if _envelope_status is not None:
            object.__setattr__(self, "_melt_envelope_status", _envelope_status)

    @property
    def envelope_status(self) -> str | None:
        """Envelope label from a melt solve used to derive gas activities."""
        return getattr(self, "_melt_envelope_status", None)

    @property
    def profile(self) -> str | None:
        identity = getattr(self, "_loaded_profile_identity", None)
        return identity[0] if identity is not None else None

    @property
    def gas_table_digest(self) -> str | None:
        identity = getattr(self, "_loaded_profile_identity", None)
        return identity[1] if identity is not None else None

    @property
    def condensate_table_digest(self) -> str | None:
        identity = getattr(self, "_loaded_profile_identity", None)
        return identity[2] if identity is not None else None

    def __getitem__(self, species: str) -> float:
        return self._values[species]

    def __iter__(self):
        return iter(self._values)

    def __len__(self) -> int:
        return len(self._values)

    @property
    def notices(
        self,
    ) -> tuple[object, ...]:
        """Typed notices from channel flags, omissions, and liquid references."""
        notices: list[object] = list(
            _gas_result_notices(
                self._values, self.domain_flags, self.liquid_reference_status
            )
        )
        for flag in (*self.domain_flags.values(), *self.omitted_channels.values()):
            if isinstance(flag, TraceActivityFlag):
                notices.append(flag)
                notices.extend(flag.major_flags)
            elif isinstance(flag, TraceMajorBiasFlag):
                notices.append(flag)
                notices.extend(flag.additional_major_flags)
            elif isinstance(flag, TraceGasChannelRefusal):
                notices.append(flag)
                notices.extend(flag.major_flags)
        notices.extend(self._pack_standard_notices)
        return tuple(notices)


def _gas_pressure_uncertainty(
    activity_coefficients: Mapping[str, float],
    activity_uncertainties: Mapping[str, UncertaintyRecord | None],
    *,
    fO2_coefficient: float,
    log_k_coefficient: float,
    delta_h_J_mol: float,
    T_K: float,
    sigma_log_fo2: float | None,
    sigma_T: float | None,
    activity_temperature_unquantified: bool,
    thermo_gas_gibbs_bands_J_mol: Sequence[tuple[float, float, str]] = (),
    thermo_gas_gibbs_sigmas_J_mol: Sequence[tuple[float, str]] = (),
    zero_reason: str | None = None,
) -> tuple[UncertaintyRecord | None, str | None]:
    """Propagate named pressure terms from the reaction's first derivatives.

    Premise: ``y=log10(p/p°)`` is the reaction log mass action expression.
    Algebra: condensed-parent channels pass ``c_K=1/n_gas``,
    ``c_a=ν/n_gas``, and ``c_O=-n_O2/n_gas``; gas-parent and mixed channels
    pass their corresponding coefficients. For uncertainty in the gas
    species' own Gibbs energy, ``∂y/∂G_gas=-n_gas*c_K/(R*T*ln(10))``; the
    stoichiometric factor cancels for the usual ``c_K=1/n_gas``. The current
    numeric thermo records are gas-row records; the runtime datapack carries
    no numeric condensed-parent Gibbs uncertainty. Temperature uses
    ``∂log10(K)/∂T=ΔH°/(R*T²*ln(10))``, scaled by ``c_K``.
    Units: Gibbs uncertainties are J/mol and ``R*T`` is J/mol, yielding dex;
    activity and fugacity terms are already in dex. Sanity: at 2000 K, a
    1 kJ/mol uncertainty in gas Gibbs energy contributes about -0.0261 dex,
    even when ``n_gas=2``.
    """
    if zero_reason is not None:
        return None, zero_reason

    terms: dict[str, float] = {}
    intervals: dict[str, list[float]] = {}
    unquantified = ["thermo_data"] if log_k_coefficient != 0.0 else []
    for parent, coefficient in activity_coefficients.items():
        if coefficient == 0.0:
            continue
        record = activity_uncertainties.get(parent)
        if record is None:
            unquantified.append("parent_activity")
            continue
        for source, contribution in record.terms.items():
            terms[source] = terms.get(source, 0.0) + coefficient * contribution
        for lo, hi, source_id in scale_systematic_intervals(
            record.systematic, coefficient
        ):
            bounds = intervals.setdefault(source_id, [0.0, 0.0])
            bounds[0] += lo
            bounds[1] += hi
        unquantified.extend(record.unquantified)

    gas_gibbs_coefficient = -1.0 / (
        R_J_MOL_K * T_K * math.log(10.0)
    )
    for sigma_gas_gibbs, source_id in thermo_gas_gibbs_sigmas_J_mol:
        terms[source_id] = terms.get(source_id, 0.0) + (
            gas_gibbs_coefficient * sigma_gas_gibbs
        )
    for lo_gas_gibbs, hi_gas_gibbs, source_id in thermo_gas_gibbs_bands_J_mol:
        lo = gas_gibbs_coefficient * lo_gas_gibbs
        hi = gas_gibbs_coefficient * hi_gas_gibbs
        if gas_gibbs_coefficient < 0.0:
            lo, hi = hi, lo
        bounds = intervals.setdefault(source_id, [0.0, 0.0])
        bounds[0] += lo
        bounds[1] += hi

    if fO2_coefficient != 0.0:
        if sigma_log_fo2 is None:
            unquantified.append("caller_fo2")
        else:
            terms["caller_fo2"] = abs(fO2_coefficient) * sigma_log_fo2
    if log_k_coefficient != 0.0 or activity_temperature_unquantified:
        if sigma_T is None:
            unquantified.append("caller_temperature")
        else:
            dlogK_dT = delta_h_J_mol / (
                R_J_MOL_K * T_K**2 * math.log(10.0)
            )
            if log_k_coefficient != 0.0:
                terms["caller_temperature"] = (
                    abs(log_k_coefficient * dlogK_dT) * sigma_T
                )
            if activity_temperature_unquantified:
                unquantified.append("activity_temperature_dependence")

    systematic = tuple(
        (bounds[0], bounds[1], source_id)
        for source_id, bounds in intervals.items()
    )
    return (
        uncertainty_record(
            terms,
            systematic=systematic,
            unquantified=tuple(unquantified),
        ),
        None,
    )


@dataclass(frozen=True)
class ImccGasSaturationResult:
    """Fixed-composition equilibrium vapor saturated over the supplied melt."""

    pO2_bar: float
    species_pressures_bar: Mapping[str, float]
    channel_pressures_bar: Mapping[str, float]
    P_sat_bar: float
    mole_fractions: Mapping[str, float]
    mode: str
    diagnostics: Mapping[str, object]
    domain_flags: Mapping[str, str | None]
    _profile_identity: InitVar[tuple[str | None, str, str] | None] = None
    receipt: CalculationReceipt | None = field(
        default=None, compare=False, hash=False
    )
    liquid_reference_status: Mapping[str, CertificationStatus] = field(default_factory=dict)
    _pack_standard_notices: InitVar[tuple[PackStandardNotice, ...]] = ()
    provenance_class: Mapping[str, str] = field(default_factory=dict)

    def __post_init__(
        self,
        _profile_identity: tuple[str | None, str, str] | None,
        _pack_standard_notices: tuple[PackStandardNotice, ...],
    ) -> None:
        object.__setattr__(self, "_pack_standard_notices", _pack_standard_notices)
        for name in (
            "species_pressures_bar", "channel_pressures_bar", "mole_fractions",
            "diagnostics", "domain_flags", "provenance_class",
        ):
            object.__setattr__(self, name, MappingProxyType(dict(getattr(self, name))))
        object.__setattr__(
            self, "liquid_reference_status",
            MappingProxyType(dict(self.liquid_reference_status)),
        )
        if _profile_identity is not None:
            object.__setattr__(self, "_loaded_profile_identity", _profile_identity)

    @property
    def profile(self) -> str | None:
        identity = getattr(self, "_loaded_profile_identity", None)
        return identity[0] if identity is not None else None

    @property
    def gas_table_digest(self) -> str | None:
        identity = getattr(self, "_loaded_profile_identity", None)
        return identity[1] if identity is not None else None

    @property
    def condensate_table_digest(self) -> str | None:
        identity = getattr(self, "_loaded_profile_identity", None)
        return identity[2] if identity is not None else None

    @property
    def notices(
        self,
    ) -> tuple[PGasPressureNotice | LiquidReferenceNotice | PackStandardNotice, ...]:
        """Typed notices for the saturated vapor's pressures and liquid references."""
        return (
            *_gas_result_notices(
                self.species_pressures_bar,
                self.domain_flags,
                self.liquid_reference_status,
            ),
            *self._pack_standard_notices,
        )


@dataclass(frozen=True)
class GasChannelMetadata:
    """Stoichiometric and charge metadata for one selected gas channel."""

    species: str
    oxygen_atoms: float
    parent_oxygen_demand: float
    charge: int
    available: bool
    neutral_pO2_exponent: float | None


@dataclass(frozen=True)
class WeightedOxygenBalanceResult:
    """Root and signed/applied flux evidence for a frozen transport snapshot."""

    pO2_bar: float
    pressures_bar: Mapping[str, float]
    signed_fluxes_mol_m2_s: Mapping[str, float]
    residual_mol_m2_s: float
    absolute_weighted_transfer_scale_mol_m2_s: float
    equilibrium_weighted_transfer_scale_mol_m2_s: float
    bulk_weighted_transfer_scale_mol_m2_s: float
    gross_weighted_transfer_scale_mol_m2_s: float
    forward_weighted_scale_mol_m2_s: float
    backward_weighted_scale_mol_m2_s: float
    applied_residual_mol_m2_s: float
    applied_flux_closes: bool
    applied_flux_closure_state: str
    root_bracket_log10_pO2: tuple[float, float]
    root_count: int
    root_count_evidence: str
    monotonicity: str
    model_evaluations: int
    # Caller-named plane at which bulk_pressures_bar apply (for example a
    # well-mixed headspace or a boundary-layer edge). Echoed, never interpreted.
    bulk_plane: str | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "pressures_bar", MappingProxyType(dict(self.pressures_bar)))
        object.__setattr__(self, "signed_fluxes_mol_m2_s", MappingProxyType(dict(self.signed_fluxes_mol_m2_s)))


@dataclass(frozen=True)
class SpeciesThermo:
    """Thermodynamic properties returned by :func:`species_thermo`.

    ``source_row_id`` is the table row's Ref value; ``source_table_id`` names
    the source table when provenance records one. Tabulated crystal and liquid
    fallbacks interpolate printed Cp linearly within the selected phase
    segment; if a source has no printed Cp column, they retain the H secant.
    ``derivatives_fit_implied`` is true for every condensate polynomial row
    because its Cp, S, and H_app are derivatives of a fitted Gibbs-energy
    polynomial. JANAF-fitted condensates fit Phi (the Gibbs polynomial) only.
    Gas Shomate rows fit Cp, H, and S, so their derivatives are not
    fit-implied.

    ``phase_identity`` is the curated crystal identity, or ``None`` when no
    source-backed identity matches the selected row.
    ``formation_enthalpy_298_kJ_mol`` is the source's 298.15 K formation
    enthalpy, and ``formation_enthalpy_source_id`` names the table supplying
    that anchor. It is ``None`` when no JANAF 298.15 K value is vendored for
    the row's source and no source row spans 298.15 K; non-JANAF source tables
    are not separately read for an anchor.
    When a crystal anchor refers to a different phase, ``phase_identity`` may
    include ``formation_enthalpy_reference_phase`` (for example, quartz for a
    cristobalite Gibbs fit).
    """

    Cp_J_molK: float
    S_J_molK: float
    H_app_kJ_mol: float
    G_J_mol: float
    source_row_id: str
    source_table_id: str | None
    T_interval: int | None
    T_min: float
    T_max: float
    derivatives_fit_implied: bool = False
    extrapolated: bool = False
    declared_interval_K: tuple[float, float] = (0.0, 0.0)
    continuation: str | None = None
    authority: str | None = None
    phase_identity: Mapping[str, Any] | None = None
    formation_enthalpy_298_kJ_mol: float | None = None
    formation_enthalpy_source_id: str | None = None


def _pandas():
    try:
        import pandas as pd
    except ImportError as exc:
        raise ImccGasDataUnavailableError(
            f'install "openimcc[gas]" (pandas import failed: {exc})'
        ) from exc
    return pd


def _vaporock_root() -> Path:
    """Root of the explicitly selected VapoRock checkout.

    The normal source is the package's own tables.  This path exists only for a
    caller who deliberately sets ``OPENIMCC_VAPOROCK_ROOT``.
    """
    override = os.environ.get(_VAPOROCK_ENV_VAR)
    if not override:
        raise ImccGasDataUnavailableError(
            f"{_VAPOROCK_ENV_VAR} is not set; packaged gas tables are the "
            "default, and this helper resolves only an explicit VapoRock override"
        )
    root = Path(override).expanduser()
    if not (root / _GAS_TABLE_RELPATH).is_file():
        raise ImccGasDataUnavailableError(
            f"{_VAPOROCK_ENV_VAR}={override!r} does not contain "
            f"{_GAS_TABLE_RELPATH}"
        )
    return root.resolve()


def _drop_unnamed_columns(
    table: pd.DataFrame, header_source: object, display_path: Path
) -> tuple[pd.DataFrame, str | None]:
    pd = _pandas()
    with header_source.open("r", encoding="utf-8-sig", newline="") as handle:
        raw_header = next(csv.reader(handle))
    unnamed_columns = [
        table.columns[position]
        for position, header in enumerate(raw_header)
        if header == ""
    ]
    if not unnamed_columns:
        return table, None

    non_empty_values = []
    for row_index, (species, row) in enumerate(table.iterrows(), start=1):
        species_name = row.get("species_name", species)
        if isinstance(species_name, str):
            species_name = species_name.removesuffix("(l)")
        reference = row.get("Ref", "")
        for column in unnamed_columns:
            value = row[column]
            if not pd.isna(value):
                non_empty_values.append(
                    f"{column} at row {row_index} "
                    f"({species_name}, {reference}) = {value}"
                )
    message = f"dropped unnamed columns {unnamed_columns!r} from {display_path}"
    if non_empty_values:
        message += "; non-empty: " + "; ".join(non_empty_values)
    return table.drop(columns=unnamed_columns), message


def _packaged_resource(name: str):
    resource = resources.files(_PACKAGED_DATA_PACKAGE).joinpath(name)
    if not resource.is_file():
        raise ImccGasDataUnavailableError(
            f"packaged gas resource {name!r} is missing from "
            f"{_PACKAGED_DATA_PACKAGE}"
        )
    return resource


@lru_cache(maxsize=1)
def _crystal_phase_identity_rows() -> Mapping[str, dict[str, Any]]:
    resource = _packaged_resource(_CRYSTAL_PHASE_IDENTITY_NAME)
    with resource.open("r", encoding="utf-8") as handle:
        return json.load(handle)["rows"]


@lru_cache(maxsize=1)
def _gas_formation_enthalpy_298_rows() -> Mapping[str, dict[str, Any]]:
    resource = _packaged_resource(_GAS_FORMATION_ENTHALPY_298_NAME)
    with resource.open("r", encoding="utf-8") as handle:
        return json.load(handle)["rows"]


def _crystal_phase_identity_key(
    species: str,
    source_ref: str,
    source_table_id: str | None,
    T_min: float,
    T_max: float,
) -> str:
    return (
        f"{species}(cr)|{source_table_id or ''}|{source_ref}|"
        f"{T_min:g}:{T_max:g}"
    )


def _packaged_database_path(name: str) -> Path:
    """Filesystem path used for diagnostics when the package is unpacked."""
    return Path(__file__).resolve().parent / "data" / "gas" / name


def default_gas_database_path() -> Path:
    """Path to the packaged gas table, or to an explicit VapoRock override."""
    if os.environ.get(_VAPOROCK_ENV_VAR):
        return _vaporock_root() / _GAS_TABLE_RELPATH
    _packaged_resource(_PACKAGED_GAS_NAME)
    return _packaged_database_path(_PACKAGED_GAS_NAME)


def default_condensate_database_path() -> Path:
    """Path to the packaged condensate table, or to an explicit override."""
    if os.environ.get(_VAPOROCK_ENV_VAR):
        return _vaporock_root() / _CONDENSATE_TABLE_RELPATH
    _packaged_resource(_PACKAGED_CONDENSATE_NAME)
    return _packaged_database_path(_PACKAGED_CONDENSATE_NAME)







def _parent_standard_rows(parent: str) -> tuple[str, ...]:
    """Return all condensed standard rows registered for an activity key."""
    phase_rows = _CONDENSED_PARENT_PHASE_ROWS.get(parent)
    if phase_rows is not None:
        _transition, crystal_row, liquid_row = phase_rows
        return crystal_row, liquid_row
    return (
        _GAS_PHASE_PARENT_ROWS.get(parent)
        or _CONDENSED_PARENT_ROWS.get(parent)
        or f"{parent}(l)",
    )


def _parent_standard_row(parent: str, T_K: float | None = None) -> str:
    """Resolve an activity key to its elemental-reference standard row."""
    phase_rows = _CONDENSED_PARENT_PHASE_ROWS.get(parent)
    if phase_rows is not None and T_K is not None:
        transition, crystal_row, liquid_row = phase_rows
        return crystal_row if T_K < transition else liquid_row
    return (
        _GAS_PHASE_PARENT_ROWS.get(parent)
        or _CONDENSED_PARENT_ROWS.get(parent)
        or f"{parent}(l)"
    )


def _nonoxide_parent_keys() -> frozenset[str]:
    """Return registered gas-phase and condensed non-oxide parent keys."""
    return frozenset(
        _GAS_PHASE_PARENT_ROWS
        | _CONDENSED_PARENT_ROWS
        | _CONDENSED_PARENT_PHASE_ROWS
    )


def _side_parent(species: str) -> str | None:
    halide = _HYDROGEN_HALIDE_PARENTS.get(species)
    if halide is not None:
        return halide
    side_oxide = _SIDE_REACTION_OXIDES.get(species)
    if side_oxide is not None:
        return side_oxide[0]
    mixed = _MIXED_GAS_REACTION_SIDE_PARENTS.get(species)
    return mixed[0] if mixed is not None else None


def _side_reaction_parent_oxygen_demand(species: str) -> float:
    """Return O atoms supplied by both parent oxides in a side reaction."""
    side_parent, side_coefficient, _n_o2 = _SIDE_REACTION_OXIDES[species]
    main_parent, main_coefficient, _main_n_o2 = _GAS_REACTIONS[species]
    main_oxygen = (
        _formula_atoms(main_parent).get("O", 0) * main_coefficient
        if main_parent not in _GAS_PHASE_PARENT_ROWS
        else 0.0
    )
    side_oxygen = _formula_atoms(side_parent).get("O", 0) * side_coefficient
    return float(main_oxygen + side_oxygen)


class _ReactionOxygenPolicy(NamedTuple):
    parent_oxygen_demand: float
    pO2_exponent: float
    saturation_oxygen_weight: float


def _reaction_oxygen_policy(
    species: str,
    reaction: tuple[str, float, float],
) -> _ReactionOxygenPolicy:
    """Return shared reaction oxygen policy and its saturation weight.

    Premise: a condensed-parent row balances parent oxygen with product oxygen
    plus the oxygen returned as O2. Algebra gives demand ``O_product +
    2*n_O2/n_gas`` and pressure exponent ``-n_O2/n_gas``. Side reactions add
    oxygen from both parent oxides; gas-phase parents add no melt oxygen and
    use ``n_O2`` as the exponent. Demand is O atoms per gas molecule; all
    reaction coefficients and exponents are dimensionless. Sanity: ``MO ->
    M + 1/2 O2`` gives demand 1 and exponent -1/2; AlSiO gives demand 3.5
    and exponent -1.25.

    Saturation closes the oxygen inventory exchanged with all melt oxide
    parents. A channel's coefficient is oxygen atoms in its gas product minus
    oxygen atoms supplied by those parents per gas molecule; free O2 contributes
    two atoms. Multiplying by pressure in bar gives oxygen-atom·bar. For pure
    MO(l) -> M(g) + 1/2 O2(g), the metal weight is 0 - 1 = -1, so
    -pM + 2pO2 = 0 gives pM = 2pO2. For
    1/2 Na2O(l) + 1/2 Cl2(g) -> NaCl(g) + 1/4 O2(g), NaCl's weight is
    0 - 1/2 = -1/2. Thus a gas-phase parent does not erase oxygen consumed
    from a side oxide. Coefficients are oxygen atoms per gas molecule and the
    residual has units of oxygen-atom·bar.
    """
    parent, n_gas, n_o2 = reaction
    oxygen_atoms = float(_formula_atoms(species).get("O", 0))
    side = _SIDE_REACTION_OXIDES.get(species)
    if side is not None:
        parent_oxygen_demand = _side_reaction_parent_oxygen_demand(species)
        pO2_exponent = -side[2]
    elif parent in _GAS_PHASE_PARENT_ROWS:
        parent_oxygen_demand = 0.0
        pO2_exponent = n_o2
    elif species in _HALIDE_REACTIONS or species in _HYDROGEN_HALIDE_PARENTS:
        parent_oxygen_demand = 0.0
        pO2_exponent = (
            -n_o2 / n_gas if parent else oxygen_atoms / 2.0
        )
    elif parent:
        parent_oxygen_demand = oxygen_atoms + 2.0 * n_o2 / n_gas
        pO2_exponent = 0.0 if n_o2 == 0.0 else -n_o2 / n_gas
    else:
        parent_oxygen_demand = 0.0
        pO2_exponent = oxygen_atoms / 2.0

    if side is not None:
        saturation_oxygen_weight = (
            oxygen_atoms
            - _side_reaction_parent_oxygen_demand(species)
        )
    elif parent in _GAS_PHASE_PARENT_ROWS:
        saturation_oxygen_weight = oxygen_atoms
    elif species in _HALIDE_REACTIONS or species in _HYDROGEN_HALIDE_PARENTS:
        saturation_oxygen_weight = 0.0
    elif parent:
        saturation_oxygen_weight = -2.0 * n_o2 / n_gas
    else:
        saturation_oxygen_weight = oxygen_atoms
    return _ReactionOxygenPolicy(
        parent_oxygen_demand,
        pO2_exponent,
        saturation_oxygen_weight,
    )


def _oxygen_balance_parent(species: str, parent: str) -> str | tuple[str, ...]:
    """Return the formula parents supplying the species' non-oxygen atoms."""
    source_parents = (
        parent,
        _side_parent(species),
        "H2" if species in _HYDROGEN_HALIDE_PARENTS else None,
    )
    parents = tuple(dict.fromkeys(key for key in source_parents if key))
    return (
        parents
        if len(parents) > 1 or len(set(_formula_atoms(species)) - {"O"}) > 1
        else parent
    )




def _missing_channel_rows(
    name: str,
    oxide: str,
    side_key: str | None,
    gas_rows: set[str],
    oxide_rows: set[str],
    T_K: float | None,
) -> list[str]:
    missing_rows = []
    gas_row = f"{name}(g)"
    gas_parent_row = _GAS_PHASE_PARENT_ROWS.get(oxide)
    if gas_row not in gas_rows:
        missing_rows.append(gas_row)
    parent_rows = gas_rows if gas_parent_row else oxide_rows
    oxide_rows_required = (
        _parent_standard_rows(oxide)
        if T_K is None and oxide not in _GAS_PHASE_PARENT_ROWS
        else (_parent_standard_row(oxide, T_K),)
    )
    for oxide_row in oxide_rows_required:
        if oxide_row != gas_row and oxide_row not in parent_rows:
            missing_rows.append(oxide_row)
    if side_key:
        side_gas_row = _GAS_PHASE_PARENT_ROWS.get(side_key)
        side_row = _parent_standard_row(side_key, T_K)
        side_rows = gas_rows if side_gas_row else oxide_rows
        if side_row not in side_rows:
            missing_rows.append(side_row)
    return missing_rows


# The simulator imports this private helper as a cross-repo API; pin its name
# and call signature in tests before changing it.
def _default_reactions(
    available_parents: Sequence[str],
    datapack: ImccGasDatapack,
    T_K: float | None = None,
) -> tuple[tuple[tuple[str, tuple[str, float, float]], ...], Mapping[str, str]]:
    """Return selected channels and optional channels skipped for missing rows.

    Unified availability rule: a channel is included only when its parent
    activity is supplied (O and O2 have no parent); an optional channel also
    requires both its gas row and parent standard-state row in the
    active datapack. Gas-only source rows stay outside the runtime channel set
    until this same rule can be satisfied. Missing optional rows are returned
    by channel name; channels whose parent activity was not supplied are not
    reported. Channel order is the ``_GAS_REACTIONS`` order.
    """
    parents = set(available_parents)
    gas_rows = set(datapack.gas_df.index)
    oxide_rows = set(datapack.oxide_df.index)
    selected = []
    omitted: dict[str, str] = {}
    for name, reaction in _GAS_REACTIONS.items():
        oxide = reaction[0]
        if oxide and oxide not in parents:
            continue
        side_key = _side_parent(name)
        if side_key and side_key not in parents:
            continue
        if name in _DATAPACK_OPTIONAL_CHANNELS:
            missing_rows = _missing_channel_rows(
                name, oxide, side_key, gas_rows, oxide_rows, T_K
            )
            if missing_rows:
                if name in _OPT_IN_GAS_TABLE_CHANNELS and f"{name}(g)" in missing_rows:
                    continue
                omitted[name] = (
                    "missing from active table: " + ", ".join(missing_rows)
                )
                continue
        selected.append((name, reaction))
    return tuple(selected), omitted


def default_gas_channels(
    parent_oxides: Sequence[str], datapack: ImccGasDatapack | None = None
) -> tuple[tuple[tuple[str, tuple[str, float, float]], ...], Mapping[str, str]]:
    """Return default gas channels and optional channels omitted for missing rows.

    The returned channels retain the reaction order and shape used by
    :func:`evaluate_gas`; ``omitted`` maps optional channel names to the
    missing rows that prevented their inclusion. When ``datapack`` is omitted,
    the packaged tables (or the explicit VapoRock override) are loaded.
    """
    active_pack = load_gas_datapack() if datapack is None else datapack
    return _default_reactions(tuple(parent_oxides), active_pack)




def _least_gas_authority(authorities: Sequence[str]) -> str:
    if not authorities or any(
        authority not in _PROVENANCE_AUTHORITY_RANK for authority in authorities
    ):
        return "unresolved"
    return min(authorities, key=_PROVENANCE_AUTHORITY_RANK.__getitem__)


def gas_species_provenance(species: str) -> dict[str, str | None]:
    """Return the row authorities feeding one retained gas channel.

    The overall authority is the least-authoritative row in that reaction.
    """
    if species in _ION_GAS_SPECIES:
        authority = (
            "nasa_glenn_fitted_ionisation"
            if species in _NASA_ION_GAS_SPECIES
            else "janaf_fitted_ionisation"
        )
        authority = _GAS_PROVENANCE_AUTHORITY[species]
        return {
            "species_name": species,
            "authority": authority,
            "gas_authority": authority,
            "condensate_authority": None,
        }
    if species not in _GAS_REACTIONS:
        raise ImccGasSpeciesNotFoundError(
            f"unknown retained gas species {species!r}"
        )
    oxide, _, _ = _GAS_REACTIONS[species]
    gas_authority = _GAS_PROVENANCE_AUTHORITY[species]
    oxide_authority = (
        None
        if oxide in _GAS_PHASE_PARENT_ROWS
        else _OXIDE_PROVENANCE_AUTHORITY.get(oxide)
    )
    condensate_authority = oxide_authority
    authorities = [gas_authority]
    if oxide_authority is not None:
        authorities.append(oxide_authority)
    side_reactant = _SIDE_REACTION_OXIDES.get(species)
    if side_reactant is not None:
        condensate_authority = _OXIDE_PROVENANCE_AUTHORITY[side_reactant[0]]
        authorities.append(condensate_authority)
    mixed_side = _MIXED_GAS_REACTION_SIDE_PARENTS.get(species)
    if mixed_side is not None:
        authorities.append(_GAS_PROVENANCE_AUTHORITY[mixed_side[0]])
    authority = _least_gas_authority(authorities)
    return {
        "species_name": species,
        "authority": authority,
        "gas_authority": gas_authority,
        "condensate_authority": condensate_authority,
    }


def _result_provenance_authority(
    species: str, parent_rows: Sequence[pd.Series]
) -> str:
    """Use every active parent row when a loaded pack changes its authority."""
    provenance = gas_species_provenance(species)
    _, _, _, _, lam_parent_rows = _packaged_pressure_signatures()
    row_authorities = []
    for row in parent_rows:
        row_authority = _LAM_PARENT_REF_AUTHORITIES.get(str(row["Ref"]))
        if (
            row_authority is not None
            and _pressure_row_signature(row, _OXIDE_PRESSURE_COLUMNS)
            in lam_parent_rows
        ):
            row_authorities.append(row_authority)
    if row_authorities:
        return _least_gas_authority(
            (str(provenance["gas_authority"]), *row_authorities)
        )
    return str(provenance["authority"])




def _active_ion_pairs(
    datapack: ImccGasDatapack,
    pairs: tuple[tuple[str, str], ...],
) -> tuple[tuple[str, str], ...]:
    """Return ion channels backed by rows in this gas table."""
    gas_rows = datapack.gas_df.index
    return tuple(
        (neutral, ion)
        for neutral, ion in pairs
        if f"{ion}(g)" in gas_rows
    )



# --------------------------------------------------------------------------- #
# Data pack
# --------------------------------------------------------------------------- #


def _gas_table_identity_cell(value: object) -> object:
    """Map parsed pandas cells to values accepted by the canonical encoder."""
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        if math.isnan(value):
            return None
        return {
            "non_finite_float": "positive_infinity" if value > 0.0 else "negative_infinity"
        }
    return value


def _gas_table_digest(table_name: str, table: "pd.DataFrame") -> str:
    """Hash every parsed cell, independent of CSV column and row order."""
    rows = [
        {
            column: (
                None
                if column == "cation" and value == ""
                else _gas_table_identity_cell(value)
            )
            for column, value in row.items()
        }
        for row in table.reset_index().to_dict(orient="records")
    ]
    rows.sort(key=_canonical_published_serialization)
    payload = {
        "table": table_name,
        "columns": sorted((table.index.name, *table.columns)),
        "rows": rows,
    }
    return hashlib.sha256(_canonical_published_serialization(payload)).hexdigest()


def _canonical_text_value(
    value: object, pd: object, *, allow_empty: bool = False
) -> str:
    """Convert text-schema cells to stable Python strings."""
    if pd.isna(value):
        if allow_empty:
            return ""
        raise ValueError("missing")
    if isinstance(value, (bool, np.bool_)):
        result = str(value)
    elif isinstance(value, (int, np.integer)):
        result = str(int(value))
    elif isinstance(value, (float, np.floating)):
        number = float(value)
        if not math.isfinite(number):
            raise ValueError("non-finite")
        result = str(int(number)) if math.isfinite(number) and number.is_integer() else str(number)
    elif isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError("non-finite")
        result = str(value)
    else:
        result = str(value)
    if not result.strip() and not allow_empty:
        raise ValueError("empty")
    return result


def _canonical_numeric_column(
    table: "pd.DataFrame",
    column: str,
    table_name: str,
    table_path: Path,
    species_labels: list[str],
    pd: object,
) -> np.ndarray:
    """Convert one complete numeric column to exact, finite binary64 values."""
    values = np.empty(len(table), dtype=np.float64)
    for position, value in enumerate(table[column].array):
        species = species_labels[position]
        invalid_prefix = (
            f"{table_name} database {table_path} has non-finite or non-numeric "
            f"{column} for {species!r}: {value!r}"
        )
        if pd.isna(value) or isinstance(value, (bool, np.bool_)):
            raise ImccGasInvalidIntervalError(invalid_prefix)
        if not isinstance(value, (Number, Decimal, Fraction)):
            if not isinstance(value, (str, np.str_)):
                raise ImccGasInvalidIntervalError(invalid_prefix)
            try:
                decimal_value = Decimal(str(value).strip())
            except InvalidOperation:
                raise ImccGasInvalidIntervalError(invalid_prefix) from None
            if not decimal_value.is_finite():
                raise ImccGasInvalidIntervalError(invalid_prefix)
            try:
                number = float(decimal_value)
            except (OverflowError, ValueError):
                raise ImccGasInvalidIntervalError(invalid_prefix) from None
            if (
                not math.isfinite(number)
                or decimal_value != Decimal.from_float(number)
            ):
                raise ImccGasInvalidIntervalError(
                    f"{table_name} database {table_path} cannot exactly convert "
                    f"{column} for {species!r}: {value!r}"
                )
            values[position] = number
            continue
        if isinstance(value, (int, np.integer)) and abs(int(value)) > 2**53:
            raise ImccGasInvalidIntervalError(
                f"{table_name} database {table_path} cannot exactly convert "
                f"{column} for {species!r}: {value!r}"
            )
        try:
            number = float(value)
        except (OverflowError, TypeError, ValueError):
            raise ImccGasInvalidIntervalError(invalid_prefix) from None
        if not math.isfinite(number):
            raise ImccGasInvalidIntervalError(invalid_prefix)
        try:
            exact = bool(value == number)
        except (TypeError, ValueError):
            exact = False
        if not exact:
            raise ImccGasInvalidIntervalError(
                f"{table_name} database {table_path} cannot exactly convert "
                f"{column} for {species!r}: {value!r}"
            )
        values[position] = number
    return values


def _canonicalize_gas_table(
    table: "pd.DataFrame",
    table_name: str,
    table_path: Path,
    schema: frozenset[str],
    numeric_columns: tuple[str, ...],
    text_columns: tuple[str, ...],
) -> "pd.DataFrame":
    """Validate the closed table schema and canonicalize every stored value."""
    pd = _pandas()
    if not isinstance(table, pd.DataFrame):
        raise ImccGasInvalidIntervalError(
            f"{table_name} database {table_path} requires a pandas DataFrame"
        )
    if isinstance(table.index, pd.MultiIndex):
        raise ImccGasInvalidIntervalError(
            f"{table_name} database {table_path} requires a simple species index"
        )
    expected_columns = schema - {"species_name"}
    actual_columns = list(table.columns)
    validity_columns = (*_SOURCE_VALIDITY_TEXT_COLUMNS, *_SOURCE_VALIDITY_NUMERIC_COLUMNS)
    missing_validity = sorted(set(validity_columns) - set(actual_columns))
    if missing_validity:
        raise ImccGasValidityMetadataError(
            f"{table_name} database {table_path} lacks typed source-validity columns "
            f"{missing_validity}"
        )
    for column in validity_columns:
        values = table[column].array
        if any(pd.isna(value) for value in values):
            raise ImccGasValidityMetadataError(
                f"{table_name} database {table_path} has missing typed source-validity "
                f"values in {column}"
            )
    if (
        len(actual_columns) != len(set(actual_columns))
        or set(actual_columns) != expected_columns
    ):
        missing = sorted(expected_columns - set(actual_columns))
        extra = sorted(set(actual_columns) - expected_columns)
        raise ImccGasInvalidIntervalError(
            f"{table_name} database {table_path} has an invalid schema "
            f"(missing={missing}, extra={extra})"
        )

    species_labels = []
    for value in table.index:
        try:
            label = _canonical_text_value(value, pd)
        except ValueError:
            raise ImccGasInvalidIntervalError(
                f"{table_name} database {table_path} has a missing, empty, or "
                "whitespace-only species label"
            ) from None
        species_labels.append(label)

    canonical = table.copy(deep=True)
    canonical.index = pd.Index(species_labels, name="species_name", dtype=object)
    for column in numeric_columns:
        canonical[column] = _canonical_numeric_column(
            table, column, table_name, table_path, species_labels, pd
        )
    for column in text_columns:
        text_values = []
        for value in table[column].array:
            try:
                text_values.append(
                    _canonical_text_value(value, pd, allow_empty=column == "cation")
                )
            except ValueError:
                raise ImccGasInvalidIntervalError(
                    f"{table_name} database {table_path} has a missing, empty, or "
                    f"whitespace-only {column} label"
                ) from None
        canonical[column] = pd.Series(
            text_values, index=canonical.index, dtype=object
        )

    t_mins = canonical["T_min"].to_numpy(copy=False)
    t_maxs = canonical["T_max"].to_numpy(copy=False)
    invalid_bounds = np.flatnonzero(t_mins >= t_maxs)
    if invalid_bounds.size:
        position = int(invalid_bounds[0])
        species = species_labels[position]
        raise ImccGasInvalidIntervalError(
            f"{table_name} database {table_path} requires T_min < T_max "
            f"for {species!r}: [{t_mins[position]}, {t_maxs[position]}] K"
        )

    starts = set()
    for species, start in zip(species_labels, t_mins, strict=True):
        key = species, float(start)
        if key in starts:
            raise ImccGasDuplicateIntervalError(
                f"{table_name} database {table_path} has duplicate interval start "
                f"for {species!r} at T_min={start!r} K"
            )
        starts.add(key)
    return canonical


def _gas_table_is_locked(frame: "pd.DataFrame") -> bool:
    state = getattr(frame, "__dict__", None)
    return bool(state and state.get("_locked"))


def _immutable_gas_frame_type():
    """DataFrame subclass that refuses structural edits once locked.

    Built on first use so importing this module does not import pandas.
    """
    existing = getattr(_immutable_gas_frame_type, "cls", None)
    if existing is not None:
        return existing
    pd = _pandas()
    index_property = pd.DataFrame.index
    columns_property = pd.DataFrame.columns

    class _ImmutableGasFrame(pd.DataFrame):
        # Slices and copies stay this type but do not inherit the lock: the
        # flag lives on the stored instance only.
        @property
        def _constructor(self):
            return _ImmutableGasFrame

        def __setattr__(self, key, value):
            if key in {"_locked", "_intervals"}:
                if _gas_table_is_locked(self):
                    raise TypeError("immutable gas table")
                object.__setattr__(self, key, value)
                return
            # An owned-block write replaces nothing; a column or index
            # replacement installs a new manager. Both have to fail closed.
            if key == "_mgr" and _gas_table_is_locked(self):
                raise TypeError("immutable gas table")
            return super().__setattr__(key, value)

        @property
        def index(self):
            return index_property.__get__(self, type(self))

        @index.setter
        def index(self, value):
            if _gas_table_is_locked(self):
                raise TypeError("immutable gas table")
            index_property.__set__(self, value)

        @property
        def columns(self):
            return columns_property.__get__(self, type(self))

        @columns.setter
        def columns(self, value):
            if _gas_table_is_locked(self):
                raise TypeError("immutable gas table")
            columns_property.__set__(self, value)

        def __setitem__(self, key, value):
            if _gas_table_is_locked(self):
                raise TypeError("immutable gas table")
            return super().__setitem__(key, value)

        def __delitem__(self, key):
            if _gas_table_is_locked(self):
                raise TypeError("immutable gas table")
            return super().__delitem__(key)

        def insert(self, *args, **kwargs):
            if _gas_table_is_locked(self):
                raise TypeError("immutable gas table")
            return super().insert(*args, **kwargs)

        def drop(self, *args, **kwargs):
            if kwargs.get("inplace") and _gas_table_is_locked(self):
                raise TypeError("immutable gas table")
            return super().drop(*args, **kwargs)

        def rename(self, *args, **kwargs):
            if kwargs.get("inplace") and _gas_table_is_locked(self):
                raise TypeError("immutable gas table")
            return super().rename(*args, **kwargs)

    _ImmutableGasFrame.__module__ = __name__
    _ImmutableGasFrame.__qualname__ = "_ImmutableGasFrame"
    _immutable_gas_frame_type.cls = _ImmutableGasFrame
    return _ImmutableGasFrame


def _freeze_gas_table_blocks(table: "pd.DataFrame") -> None:
    """Mark stored numpy blocks read-only.

    Copy-on-write updates an owned block in place and does not replace the
    manager, so refusing ``_mgr`` assignment leaves ``loc`` cell writes live.
    """
    for block in table._mgr.blocks:
        values = block.values
        if not isinstance(values, np.ndarray):
            raise TypeError(
                "immutable gas table cannot freeze "
                f"{type(values).__name__} values"
            )
        values.flags.writeable = False


@dataclass(frozen=True)
class _GasRow(MappingABC[str, Any]):
    name: str
    cells: Mapping[str, Any]
    validity: dict[str, Any] | None

    def __getitem__(self, key: str) -> Any:
        return self.cells[key]

    def __iter__(self):
        return iter(self.cells)

    def __len__(self) -> int:
        return len(self.cells)


class _GasIntervals(dict[str, tuple[np.ndarray, np.ndarray, tuple[_GasRow, ...]]]):
    """Per-species bounds and corresponding rows in input order."""


# DataFrames are unhashable. Locked frames keep their index alive, and only
# identical canonical tables share it. The public digest normalizes signed
# zero and row order, so use exact binary64 bytes and ordered text instead.
_INTERVALS_BY_CONTENT: WeakValueDictionary[tuple, _GasIntervals] = WeakValueDictionary()


def _gas_intervals(table: pd.DataFrame, phase: str) -> _GasIntervals:
    key = (phase, tuple(table.index), tuple(
        (column, tuple(values) if values.dtype == object else values.to_numpy(copy=False).tobytes())
        for column, values in table.items()
    ))
    cached = _INTERVALS_BY_CONTENT.get(key)
    if cached is not None:
        return cached
    groups: dict[str, list[_GasRow]] = {}
    for species, row in table.iterrows():
        validity = _source_validity_for_row(species, row, phase=phase)
        groups.setdefault(species, []).append(_GasRow(
            species, MappingProxyType(row.to_dict()), validity,
        ))
    intervals = _GasIntervals()
    for species, rows in groups.items():
        starts = np.array([row["T_min"] for row in rows])
        ends = np.array([row["T_max"] for row in rows])
        starts.flags.writeable = ends.flags.writeable = False
        intervals[species] = starts, ends, tuple(rows)
    _INTERVALS_BY_CONTENT[key] = intervals
    return intervals


def _lock_gas_table(table: pd.DataFrame, intervals: _GasIntervals) -> pd.DataFrame:
    """Return a deep copy that cannot diverge from its digest or interval index."""
    frame = _immutable_gas_frame_type()(table).copy(deep=True)
    _freeze_gas_table_blocks(frame)
    frame._intervals = intervals
    frame._locked = True
    return frame


@dataclass(frozen=True)
class ImccGasDatapack:
    """Loaded JANAF + condensate tables and their parsed-content identities.

    ``gas_path`` and ``oxide_path`` are diagnostic source locations; content
    identity is exposed by the table digest properties. Both frames are
    canonicalized once at construction and then locked. In-place edits raise,
    so a stored digest cannot describe different coefficients from the ones
    evaluations read. Use :func:`dataclasses.replace` to create a validated
    pack with changed tables.
    """

    gas_df: pd.DataFrame
    oxide_df: pd.DataFrame
    gas_path: Path
    oxide_path: Path
    _gas_digest: str = field(init=False, repr=False, compare=False)
    _condensate_digest: str = field(init=False, repr=False, compare=False)
    _high_temperature_candidate_notices: Mapping[
        tuple[str, str, float], _HighTemperatureNotice
    ] = field(init=False, repr=False, compare=False)

    def __init__(
        self,
        gas_df: pd.DataFrame,
        oxide_df: pd.DataFrame,
        gas_path: Path,
        oxide_path: Path,
    ) -> None:
        # A second call would write the new tables before validation. If that
        # validation fails, the stored frame no longer matches its digest.
        if hasattr(self, "_gas_digest"):
            raise TypeError("ImccGasDatapack cannot be initialized more than once")
        object.__setattr__(self, "_gas_digest", "")
        object.__setattr__(self, "_condensate_digest", "")
        object.__setattr__(self, "gas_df", gas_df)
        object.__setattr__(self, "oxide_df", oxide_df)
        object.__setattr__(self, "gas_path", gas_path)
        object.__setattr__(self, "oxide_path", oxide_path)
        self.__post_init__()

    def __post_init__(self) -> None:
        gas_df = _canonicalize_gas_table(
            self.gas_df,
            "JANAF gas",
            self.gas_path,
            _GAS_TABLE_SCHEMA,
            _GAS_NUMERIC_COLUMNS,
            _GAS_TEXT_COLUMNS,
        )
        oxide_df = _canonicalize_gas_table(
            self.oxide_df,
            "condensate",
            self.oxide_path,
            _CONDENSATE_TABLE_SCHEMA,
            _CONDENSATE_NUMERIC_COLUMNS,
            _CONDENSATE_TEXT_COLUMNS,
        )
        gas_intervals = _gas_intervals(gas_df, "g")
        oxide_intervals = _gas_intervals(oxide_df, "l")
        candidate_notices = {
            **_high_temperature_candidate_notice_records(
                gas_df, "JANAF gas", self.gas_path, phase="g"
            ),
            **_high_temperature_candidate_notice_records(
                oxide_df, "condensate", self.oxide_path, phase="l"
            ),
        }
        gas_df = _lock_gas_table(gas_df, gas_intervals)
        oxide_df = _lock_gas_table(oxide_df, oxide_intervals)
        object.__setattr__(
            self,
            "_high_temperature_candidate_notices",
            MappingProxyType(candidate_notices),
        )
        object.__setattr__(self, "_gas_digest", _gas_table_digest("gas", gas_df))
        object.__setattr__(
            self, "_condensate_digest", _gas_table_digest("condensate", oxide_df)
        )
        object.__setattr__(self, "gas_df", gas_df)
        object.__setattr__(self, "oxide_df", oxide_df)

    @property
    def gas_table_digest(self) -> str:
        return self._gas_digest

    @property
    def condensate_table_digest(self) -> str:
        return self._condensate_digest


def load_gas_datapack(
    gas_path: str | Path | None = None,
    oxide_path: str | Path | None = None,
) -> ImccGasDatapack:
    """Load the JANAF gas and condensate-oxide thermodynamic tables.

    With no arguments the packaged tables are opened through
    :mod:`importlib.resources`.  Setting ``OPENIMCC_VAPOROCK_ROOT`` selects
    the matching VapoRock file for any path that was not passed explicitly,
    and warns once with :class:`ImccGasSourceOverrideWarning` because those
    files replace the packaged tables.  Passing both ``gas_path`` and
    ``oxide_path`` uses those files and does not warn.  Both files are
    read-only.
    """
    pd = _pandas()

    # Resolved lazily: an unconfigured install must fail with a typed refusal
    # at CALL time, not at import time, or `import openimcc.gas` breaks for
    # everyone who only wanted the species constants.  The override notice is
    # emitted before either file is opened so a missing checkout is not silent.
    override = os.environ.get(_VAPOROCK_ENV_VAR)
    if override and (gas_path is None or oxide_path is None):
        warnings.warn(
            ImccGasSourceOverrideWarning(
                f"{_VAPOROCK_ENV_VAR}={override} replaces the packaged gas tables"
            ),
            stacklevel=2,
        )
    notice_messages = []
    if gas_path is not None:
        gas_source = Path(gas_path)
        gas_header_source = gas_source
        gas_display_path = gas_source
        gas_df = pd.read_csv(gas_source)
    elif os.environ.get(_VAPOROCK_ENV_VAR):
        gas_source = _vaporock_root() / _GAS_TABLE_RELPATH
        gas_header_source = gas_source
        gas_display_path = gas_source
        gas_df = pd.read_csv(gas_source)
    else:
        gas_resource = _packaged_resource(_PACKAGED_GAS_NAME)
        gas_header_source = gas_resource
        gas_display_path = _packaged_database_path(_PACKAGED_GAS_NAME)
        with gas_resource.open("rb") as handle:
            gas_df = pd.read_csv(handle)
    if "species_name" not in gas_df.columns:
        raise ImccGasSpeciesNotFoundError(
            f"JANAF gas database {gas_display_path} missing 'species_name' column"
        )
    gas_df, gas_notice = _drop_unnamed_columns(
        gas_df, gas_header_source, gas_display_path
    )
    if gas_notice:
        notice_messages.append(gas_notice)
    gas_df = gas_df.set_index("species_name")

    if oxide_path is not None:
        oxide_source = Path(oxide_path)
        oxide_header_source = oxide_source
        oxide_display_path = oxide_source
        oxide_df = pd.read_csv(oxide_source)
    elif os.environ.get(_VAPOROCK_ENV_VAR):
        oxide_source = _vaporock_root() / _CONDENSATE_TABLE_RELPATH
        if not oxide_source.is_file():
            raise ImccGasDataUnavailableError(
                f"{_VAPOROCK_ENV_VAR}={os.environ[_VAPOROCK_ENV_VAR]!r} does not contain "
                f"{_CONDENSATE_TABLE_RELPATH}"
            )
        oxide_header_source = oxide_source
        oxide_display_path = oxide_source
        oxide_df = pd.read_csv(oxide_source)
    else:
        oxide_resource = _packaged_resource(_PACKAGED_CONDENSATE_NAME)
        oxide_header_source = oxide_resource
        oxide_display_path = _packaged_database_path(_PACKAGED_CONDENSATE_NAME)
        with oxide_resource.open("rb") as handle:
            oxide_df = pd.read_csv(handle)
    oxide_df, oxide_notice = _drop_unnamed_columns(
        oxide_df, oxide_header_source, oxide_display_path
    )
    if oxide_notice:
        notice_messages.append(oxide_notice)
    if notice_messages:
        warnings.warn(
            ImccGasIngestionWarning("; ".join(notice_messages)), stacklevel=2
        )
    if "species_name" not in oxide_df.columns:
        raise ImccGasSpeciesNotFoundError(
            f"condensate database {oxide_display_path} missing 'species_name' column"
        )
    oxide_df = oxide_df.set_index("species_name")

    return ImccGasDatapack(
        gas_df=gas_df,
        oxide_df=oxide_df,
        gas_path=gas_display_path,
        oxide_path=oxide_display_path,
    )


def _select_gas_datapack(
    datapack: ImccGasDatapack | None, profile: str | Profile | None
) -> tuple[ImccGasDatapack, str | None, Profile | None]:
    if profile is None:
        if datapack is None:
            raise TypeError("datapack is required unless profile is specified")
        return datapack, None, None
    from openimcc.profiles import ProfileConflictError, _resolve_profile

    if datapack is not None:
        raise ProfileConflictError(
            "profile cannot be combined with an explicit gas datapack"
        )
    selected = _resolve_profile(profile)
    return selected.gas_datapack, selected.name, selected


def _gas_result_identity(
    datapack: ImccGasDatapack, profile_name: str | None
) -> tuple[str | None, str, str] | None:
    gas_digest = getattr(datapack, "gas_table_digest", None)
    condensate_digest = getattr(datapack, "condensate_table_digest", None)
    if not isinstance(gas_digest, str) or not isinstance(condensate_digest, str):
        return None
    return profile_name, gas_digest, condensate_digest


# --------------------------------------------------------------------------- #
# G(T) evaluation
# --------------------------------------------------------------------------- #


def _thermochemistry_value(value: float, row_name: str, temperature_K: float) -> float:
    try:
        finite = math.isfinite(float(value))
    except (OverflowError, TypeError, ValueError):
        finite = False
    if not finite:
        raise ImccGasEquilibriumRangeError(
            f"thermochemistry for {row_name} is outside the finite range at T={temperature_K} K"
        )
    return value


def _janaf_gibbs(T: float, row: Mapping[str, Any] | pd.Series) -> float:
    """Return G°(T) in J/mol for a JANAF gas species from Shomate coefficients.

    Derivation
    ----------
    Premise: the packaged and explicit-override gas CSVs store NIST Shomate
    coefficients in columns A–H with ``t = T/1000`` (T in K). This function
    uses A–G only, matching the historical ``_janaf_dH`` / ``_janaf_S`` /
    ``_janaf_G`` implementation. It is not the NASA Glenn seven-coefficient
    family (NASA/TP-2002-211556), which
    writes ``Cp°/R``, ``H°/(RT)``, and ``S°/R`` as polynomials in T (K) with
    integration constants ``a1…a7``.

    NIST WebBook Shomate enthalpy includes a ``− H`` term so that
    ``H°(T) − H°_298.15`` is ~0 at 298.15 K on a segment that covers 298.15 K.
    The source transcription omits that ``− H`` term because the F offset
    already reproduces the LAMOR/JANAF scale. This function follows that
    transcription:

        dH(t) = A t + B/2 t^2 + C/3 t^3 + D/4 t^4 − E/t + F        (kJ/mol)
        S(t)  = A ln(t) + B t + C/2 t^2 + D/3 t^3 − E/(2 t^2) + G  (J/mol/K)
        G°(T) = dH(t) * 1000 − T * S(t)                            (J/mol)

    Column H is present on the CSV row and is unused here. Reference state
    on the gas table is ideal gas at 1 bar, elements in their 298 K
    standard states, so those baselines cancel in a reaction ΔG° assembled
    from these rows.

    Unit check: dH in kJ/mol * 1000 → J/mol; T * S (K * J/mol/K) → J/mol.
    Sanity (in-domain): the packaged O2(g) row at T = 2000 K gives
    G° ≈ −478320.38 J/mol. Sign is negative; −T S dominates
    (S ≈ 268.75 J/mol/K, T S ≈ 537.5 kJ/mol). 298.15 K is below the packaged
    fit's T_min = 1500 K, so this function does not claim a 298.15 K JANAF match
    from these coefficients.
    """
    row_name = str(row.get("species_name") or "thermochemistry row")
    try:
        t = T / 1000.0
        dH = (
            row["A"] * t
            + row["B"] / 2.0 * t**2
            + row["C"] / 3.0 * t**3
            + row["D"] / 4.0 * t**4
            - row["E"] / t
            + row["F"]
        )
        S = (
            row["A"] * np.log(t)
            + row["B"] * t
            + row["C"] / 2.0 * t**2
            + row["D"] / 3.0 * t**3
            - row["E"] / 2.0 / t**2
            + row["G"]
        )
        gibbs = dH * 1000.0 - T * S
    except (ArithmeticError, ValueError) as exc:
        raise ImccGasEquilibriumRangeError(
            f"thermochemistry for {row_name} is outside the finite range at T={T} K; "
            f"{type(exc).__name__}: {exc}"
        ) from exc
    return _thermochemistry_value(gibbs, row_name, T)


def _janaf_enthalpy(T: float, row: Mapping[str, Any] | pd.Series) -> float:
    """Return Shomate H°(T) for a JANAF gas row, in J/mol.

    Premise: ``dG°/dT=-S°`` and ``G°=H°-T*S°``, so ``H°=G°+T*S°``.
    Algebra: substitution of the row's Shomate H and S primitives reduces
    ``G°+T*S°`` to ``A*t+B*t²/2+C*t³/3+D*t⁴/4-E/t+F`` kJ/mol, where
    ``t=T/1000``. Units: multiply that primitive by 1000 to return J/mol.
    Sanity: the packaged O2(g) row gives about 59.2 kJ/mol at 2000 K.
    """
    t = T / 1000.0
    return _thermochemistry_value(
        (
            row["A"] * t
            + row["B"] / 2.0 * t**2
            + row["C"] / 3.0 * t**3
            + row["D"] / 4.0 * t**4
            - row["E"] / t
            + row["F"]
        ) * 1000.0,
        str(row.get("species_name") or "thermochemistry row"),
        T,
    )


def _lamor_gibbs(T: float, row: Mapping[str, Any] | pd.Series) -> float:
    """Return G°(T) in J/mol for a LAMOR condensate species.

    Derivation
    ----------
    The packaged condensate table (LAMOR / JANAF fits) stores a 5-coefficient
    polynomial fit plus ΔH°298/R.  With τ = T/1000 K:

        poly(τ) = dG_A + dG_B τ + dG_C τ^2 + dG_D τ^3 + dG_E τ^4
        G°(T) = -R T poly(τ) + R ΔH°298 * 1000

    The polynomial term captures the temperature dependence of ΔG°/R/T; the
    dH298 term anchors the absolute scale.  Result is the standard Gibbs energy
    of the condensed oxide in J/mol, sharing the same elemental reference as the
    JANAF gas table, so reaction ΔG° is reference-state-consistent.

    Unit check: R*T*dimensionless -> J/mol; R*ΔH°298*1000 -> J/mol.
    Sanity case: for a species with ΔH°298=0 and zero polynomial, G°(T)=0 at all T
    (the reference itself).
    """
    A = row["dG_A"]
    B = row["dG_B"]
    C = row["dG_C"]
    D = row["dG_D"]
    E = row["dG_E"]
    dH298 = row["dH298_R"]
    row_name = str(row.get("species_name") or "condensate")

    try:
        G_coefs = np.array([A, B, C, D, E])
        G_scale = np.array([1.0, 1e3, 1e6, 1e9, 1e12])
        G_poly_coefs = (G_coefs / G_scale)[::-1]
        gibbs = -R_J_MOL_K * T * np.polyval(G_poly_coefs, T) + R_J_MOL_K * dH298 * 1000.0
    except (ArithmeticError, ValueError) as exc:
        raise ImccGasEquilibriumRangeError(
            f"thermochemistry for {row_name} is outside the finite range at T={T} K"
        ) from exc
    return _thermochemistry_value(gibbs, row_name, T)


def _lamor_enthalpy(T: float, row: Mapping[str, Any] | pd.Series) -> float:
    """Return H°(T) from the LAMOR Gibbs polynomial, in J/mol.

    Premise: ``dG°/dT=-S°`` and ``H°=G°+T*S°``. Algebra: for
    ``G°=R*ΔH°298*1000-RT*φ(T/1000)``, Gibbs-Helmholtz gives
    ``H°=R*ΔH°298*1000+R*T²*dφ/dT``; the expression below evaluates that derivative.
    Units: both terms are J/mol. Sanity: zero
    polynomial coefficients and zero ``ΔH°298/R`` return 0 J/mol at any T.
    """
    tau = T / 1000.0
    derivative = (
        row["dG_B"]
        + 2.0 * row["dG_C"] * tau
        + 3.0 * row["dG_D"] * tau**2
        + 4.0 * row["dG_E"] * tau**3
    ) / 1000.0
    return _thermochemistry_value(
        R_J_MOL_K * row["dH298_R"] * 1000.0
        + R_J_MOL_K * T**2 * derivative,
        str(row.get("species_name") or "condensate"),
        T,
    )


def _outside_interval_flag(
    row_name: str, T: float, row: pd.Series | _GasRow, *, label: str = "G(T)"
) -> str | None:
    low = float(row["T_min"])
    high = float(row["T_max"])
    if T < low or T > high:
        return (
            f"T={T} K outside declared {label} interval for {row_name!r} "
            f"[{low:g}, {high:g}] K"
        )
    return None


def _high_temperature_candidate_notice_flag(
    notice: _HighTemperatureNotice, T: float
) -> str:
    if isinstance(notice, _HighTemperatureLegacyNotice):
        if notice.kind == "bridge":
            return (
                "rough high-temperature extension above 3000 K: Cp continued "
                f"from the reference row to its CEA bridge point, then from NASA CEA {notice.source}; "
                "anchored at 3000 K; not validated"
            )
        if notice.kind == "constant_cp":
            return (
                "rough high-temperature extension above 3000 K: FeO(l) Cp held "
                "constant from the current reference row; anchored at 3000 K; "
                "not validated"
            )
        return (
            "rough high-temperature extension above 3000 K: Cp shape from NASA "
            f"CEA {notice.source} anchored at 3000 K; not validated"
        )
    tier = notice.tier
    dg = notice.dg_kj_mol
    band = notice.band_dex
    limit = notice.limit_K
    if notice.basis == "unavailable":
        return (
            "high-temperature extension, rough: no paired-source "
            "comparison is available above 3000 K"
        )
    if notice.basis == "internal":
        return (
            "high-temperature extension, rough: internal diagnostic "
            f"maximum spread is {dg:g} kJ/mol (maximum pressure band "
            f"±{band:g} dex) over the reported comparison range; no "
            "independent source comparison is available"
        )
    if tier == "corroborated_calculation" and T <= limit:
        return (
            "high-temperature extension, corroborated by calculation "
            f"over 3000-{limit:g} K: JANAF and Gurvich Cp shapes agree "
            f"within at most {dg:g} kJ/mol (at most ±{band:g} dex) "
            f"over that range; anchored at 3000 K"
        )
    if tier == "corroborated_calculation":
        return (
            f"high-temperature extension, rough beyond {limit:g} K: "
            f"maximum corroborated spread over 3000-{limit:g} K was "
            f"{dg:g} kJ/mol (maximum pressure band ±{band:g} dex)"
        )
    return (
        f"high-temperature extension, rough above {limit:g} K: sources "
        f"diverge by up to {dg:g} kJ/mol (maximum pressure band "
        f"±{band:g} dex) over the reported comparison range"
    )


_PACKAGED_REDOX_FEO_FIT = object()


def _source_model_flag(
    row_name: str,
    T: float,
    row: pd.Series | _GasRow,
    *,
    phase: str,
    candidate_notices: Mapping[
        tuple[str, str, float], _HighTemperatureNotice
    ] | None = None,
    redox_pack: Any = _PACKAGED_REDOX_FEO_FIT,
) -> str | None:
    """Name a selected row's coverage construction or upper-tail continuation."""
    source_ref = str(row.get("Ref", ""))
    if T > 3000.0:
        notice_key = (phase, row_name, float(row["T_min"]))
        notice = (
            candidate_notices.get(notice_key)
            if candidate_notices is not None
            else None
        )
        if notice is not None:
            return _high_temperature_candidate_notice_flag(notice, T)
    validity = _source_validity_for_row(row_name, row, phase=phase)
    if row_name == "FeO(l)" and phase == "l":
        selected_fit = _selected_redox_feo_fit(redox_pack)
        if selected_fit is not None:
            fit_range, fit_row = selected_fit
            # Ref is provenance; the coefficients identify whether this fit applies.
            if all(float(row[column]) == value for column, value in fit_row):
                status = liquid_reference_authority(row_name, T)
                if status.authority is LiquidReferenceAuthority.EXTRAPOLATED:
                    low, high = status.certified_T_K or fit_range
                    return (
                        f"{row_name} uses the D&G/Masson correction extrapolated "
                        f"outside its {low:g}-{high:g} K fit range "
                        f"(Ref={source_ref})"
                    )
    if validity is None:
        return None
    method = str(validity["method"])
    fit_range = validity.get("source_fit_range_K") or validity["T_range_K"]
    if method == "constructed_from_vapor_pressure_and_condensed_function":
        # Premise: Smith et al. (1952), pp. 4964-4966, measured Re2O7 vapor
        # pressures; the fitted maximum absolute residual is 0.131480 dex.
        # From ΔG = -RT ln p, |δG| = R T ln(10) |δlog10 p|. R is J mol^-1 K^-1
        # and T is K, so /1000 converts J mol^-1 to kJ mol^-1; at 550 K this
        # is about 1.4 kJ mol^-1.
        uncertainty_kj = (
            R_J_MOL_K * math.log(10.0) * T * 0.131479893726766 / 1000.0
        )
        measured_range = (
            f"{float(fit_range[0]):g}-{float(fit_range[1]):g} K"
        )
        return (
            "constructed Re2O7(g) from Smith 1952 measured vapor pressure and "
            f"B677 condensed functions over {measured_range}; maximum log-pressure "
            "fit scatter propagated as "
            f"±{uncertainty_kj:.1f} kJ/mol at {T:g} K"
        )
    if method == "constructed_from_equilibrium_and_condensed_function":
        # Premise: Battles et al. (1968), Eq. (10), gives log10(p_atm)=A-B/T
        # with coefficient uncertainties 0.145 dex and 143 K. Propagating
        # |δlog10 p| <= 0.145 + 143/T through ΔG = -RT ln p gives
        # |δG| = R ln(10) (0.145 T + 143 K). With R in J mol^-1 K^-1 and T
        # in K the result is J mol^-1; at 1000 K it is about 5.5 kJ mol^-1.
        uncertainty_kj = R_J_MOL_K * math.log(10.0) * (0.145 * T + 143.0) / 1000.0
        return (
            "constructed Re2O7(g) from Battles vapor-pressure equilibrium measured "
            "at 961-1087 K; B677 Re2O7(l) Cp held above its 700 K limit for the "
            "condensed-function reconstruction; propagated regression coefficient "
            f"band ±{uncertainty_kj:.1f} kJ/mol at {T:g} K"
        )
    if method == "constructed_from_equilibrium_and_condensed_function_with_held_cp_continuation":
        # Use the same Battles et al. (1968), Eq. (10), coefficient bound as
        # above; the held-Cp continuation carries that Gibbs-energy bound.
        uncertainty_kj = R_J_MOL_K * math.log(10.0) * (0.145 * T + 143.0) / 1000.0
        return (
            "constructed Re2O7(g) from Battles vapor-pressure equilibrium measured "
            "at 961-1087 K; held-Cp runtime continuation from 1087 K to 3000 K; "
            "B677 Re2O7(l) Cp held above its 700 K limit for the condensed-function "
            "reconstruction; propagated "
            f"vapor-pressure regression bound ±{uncertainty_kj:.1f} kJ/mol at {T:g} K"
        )
    continuation_limit = validity.get("source_limit_K")
    if (
        validity.get("continuation_kind") != "none"
        and continuation_limit is not None
        and T >= float(continuation_limit)
    ):
        continuation_limit = float(continuation_limit)
        if validity["continuation_kind"] == "liquid_metal":
            return (
                f"{row_name} uses a flagged liquid-metal continuation above the "
                f"{continuation_limit:g} K source limit"
            )
        return (
            f"{row_name} uses a flagged {phase}-phase continuation above the "
            f"{continuation_limit:g} K source limit"
        )
    fusion_temperature = validity.get("fusion_temperature_K")
    if (
        phase == "l"
        and method == "integrated_phase_chain_and_supercooled_liquid"
        and fusion_temperature is not None
        and T < float(fusion_temperature)
    ):
        return (
            f"{row_name} uses the printed constant-Cp liquid branch as a "
            f"supercooled continuation below {float(fusion_temperature):g} K"
        )
    supercooled_segment = validity.get("supercooled_segment_K")
    if (
        phase == "l"
        and method == "fitted"
        and supercooled_segment is not None
    ):
        return (
            f"{row_name} uses the TSIV liquid function as a supercooled branch "
            f"below {float(supercooled_segment[1]):g} K"
        )
    source_table = str(validity.get("display_source_table") or validity.get("table_id") or "")
    if phase == "l" and validity.get("liquid_from_solid"):
        tier = validity.get("tier")
        if tier is None:
            raise ValueError(f"{row_name} liquid_from_solid validity has no estimate tier")
        if not validity.get("cp_extension"):
            if row_name == "K2O(l)" and 1033.0 <= T <= 1093.0:
                return (
                    f"{row_name} uses a tier-{tier} liquid_from_solid construction "
                    f"from {source_table}; a competing 1190 ± 50 K fusion estimate "
                    "leaves the stable phase uncertain in this temperature band"
                )
            return (
                f"{row_name} uses a tier-{tier} liquid_from_solid construction "
                f"from {source_table}"
            )
        limit = float(validity["source_limit_K"])
        if source_table == "TSIV-1603":
            return (
                f"{row_name} uses a tier-{tier} liquid_from_solid construction from "
                f"{source_table}; the central liquid uses the printed 2250 K "
                "node, and the quadratic crystal-Cp extension is its uncertainty bound"
            )
        return (
            f"{row_name} uses a tier-{tier} liquid_from_solid construction from "
            f"{source_table}; its crystal Cp was extended above {limit:g} K "
            "to the estimated fusion temperature"
        )
    source_marker = validity.get("source_marker")
    if (
        phase == "l"
        and source_marker is not None
        # Below the packaged row's own floor the source branch is not
        # tabulated; the outside-interval flag already describes that case.
        and T >= float(row["T_min"])
        and T < source_marker["fusion_temperature_K"]
    ):
        glass_join = source_marker["glass_join_temperature_K"]
        if glass_join is not None and T < glass_join:
            return (
                f"{row_name} uses source-tabulated glass cells below the "
                f"{glass_join:g} K glass/liquid join ({source_marker['table_id']})"
            )
        return (
            f"{row_name} uses a source-tabulated supercooled liquid branch "
            f"below the {source_marker['fusion_temperature_K']:g} K fusion "
            f"marker ({source_marker['table_id']})"
            + (
                "; the stable deposit in the 1033–1093 K process band is crystalline"
                if row_name == "Na2O(l)" and 1033.0 <= T <= 1093.0
                else ""
            )
        )
    if validity.get("cp_extension") and continuation_limit is not None and T > float(continuation_limit):
        limit = float(continuation_limit)
        return (
            f"{row_name} uses a labelled constant-Cp continuation above "
            f"{limit:g} K from {source_table}"
        )
    return None


def _continuation_info(
    row_name: str,
    T: float,
    row: pd.Series | _GasRow,
    *,
    phase: str,
    candidate_notices: Mapping[
        tuple[str, str, float], _HighTemperatureNotice
    ] | None = None,
    redox_pack: Any = _PACKAGED_REDOX_FEO_FIT,
) -> tuple[str | None, tuple[str, ...]]:
    """Return the continuation label and flags shared by both public APIs."""
    validity = _source_validity_for_row(row_name, row, phase=phase)
    if phase == "l" and validity and validity.get("supercooled_continuation"):
        source_table = str(validity.get("table_id") or "")
        source_name = (
            "NASA Glenn card" if source_table.startswith("NG-") else "JANAF"
        )
        hypothetical = row_name in {
            "CaO(l)", "MgO(l)", "SiO2(l)", "Al2O3(l)"
        }
        label = (
            f"{row_name} uses a labelled constant-Cp supercooled-liquid "
            f"continuation from {source_name} {source_table}"
            + (
                "; this is a hypothetical reference, not a prediction of a "
                "liquid condensate"
                if hypothetical else ""
            )
        )
        return label, (label,)

    source_flag = _source_model_flag(
        row_name,
        T,
        row,
        phase=phase,
        candidate_notices=candidate_notices,
        redox_pack=redox_pack,
    )
    label = source_flag

    supercooled_flag = (
        _supercooled_liquid_from_solid_flag(row_name, T, row)
        if phase == "l" else None
    )
    if label is None and supercooled_flag is not None:
        label = supercooled_flag
    outside = T < float(row["T_min"]) or T > float(row["T_max"])
    if label is None and outside:
        label = "Shomate fit continued" if phase == "g" else "Gibbs fit continued"

    flags = tuple(flag for flag in (source_flag, supercooled_flag) if flag)
    return label, flags


def _liquid_reference_flags(
    species: str,
    T: float,
    source_flags: list[str],
    *,
    selected_row: pd.Series | _GasRow,
    channel: str,
    composition_wt_pct: Mapping[str, float] | None,
    statuses: dict[str, CertificationStatus],
) -> list[str]:
    """Apply authority only when it was assessed for the selected source row."""
    composition = None
    if composition_wt_pct is not None:
        composition = {
            f"{oxide}_wt_pct": value
            for oxide, value in composition_wt_pct.items()
        }
    validity = _source_validity_for_row(species, selected_row, phase="l")
    selected_source_id = (
        str(validity["table_id"])
        if validity is not None and validity.get("table_id")
        else str(selected_row.get("Ref", ""))
    )
    status = liquid_reference_authority(
        species,
        T,
        composition,
        selected_source_id=selected_source_id,
    )
    if status is None:
        return source_flags
    statuses[channel] = status
    scope_unresolved = bool(status.composition_scope) and not status.scope_applied
    if (
        status.authority in {
            LiquidReferenceAuthority.CERTIFIED,
            LiquidReferenceAuthority.CORROBORATED_CALCULATION,
        }
        and not scope_unresolved
    ):
        return []
    band_text = (
        f"; band ±{status.band_value:g} {status.band_unit}"
        if status.band_value is not None else ""
    )
    if source_flags:
        return [flag + band_text for flag in source_flags]
    reason = status.reason
    prefix = f"{species} liquid reference is extrapolated"
    if scope_unresolved:
        reason = "composition scope was not evaluated"
        prefix = f"{species} liquid-reference scope is unresolved"
    return [
        f"{prefix}: {reason}{band_text}"
    ]


def _source_validity_for_row(
    row_name: str, row: pd.Series | _GasRow, *, phase: str
) -> dict[str, Any] | None:
    if isinstance(row, _GasRow):
        return row.validity
    required = (*_SOURCE_VALIDITY_TEXT_COLUMNS, *_SOURCE_VALIDITY_NUMERIC_COLUMNS)
    if any(column not in row.index for column in required):
        raise ImccGasValidityMetadataError(
            f"{row_name} {phase}-phase row lacks typed source-validity columns"
        )
    kind = str(row["validity_kind"])
    boolean_values = {
        column: str(row[column]).casefold()
        for column in ("cp_extension", "source_liquid_marker", "supercooled_continuation")
    }
    if kind not in {"none", "coverage"} or any(
        value not in {"true", "false"} for value in boolean_values.values()
    ):
        raise ImccGasValidityMetadataError(
            f"{row_name} {phase}-phase row has invalid typed source-validity values"
        )
    try:
        values = {column: float(row[column]) for column in _SOURCE_VALIDITY_NUMERIC_COLUMNS}
    except (TypeError, ValueError) as exc:
        raise ImccGasValidityMetadataError(
            f"{row_name} {phase}-phase row has incomplete typed source-validity values"
        ) from exc
    if not all(math.isfinite(value) for value in values.values()):
        raise ImccGasValidityMetadataError(
            f"{row_name} {phase}-phase row has non-finite typed source-validity values"
        )
    method = str(row["construction_method"])
    table_id = str(row["table_id"])
    source_label = str(row["source_label"])
    continuation_kind = str(row["continuation_kind"])
    has_typed_facts = (
        method != "none"
        or table_id != "none"
        or source_label != "none"
        or continuation_kind != "none"
        or any(value == "true" for value in boolean_values.values())
        or any(value != 0.0 for value in values.values())
    )
    expected_kind = "coverage" if has_typed_facts else "none"
    if kind != expected_kind:
        raise ImccGasValidityMetadataError(
            f"{row_name} {phase}-phase validity_kind {kind!r} contradicts "
            f"its typed source-validity facts (expected {expected_kind!r})"
        )
    if kind == "none":
        return None
    if (
        method in {"", "none"}
        or table_id in {"", "none"}
        or source_label in {"", "none"}
        or continuation_kind not in {"none", "phase", "liquid_metal"}
        or values["source_fit_min_K"] > values["source_fit_max_K"]
        or not values["construction_tier"].is_integer()
    ):
        raise ImccGasValidityMetadataError(
            f"{row_name} {phase}-phase row has incomplete typed source-validity facts"
        )
    if boolean_values["source_liquid_marker"] == "true" and not values["fusion_temperature_K"]:
        raise ImccGasValidityMetadataError(
            f"{row_name} {phase}-phase source marker lacks its fusion temperature"
        )
    if (
        (continuation_kind != "none" or boolean_values["cp_extension"] == "true")
        and not values["source_limit_K"]
    ):
        raise ImccGasValidityMetadataError(
            f"{row_name} {phase}-phase continuation lacks its source limit"
        )
    if method in {"liquid_from_solid", "liquid_from_solid_construction"} and not values["construction_tier"]:
        raise ImccGasValidityMetadataError(
            f"{row_name} liquid_from_solid validity lacks its estimate tier"
        )
    return {
        "method": method,
        "source_fit_range_K": [values["source_fit_min_K"], values["source_fit_max_K"]],
        "source_limit_K": values["source_limit_K"] or None,
        "continuation_kind": continuation_kind,
        "fusion_temperature_K": values["fusion_temperature_K"] or None,
        "supercooled_segment_K": (
            [values["supercooled_segment_min_K"], values["supercooled_segment_max_K"]]
            if values["supercooled_segment_max_K"] else None
        ),
        "cp_extension": boolean_values["cp_extension"] == "true",
        "liquid_from_solid": method in {
            "liquid_from_solid", "liquid_from_solid_construction"
        },
        "tier": int(values["construction_tier"]) if values["construction_tier"] else None,
        "table_id": table_id,
        "display_source_table": source_label,
        "source_marker": (
            {
                "table_id": table_id,
                "fusion_temperature_K": values["fusion_temperature_K"],
                "glass_join_temperature_K": values["glass_join_temperature_K"] or None,
            }
            if boolean_values["source_liquid_marker"] == "true" else None
        ),
        "supercooled_continuation": boolean_values["supercooled_continuation"] == "true",
    }


@lru_cache(maxsize=1)
def _packaged_redox_feo_fit() -> tuple[
    tuple[float, float], tuple[tuple[str, float], ...]
]:
    """Return the packaged FeO(l) redox row and its measured fit interval."""
    from openimcc.redox_pack import load_redox_pack

    record = load_redox_pack().content["thermo_species"]["FeO(l)"]
    return _redox_feo_fit(record)


def _selected_redox_feo_fit(
    redox_pack: Any = _PACKAGED_REDOX_FEO_FIT,
) -> tuple[tuple[float, float], tuple[tuple[str, float], ...]] | None:
    """Return selected FeO(l) fit metadata, or packaged default when omitted."""
    if redox_pack is _PACKAGED_REDOX_FEO_FIT:
        return _packaged_redox_feo_fit()
    if redox_pack is None:
        return None
    record = redox_pack.content["thermo_species"]["FeO(l)"]
    return _redox_feo_fit(record)


def _redox_feo_fit(
    record: Mapping[str, Any],
) -> tuple[tuple[float, float], tuple[tuple[str, float], ...]]:
    fit_range = tuple(
        float(value) for value in record["fit_residual"]["temperature_range"]
    )
    fit_columns = ("dH298_R", "dG_A", "dG_B", "dG_C", "dG_D", "dG_E")
    fit_row = tuple((key, float(record["row"][key])) for key in fit_columns)
    if len(fit_range) != 2:
        raise ValueError("selected redox FeO(l) fit metadata is incomplete")
    return (fit_range[0], fit_range[1]), fit_row


def _derived_source_supercooled_liquid_markers(
    datapack: ImccGasDatapack,
) -> dict[str, dict[str, object]]:
    """Summarize source-liquid marker facts already stored on condensate rows."""
    derived = {}
    for species, rows in datapack.oxide_df.groupby(level=0, sort=False):
        species_rows = [rows] if getattr(rows, "ndim", 1) == 1 else [
            row for _, row in rows.iterrows()
        ]
        for row in species_rows:
            validity = _source_validity_for_row(str(species), row, phase="l")
            marker = validity.get("source_marker") if validity else None
            if marker is not None and float(row["T_min"]) < marker["fusion_temperature_K"]:
                derived[str(species)] = marker
                break
    return derived


def _supercooled_liquid_from_solid_flag(
    row_name: str, T: float, row: pd.Series | _GasRow
) -> str | None:
    """Flag a constructed liquid below its measured or selected fusion point."""
    validity = _source_validity_for_row(row_name, row, phase="l")
    fusion_temperature = validity.get("fusion_temperature_K") if validity else None
    if (
        not validity
        or not validity.get("liquid_from_solid")
        or fusion_temperature is None
        or T >= float(fusion_temperature)
    ):
        return None
    return (
        f"{row_name} uses a supercooled liquid_from_solid branch below "
        f"the {float(fusion_temperature):g} K fusion temperature"
    )


def _source_table_identifier(source_ref: str) -> str:
    """Remove runtime construction suffixes while retaining the source ID."""
    base_ref = _SOURCE_CP_EXTENSION_RE.sub("", source_ref)
    match = _LIQUID_FROM_SOLID_REF_RE.fullmatch(base_ref)
    if match is not None:
        return match["source"]
    base = _SOURCE_CP_EXTENSION_RE.sub("", source_ref)
    return base.removesuffix("-LFS").removesuffix(_SUPERCOOLED_EXTENSION_REF_SUFFIX)


# Continuation tails stored on a packaged Ref. They are not a new table.
_REF_CONTINUATION_RE = re.compile(
    r"-(?:CONT|LOW|SC)-[0-9]+(?:\.[0-9]+)?$"
)


def _ref_continues_table(source_ref: str, table_id: str) -> bool:
    base = _REF_CONTINUATION_RE.sub("", source_ref)
    return base == table_id and base != source_ref


@lru_cache(maxsize=1)
def _packaged_condensate_ref_pairs() -> frozenset[tuple[str, str]]:
    """Shipped ``(species_name, Ref)`` pairs. Not the environment override."""
    resource = _packaged_resource(_PACKAGED_CONDENSATE_NAME)
    with resource.open("r", encoding="utf-8-sig", newline="") as handle:
        return frozenset(
            (row["species_name"], row["Ref"]) for row in csv.DictReader(handle)
        )


def _other_phase_carries_mapped_table(
    oxide_df: pd.DataFrame, species: str, phase: str, mapped: str
) -> bool:
    for other in ("l", "cr"):
        if other == phase:
            continue
        name = f"{species}({other})"
        if name not in oxide_df.index:
            continue
        refs = oxide_df.loc[name, "Ref"]
        values = [refs] if isinstance(refs, str) else list(refs)
        for value in values:
            text = str(value)
            if text == mapped or _ref_continues_table(text, mapped):
                return True
    return False


def _condensate_source_table_id(
    species: str, phase: str, source_ref: str, oxide_df: pd.DataFrame
) -> str | None:
    """Cite a condensate row the earlier Ref arms did not name.

    ``_OXIDE_SOURCE_TABLE_IDS`` is one id per species. A Ref that is that id,
    a continuation of it, or a packaged alias (``JANAF``, ``LFS[...]``) keeps
    the map. A packaged Ref that belongs to the other phase is cited as
    itself. Any other Ref on a mapped species is refused, so a caller-supplied
    row cannot inherit the packaged table id.
    """
    # The opt-in high-cristobalite table carries its JANAF phase reference here.
    if species == "SiO2" and phase == "cr" and source_ref == "O-035":
        return source_ref
    mapped = _OXIDE_SOURCE_TABLE_IDS.get(species)
    if source_ref == "JANAF" and species == "FeO":
        return "Fe-019"
    if source_ref == "JANAF":
        return mapped
    if source_ref.startswith("LFS["):
        return mapped or _source_table_identifier(source_ref)
    if mapped is not None and (
        source_ref == mapped or _ref_continues_table(source_ref, mapped)
    ):
        return mapped
    row_name = f"{species}({phase})"
    packaged = (row_name, source_ref) in _packaged_condensate_ref_pairs()
    if not packaged and mapped is not None:
        raise ImccGasUnrecognizedSourceError(
            f"unrecognised condensate reference {source_ref!r} for {row_name}"
        )
    if mapped is None:
        return source_ref or None
    if _other_phase_carries_mapped_table(oxide_df, species, phase, mapped):
        return source_ref
    return mapped


def _nearest_interval_row(
    df: pd.DataFrame, species: str, T: float, allow_extrapolation: bool = False
) -> pd.Series | _GasRow:
    """Select one thermodynamic interval for ``species`` at temperature ``T``.

    Selection inside this function: among rows with ``T_min <= T``, take the
    one with the largest ``T_min``. If every ``T_min`` is ``> T``, take the
    row with the smallest ``T_min``: the interval nearest to ``T``, because
    low-temperature intervals are appended after the rows they extend. Tied
    ``T_min`` values are refused. Then,
    unless ``allow_extrapolation=True``, raise
    ``ImccGasTemperatureOutsideDomainError`` when ``T`` is outside that
    selected row's ``[T_min, T_max]``. That strict-mode refusal is the V2
    refusal-semantics contract in the IMCC-SF04 spec §2.

    This is not legacy VapoRock ``_calc_gibbs_species_JANAF_singleT`` interval
    parity. That path, after replacing the lowest ``T_min`` with 0 and the
    highest ``T_max`` with 1e8, masks with ``(T > T_min) & (T <= T_max)``.
    At a shared breakpoint ``T = T_max(i) = T_min(i+1)`` that mask selects
    the lower interval; this function selects the upper interval. On the
    current ``JANAF-vapor-data-full.csv`` those shared breakpoints include
    AlO 2000 K, AlO2 1000 K, K 1800 K, Mg 2200 K, O2 2000 K, and SiO 1100 K.
    """
    # Only validated, locked tables own an index. Mutable frames used by
    # table builders must reflect edits immediately.
    intervals = df.__dict__.get("_intervals")
    if intervals is None:
        rows = df.loc[df.index == species]
        missing = rows.empty
    else:
        missing = species not in intervals
    if missing:
        raise ImccGasSpeciesNotFoundError(
            f"no JANAF G(T) row for gas species {species!r}"
        )
    if intervals is None:
        t_mins = rows["T_min"].to_numpy(copy=False)
        t_maxs = rows["T_max"].to_numpy(copy=False)
    else:
        t_mins, t_maxs, rows = intervals[species]
    # Largest T_min that is <= T; below every T_min, the lowest interval.
    # Masking with -inf rather than multiplying by the boolean mask keeps a
    # valid row whose T_min is 0 from losing to an invalid row (0 * False == 0).
    valid = t_mins <= T
    if np.any(valid):
        idx = int(np.argmax(np.where(valid, t_mins, -np.inf)))
    else:
        idx = int(np.argmin(t_mins))
    selected = rows.iloc[idx] if intervals is None else rows[idx]
    if not allow_extrapolation and (T < t_mins[idx] or T > t_maxs[idx]):
        raise ImccGasTemperatureOutsideDomainError(
            f"T={T} K outside declared G(T) interval for {species!r} "
            f"[{selected['T_min']}, {selected['T_max']}] K",
            declared_interval_K=(
                float(selected["T_min"]), float(selected["T_max"])
            ),
            species=species,
            source_row_id=str(selected["Ref"]),
        )
    return selected


def _oxide_row_for_T(
    df: pd.DataFrame, oxide: str, T: float, allow_extrapolation: bool = False
) -> pd.Series | _GasRow:
    """Select the condensate interval closest to T, refusing extrapolation by default."""
    if oxide not in df.index:
        raise ImccGasSpeciesNotFoundError(
            f"no condensate G(T) row for oxide {oxide!r}"
        )
    return _nearest_interval_row(df, oxide, T, allow_extrapolation)


def _equilibrium_range_message(exponent: float) -> str:
    try:
        shown: object = float(exponent)
    except (TypeError, ValueError, OverflowError):
        shown = exponent
    return f"equilibrium constant is not a finite float for exp({shown!r})"


def _finite_equilibrium_exp(exponent: float) -> np.floating:
    """Return ``exp(exponent)`` for one dimensionless equilibrium argument.

    Call sites already use ``np.exp``. Keeping that function leaves in-range
    values bit-identical. Overflow and invalid results become a typed refusal.
    Underflow to 0 is the K→0 limit and is kept.
    """
    with np.errstate(over="raise", invalid="raise", under="ignore"):
        try:
            value = np.exp(exponent)
        except FloatingPointError as exc:
            raise ImccGasEquilibriumRangeError(
                _equilibrium_range_message(exponent)
            ) from exc
    if not math.isfinite(float(value)):
        raise ImccGasEquilibriumRangeError(_equilibrium_range_message(exponent))
    return value


def _log_mass_action_power(value: float, exponent: float) -> float:
    if exponent == 0.0:
        return 0.0
    if value == 0.0:
        return -math.inf if exponent > 0.0 else math.inf
    return exponent * math.log(float(value))


def _finite_mass_action_pressure(
    direct_calculation: Callable[[], float],
    log_pressure: float,
    species: str,
) -> float:
    direct_error: Exception | None = None
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        try:
            pressure = float(direct_calculation())
        except (OverflowError, ZeroDivisionError) as exc:
            direct_error = exc
        else:
            if math.isfinite(pressure) and pressure > 0.0:
                return pressure
    try:
        pressure = math.exp(log_pressure)
    except (OverflowError, ValueError) as exc:
        cause = direct_error if direct_error is not None else exc
        raise ImccGasEquilibriumRangeError(
            f"mass-action pressure for {species} is outside the finite float range"
        ) from cause
    if not math.isfinite(pressure):
        raise ImccGasEquilibriumRangeError(
            f"mass-action pressure for {species} is outside the finite float range"
        ) from direct_error
    return pressure


def _add_ion_channels(
    values: dict[str, float],
    domain_flags: dict[str, str | None],
    provenance_class: dict[str, str],
    datapack: ImccGasDatapack,
    T: float,
    allow_extrapolation: bool,
) -> None:
    """Append fitted charge channels and close electroneutrality.

    JANAF and NASA CEA gas cards use the same 1-bar ideal-gas standard state.
    JANAF ion formation functions use JANAF's elemental reference states;
    NASA ion cards retain their published functions. D-020 treats e-(g) as a
    monatomic ideal gas and tabulates
    H°(T)-H°(0). Use the printed ion rows with that electron row; do not apply
    the +6.197 kJ/mol conversion some ion-table notes specify for the alternate
    convention that excludes the electron. For M(g) = M+(g) + e-(g),
    K_M = p(M+) p(e-)/p(M), so
    p(M+) = K_M p(M)/p(e-). For A(g) + e-(g) = A-(g),
    K_A = p(A-)/(p(A) p(e-)), so p(A-) = K_A p(A) p(e-).
    Every p here is the dimensionless pressure p/p° (numerically bar because
    p° = 1 bar). Unit check: both K values and each product are dimensionless.
    Electroneutrality gives p(e-) + Σ K_A p(A) p(e-) = Σ K_M p(M)/p(e-),
    hence p(e-) = sqrt(Σ K_M p(M) / (1 + Σ K_A p(A))). With no negative ions
    this reduces to the positive-only square-root closure. The computed
    residual is algebraically zero up to floating-point rounding.
    """
    row_cache: dict[str, tuple[float, pd.Series, str | None]] = {}

    def gibbs(species: str) -> tuple[float, pd.Series, str | None]:
        row_name = f"{species}(g)"
        if row_name not in row_cache:
            row = _nearest_interval_row(
                datapack.gas_df, row_name, T, allow_extrapolation
            )
            _label, continuation_flags = _continuation_info(
                row_name,
                T,
                row,
                phase="g",
                candidate_notices=datapack._high_temperature_candidate_notices,
            )
            outside_flag = _outside_interval_flag(row_name, T, row)
            row_cache[row_name] = (
                _janaf_gibbs(T, row),
                row,
                "; ".join(
                    flag
                    for flag in (outside_flag, *continuation_flags)
                    if flag
                ) or None,
            )
        return row_cache[row_name]

    G_electron, electron_row, electron_flag = gibbs("e-")
    positive: list[
        tuple[str, str, float, tuple[str | None, ...], bool]
    ] = []
    negative: list[
        tuple[str, str, float, tuple[str | None, ...], bool]
    ] = []
    positive_sum = 0.0
    negative_sum = 0.0

    for neutral, ion in _active_ion_pairs(datapack, _GAS_IONIZATION_PAIRS):
        if neutral not in values:
            continue
        G_neutral, neutral_row, neutral_flag = gibbs(neutral)
        G_ion, ion_row, ion_flag = gibbs(ion)
        # Premise: each ideal gas uses p°=1 bar and
        # Z_i°=(kBT/p°)*(2*pi*m_i*kBT/h²)^(3/2)*Q_i*exp(-E_i/kBT).
        # For M -> M+ + e-, Kp=p(M+)p(e-)/(p(M)p°)=Z_+°*Z_e°/Z_M°;
        # neglecting the tiny M+/M mass correction gives
        # Kp=(kBT/p°)*2*(2*pi*m_e*kBT/h²)^(3/2)*(Q_M+/Q_M)*exp(-IE/kBT).
        # The 2 is electron spin. Equivalently,
        # G(M+)+G(e-)-G(M)=IE+RT*ln(Q_M/Q_M+)+G_e,physical, where
        # Z_e°=(kBT/p°)*2*(2*pi*m_e*kBT/h²)^(3/2),
        # G_e,physical=-RT*ln(Z_e°), H_e,physical=5/2 RT, and
        # S_e,physical=R*(ln(Z_e°)+5/2). D-020's shipped electron row uses
        # H_e(298.15 K)=0, so G_e,JANAF=G_e,physical-5/2*R*298.15 K.
        # Constructed NIST-ASD cations add +5/2*R*298.15 K to G(M+); the
        # existing D-020 row stays unchanged. Their closure reproduces the
        # dimensionless 1-bar Saha Kp, including its T^(5/2) translation.
        # Unit check: Kp and ΔG/(RT) are dimensionless. Sanity: the Na+ pilot
        # differs from JANAF by at most 128.537 J/mol and 0.3005% in ion share
        # over 1200-3000 K.
        dG = G_ion + G_electron - G_neutral
        equilibrium = float(_finite_equilibrium_exp(-dG / (R_J_MOL_K * T)))
        positive_sum += equilibrium * values[neutral]
        positive.append(
            (
                neutral,
                ion,
                equilibrium,
                (neutral_flag, ion_flag, electron_flag, domain_flags.get(neutral)),
                _gas_rows_match_packaged(
                    datapack, (neutral_row, ion_row, electron_row)
                ),
            )
        )

    for neutral, ion in _active_ion_pairs(datapack, _GAS_ELECTRON_ATTACHMENTS):
        if neutral not in values:
            continue
        G_neutral, neutral_row, neutral_flag = gibbs(neutral)
        G_ion, ion_row, ion_flag = gibbs(ion)
        # Premise: A + e- = A- uses the same ideal-gas standard state.
        # Algebra: K_A = exp[-(G(A-) - G(A) - G(e-))/(R*T)]. Its partition
        # form is (p°/kBT)*(Z-/2Z0)*(h²/(2*pi*me*kBT))^(3/2)*exp(EA/kBT):
        # p°/kBT is m^-3 and the electron translational factor m^3. It is the
        # inverse cation Saha form, so detailed balance gives K_attach*K_ion=1.
        dG = G_ion - G_neutral - G_electron
        equilibrium = float(_finite_equilibrium_exp(-dG / (R_J_MOL_K * T)))
        negative_sum += equilibrium * values[neutral]
        negative.append(
            (
                neutral,
                ion,
                equilibrium,
                (neutral_flag, ion_flag, electron_flag, domain_flags.get(neutral)),
                _gas_rows_match_packaged(
                    datapack, (neutral_row, ion_row, electron_row)
                ),
            )
        )

    electron_pressure = (
        math.sqrt(positive_sum / (1.0 + negative_sum))
        if positive_sum > 0.0
        else 0.0
    )
    values["e-"] = electron_pressure
    electron_flags = []
    for dependency in (*positive, *negative):
        for composite_flag in dependency[3]:
            if composite_flag:
                for flag in composite_flag.split("; "):
                    if flag and flag not in electron_flags:
                        electron_flags.append(flag)
    domain_flags["e-"] = "; ".join(electron_flags) or None

    def ion_authority(neutral: str, ion: str, rows_match: bool) -> str:
        authorities = [
            _GAS_PROVENANCE_AUTHORITY[ion],
            provenance_class[neutral],
        ]
        if not rows_match:
            authorities.append(_EXTERNAL_DATAPACK_CLASS)
        return _least_gas_authority(authorities)

    electron_authorities = [_GAS_PROVENANCE_AUTHORITY["e-"]]
    if not _gas_rows_match_packaged(datapack, (electron_row,)):
        electron_authorities.append(_EXTERNAL_DATAPACK_CLASS)
    for neutral, ion, equilibrium, _flags, rows_match in (
        *positive,
        *negative,
    ):
        if equilibrium * values[neutral] == 0.0:
            continue
        electron_authorities.append(ion_authority(neutral, ion, rows_match))
    provenance_class["e-"] = _least_gas_authority(electron_authorities)

    for neutral, ion, equilibrium, flags, rows_match in positive:
        values[ion] = (
            equilibrium * values[neutral] / electron_pressure
            if electron_pressure > 0.0
            else 0.0
        )
        domain_flags[ion] = "; ".join(flag for flag in flags if flag) or None
        provenance_class[ion] = ion_authority(neutral, ion, rows_match)

    for neutral, ion, equilibrium, flags, rows_match in negative:
        values[ion] = equilibrium * values[neutral] * electron_pressure
        domain_flags[ion] = "; ".join(flag for flag in flags if flag) or None
        provenance_class[ion] = ion_authority(neutral, ion, rows_match)


def species_thermo(
    species: str,
    phase: Literal["g", "l", "cr"],
    T_K: float,
    datapack: ImccGasDatapack | None = None,
    allow_extrapolation: bool = False,
    polymorph: str | None = None,
) -> SpeciesThermo:
    """Return row-level Cp, S, apparent enthalpy, and runtime apparent G.

    ``species`` is the bare formula (for example ``"FeO"``); ``phase`` is
    ``"g"``, ``"l"`` or ``"cr"``. The active row follows the runtime interval
    selector and temperatures outside its closed interval are refused unless
    ``allow_extrapolation=True``. Gas and liquid continuation follows
    ``evaluate_gas``. For ``(l)``, a condensate row keeps precedence whenever
    it exists; an absent non-parent row falls back to a printed JANAF liquid
    segment and then to one of the packaged Robie–Hemingway liquids. These
    dataset intervals stay strict even when ``allow_extrapolation=True``.
    For ``(cr)``, condensate rows keep precedence wherever
    they cover T. The seven vendored elemental-reference metal cards also fill
    their source interval when a condensate row exists but does not cover T.
    Other shipped crystal datasets remain a fallback only when no condensate
    row exists. Crystal continuations require source-defined phase identity,
    stability range, and solid limit.
    Public service for the supported low-temperature Berman phases starts at
    298.15 K; the named high-temperature polymorphs retain their source-printed
    transition floors. These service bounds do not change the fusion-node
    domain used by declared-assemblage calculations.

    For gas rows, let ``t = T/1000``. Shomate gives
    ``Cp = A + B*t + C*t² + D*t³ + E/t²`` (J mol⁻¹ K⁻¹), with enthalpy
    primitive ``I_H = A*t + B*t²/2 + C*t³/3 + D*t⁴/4 − E/t`` (kJ mol⁻¹)
    and ``S = A*ln(t) + B*t + C*t²/2 + D*t³/3 − E/(2*t²) + G``
    (J mol⁻¹ K⁻¹). The public gas ``H_app`` is ``I_H + F``. F is the selected
    segment's integration constant and is not generally ``dfH298`` when that
    segment does not include 298.15 K. ``G_J_mol`` is the existing runtime
    ``1000*H_app − T*S``; the factor converts H_app from kJ/mol to J/mol.
    ``formation_enthalpy_298_kJ_mol`` uses the source table's tabulated
    298.15 K anchor, independent of the selected segment.

    For condensate rows, ``phi(t) = dG_A + dG_B*t + dG_C*t² + dG_D*t³
    + dG_E*t⁴ = −(G − H298)/(R*T)``. Gibbs–Helmholtz at fixed H298 gives
    ``H−H298 = R*T²*dphi/dT`` and ``S = R*phi + R*T*dphi/dT``; differentiating
    enthalpy gives Cp. The returned apparent enthalpy is
    ``H_app = R*1000*dH298_R + R*T²*dphi/dT`` in J/mol, converted to kJ/mol
    for this field; equivalently its anchor term is ``R*dH298_R`` kJ/mol.
    Here H298 is the source's 298.15 K enthalpy anchored to its stable phase,
    also for a liquid row. In ``t`` form the H−H298, S, and Cp polynomial terms
    are ``R*t²*(B+2*C*t+3*D*t²+4*E*t³)`` kJ/mol,
    ``R*(A+2*B*t+3*C*t²+4*D*t³+5*E*t⁴)`` J/(mol K), and
    ``R*(2*B*t+6*C*t²+12*D*t³+20*E*t⁴)`` J/(mol K). The factors of 1000
    convert the kK anchor and Shomate enthalpy units. A zero polynomial has
    zero Cp, S and H−H298 while G equals H298, a sign/unit sanity check.
    The returned ``derivatives_fit_implied`` flag is true for every condensate
    row: their Cp, S and H_app are implied by differentiating the fitted G
    polynomial. JANAF-fitted condensates fit Phi only. Gas Shomate fits target
    Cp, H and S directly, so their flag is false. For condensate rows the
    source-comparison gate therefore checks G_app only; derivative residuals
    are fit-implied information, not source-quantity gates.
    Tabulated crystal and liquid fallbacks instead interpolate printed Cp
    linearly within the selected segment, alongside the established H/S/G
    interpolation. A table without a printed Cp column retains the H secant.
    The default FeO(l) row uses the D&G/Masson primary-measurement reduction;
    JANAF Fe-019 remains available through its explicit legacy condensate
    table. Na2O(l) is checked against Na-013. Al2O3(l) is a LAM-source
    exception compared with Al-100.

    ``extrapolated`` identifies temperatures outside the selected row's
    ``declared_interval_K``. ``continuation`` names the continued fit or
    source continuation and is ``None`` inside that interval. ``authority``
    reports the liquid-reference authority where one applies, or the source
    authority class for the selected row.

    Parameters
    ----------
    allow_extrapolation:
        If True, continue the same gas or condensate-liquid row used by
        ``evaluate_gas(..., allow_extrapolation=True)`` and report its
        continuation and authority. Printed JANAF and Robie–Hemingway liquid
        fallback segments remain within their source intervals. A crystal row
        can be continued only when source data define its phase, stability
        range, and solid limit; Barin constant-Cp continuations also require a
        printed Cp at the edge.
    polymorph:
        Selects a named polymorph when a shipped crystal dataset supplies the
        ``(cr)`` fallback. It is ignored where a condensate row covers T,
        except for the reference selectors.
    """
    if phase not in {"g", "l", "cr"}:
        raise ValueError("phase must be 'g', 'l', or 'cr'")
    if not is_declared_real_scalar(T_K, allow_numeric_str=True):
        raise ValueError("temperature must be a real number")
    try:
        T_K = float(T_K)
    except (OverflowError, TypeError, ValueError) as exc:
        raise ValueError("temperature must be finite and positive") from exc
    if not math.isfinite(T_K) or T_K <= 0.0:
        raise ValueError(f"temperature must be finite and positive, got {T_K}")

    active_pack = load_gas_datapack() if datapack is None else datapack
    row_name = f"{species}({phase})"

    def crystal_dataset_result() -> SpeciesThermo | None:
        try:
            crystal = evaluate_crystal_species(
                species,
                T_K,
                polymorph=polymorph,
                allow_extrapolation=allow_extrapolation,
            )
        except CrystalSpeciesPolymorphError as exc:
            raise ImccGasCrystalPolymorphError(
                str(exc), available_polymorphs=exc.available_polymorphs
            ) from exc
        except CrystalSpeciesTemperatureError as exc:
            raise ImccGasTemperatureOutsideDomainError(
                str(exc),
                declared_interval_K=exc.declared_interval_K,
                species=row_name,
                source_row_id=exc.source_row_id,
            ) from exc
        if crystal is None:
            return None
        for quantity, value in (
            ("Cp", crystal.Cp_J_molK),
            ("entropy", crystal.S_J_molK),
            ("enthalpy", crystal.H_app_kJ_mol),
            ("Gibbs energy", crystal.G_J_mol),
        ):
            _thermochemistry_value(value, f"{row_name} {quantity}", T_K)
        return SpeciesThermo(
            Cp_J_molK=crystal.Cp_J_molK,
            S_J_molK=crystal.S_J_molK,
            H_app_kJ_mol=crystal.H_app_kJ_mol,
            G_J_mol=crystal.G_J_mol,
            source_row_id=crystal.source_row_id,
            source_table_id=crystal.source_table_id,
            T_interval=None,
            T_min=crystal.T_min,
            T_max=crystal.T_max,
            derivatives_fit_implied=False,
            extrapolated=crystal.extrapolated,
            declared_interval_K=(crystal.T_min, crystal.T_max),
            continuation=crystal.continuation,
            authority=crystal.authority,
            phase_identity=MappingProxyType(dict(crystal.phase_identity)),
            formation_enthalpy_298_kJ_mol=(
                crystal.formation_enthalpy_298_kJ_mol
            ),
            formation_enthalpy_source_id=crystal.formation_enthalpy_source_id,
        )

    def liquid_dataset_result() -> SpeciesThermo | None:
        try:
            janaf = _evaluate_janaf_liquid_species(species, T_K)
        except _JanafLiquidSpeciesAmbiguityError as exc:
            raise ImccGasSpeciesNotFoundError(str(exc)) from exc
        except JanafRowTemperatureError as exc:
            raise ImccGasTemperatureOutsideDomainError(
                str(exc),
                declared_interval_K=exc.domain_K,
                species=row_name,
                source_row_id=exc.table_id,
            ) from exc
        if janaf is not None:
            for quantity, value in (
                ("Cp", janaf.Cp_J_molK),
                ("entropy", janaf.S_J_molK),
                ("enthalpy", janaf.H_app_kJ_mol),
                ("Gibbs energy", janaf.G_J_mol),
            ):
                _thermochemistry_value(value, f"{row_name} {quantity}", T_K)
            identity = MappingProxyType(
                {
                    "kind": "single_phase",
                    "label": "LIQUID",
                    "source_title": janaf.source_title,
                    "source_table_id": janaf.table_id,
                    "printed_range_K": janaf.domain_K,
                    "temperature_K": janaf.domain_K,
                    "declared_interval_K": janaf.domain_K,
                }
            )
            return SpeciesThermo(
                Cp_J_molK=janaf.Cp_J_molK,
                S_J_molK=janaf.S_J_molK,
                H_app_kJ_mol=janaf.H_app_kJ_mol,
                G_J_mol=janaf.G_J_mol,
                source_row_id=janaf.table_id,
                source_table_id=janaf.table_id,
                T_interval=None,
                T_min=janaf.domain_K[0],
                T_max=janaf.domain_K[1],
                derivatives_fit_implied=False,
                extrapolated=False,
                declared_interval_K=janaf.domain_K,
                continuation=None,
                authority=janaf.source_authority,
                phase_identity=identity,
                formation_enthalpy_298_kJ_mol=(
                    janaf.formation_enthalpy_298_kJ_mol
                ),
                formation_enthalpy_source_id=janaf.table_id,
            )

        try:
            robie_hemingway = _evaluate_rh_liquid_species(species, T_K)
        except CrystalSpeciesPolymorphError as exc:
            raise ImccGasSpeciesNotFoundError(str(exc)) from exc
        except CrystalSpeciesTemperatureError as exc:
            raise ImccGasTemperatureOutsideDomainError(
                str(exc),
                declared_interval_K=exc.declared_interval_K,
                species=row_name,
                source_row_id=exc.source_row_id,
            ) from exc
        if robie_hemingway is None:
            return None
        for quantity, value in (
            ("Cp", robie_hemingway.Cp_J_molK),
            ("entropy", robie_hemingway.S_J_molK),
            ("enthalpy", robie_hemingway.H_app_kJ_mol),
            ("Gibbs energy", robie_hemingway.G_J_mol),
        ):
            _thermochemistry_value(value, f"{row_name} {quantity}", T_K)
        return SpeciesThermo(
            Cp_J_molK=robie_hemingway.Cp_J_molK,
            S_J_molK=robie_hemingway.S_J_molK,
            H_app_kJ_mol=robie_hemingway.H_app_kJ_mol,
            G_J_mol=robie_hemingway.G_J_mol,
            source_row_id=robie_hemingway.source_row_id,
            source_table_id=robie_hemingway.source_table_id,
            T_interval=None,
            T_min=robie_hemingway.T_min,
            T_max=robie_hemingway.T_max,
            derivatives_fit_implied=False,
            extrapolated=False,
            declared_interval_K=(
                robie_hemingway.T_min,
                robie_hemingway.T_max,
            ),
            continuation=None,
            authority=robie_hemingway.authority,
            phase_identity=MappingProxyType(
                dict(robie_hemingway.phase_identity)
            ),
            formation_enthalpy_298_kJ_mol=(
                robie_hemingway.formation_enthalpy_298_kJ_mol
            ),
            formation_enthalpy_source_id=(
                robie_hemingway.formation_enthalpy_source_id
            ),
        )

    if phase == "g":
        try:
            row = _nearest_interval_row(
                active_pack.gas_df, row_name, T_K, allow_extrapolation
            )
        except ImccGasSpeciesNotFoundError:
            alias = (
                _GAS_SPECIES_SPELLING_ALIASES.get(species)
                if isinstance(species, str)
                else None
            )
            if alias is None:
                raise
            row = _nearest_interval_row(
                active_pack.gas_df,
                f"{alias}(g)",
                T_K,
                allow_extrapolation,
            )
    elif phase == "cr":
        reference_selector = is_reference_polymorph(polymorph)
        if (
            reference_selector
            and row_name in active_pack.oxide_df.index
            and not is_element_formula(species)
        ):
            raise ImccGasCrystalPolymorphError(
                f"reference selection is ambiguous for {row_name}; "
                "the selector applies to elemental reference crystals"
            )
        if species in ELEMENTAL_REFERENCE_CARD_SPECIES:
            try:
                # Check empirical condensate coverage before considering either
                # source's continuation.
                row = _oxide_row_for_T(
                    active_pack.oxide_df, row_name, T_K, False
                )
            except ImccGasSpeciesNotFoundError:
                crystal = crystal_dataset_result()
                if crystal is not None:
                    return crystal
                raise
            except ImccGasTemperatureOutsideDomainError as condensate_error:
                try:
                    crystal = crystal_dataset_result()
                except ImccGasTemperatureOutsideDomainError as card_error:
                    if allow_extrapolation:
                        # Continuation remains available only after both source
                        # intervals have been checked for empirical coverage.
                        row = _oxide_row_for_T(
                            active_pack.oxide_df, row_name, T_K, True
                        )
                    else:
                        # Refuse against whichever source interval is closer to
                        # T, so the reported bounds describe the relevant edge.
                        def interval_distance(
                            error: ImccGasTemperatureOutsideDomainError,
                        ) -> float:
                            lower_K, upper_K = error.declared_interval_K
                            return max(lower_K - T_K, 0.0, T_K - upper_K)

                        if interval_distance(card_error) < interval_distance(
                            condensate_error
                        ):
                            raise card_error
                        raise condensate_error
                else:
                    if crystal is not None:
                        return crystal
                    if allow_extrapolation:
                        row = _oxide_row_for_T(
                            active_pack.oxide_df, row_name, T_K, True
                        )
                    else:
                        raise condensate_error
        else:
            try:
                row = _oxide_row_for_T(
                    active_pack.oxide_df, row_name, T_K, allow_extrapolation
                )
            except ImccGasSpeciesNotFoundError:
                crystal = crystal_dataset_result()
                if crystal is not None:
                    return crystal
                raise
    else:
        try:
            row = _oxide_row_for_T(
                active_pack.oxide_df, row_name, T_K, allow_extrapolation
            )
        except ImccGasSpeciesNotFoundError:
            liquid_reference_species = {
                record.species for record in liquid_reference_records()
            }
            if (
                species in IMCC_PARENT_OXIDES
                or row_name in liquid_reference_species
            ):
                raise
            liquid = liquid_dataset_result()
            if liquid is not None:
                return liquid
            raise
    declared_interval = (float(row["T_min"]), float(row["T_max"]))
    extrapolated = not declared_interval[0] <= T_K <= declared_interval[1]

    source_ref = str(row["Ref"])
    if phase == "g" and source_ref:
        source_table_id = _source_table_identifier(source_ref)
    elif phase != "g" and source_ref == "LAM1987":
        source_table_id = _LAM1987_SOURCE_TABLE_IDS.get(species)
    elif phase != "g" and source_ref.endswith(_SUPERCOOLED_EXTENSION_REF_SUFFIX):
        source_table_id = source_ref.removesuffix(_SUPERCOOLED_EXTENSION_REF_SUFFIX)
    elif phase != "g" and source_ref == "K-012":
        source_table_id = source_ref
    elif phase != "g" and source_ref.startswith("BU-"):
        source_table_id = source_ref.split("-METAL-", 1)[0]
    elif phase != "g" and source_ref == "LAM1984":
        source_table_id = None
    elif phase != "g" and source_ref.endswith("-LFS"):
        # The liquid is constructed from the crystal table. Stripping "-LFS"
        # leaves a name that is not that table; the species map has the id.
        mapped = _OXIDE_SOURCE_TABLE_IDS.get(species)
        source_table_id = (
            mapped if mapped is not None else _source_table_identifier(source_ref)
        )
    elif phase != "g" and (
        "-LFS" in source_ref or _SOURCE_CP_EXTENSION_RE.search(source_ref)
    ):
        source_table_id = _source_table_identifier(source_ref)
    elif phase != "g":
        source_table_id = _condensate_source_table_id(
            species, phase, source_ref, active_pack.oxide_df
        )
    else:
        source_table_id = _OXIDE_SOURCE_TABLE_IDS.get(species)

    phase_identity: Mapping[str, Any] | None = None
    continuation_edge_K: float | None = None
    continuation_polymorph: str | None = None
    if phase == "cr":
        identity_key = _crystal_phase_identity_key(
            species,
            source_ref,
            source_table_id,
            declared_interval[0],
            declared_interval[1],
        )
        identity_record = _crystal_phase_identity_rows().get(identity_key)
        if identity_record is not None:
            phase_identity = MappingProxyType(deepcopy(identity_record))

        if is_reference_polymorph(polymorph):
            identity_polymorph = (
                str(identity_record.get("polymorph", ""))
                if identity_record is not None
                else ""
            )
            is_reference_identity = (
                identity_record is not None
                and identity_record.get("kind") == "single_polymorph"
                and (
                    "reference" in identity_polymorph.casefold()
                    or "(ref)" in identity_polymorph.casefold()
                )
            )
            if not is_element_formula(species) or not is_reference_identity:
                raise ImccGasCrystalPolymorphError(
                    f"reference selection is ambiguous for {row_name}; "
                    "the condensate source does not identify one elemental "
                    "reference crystal"
                )
            reference_identity = deepcopy(identity_record)
            reference_identity["selection_rule"] = (
                "selected by the source-defined elemental reference-state "
                "condensate row"
            )
            phase_identity = MappingProxyType(reference_identity)

        if extrapolated:
            if (
                phase_identity is None
                or not isinstance(phase_identity.get("polymorph"), str)
            ):
                raise ImccGasTemperatureOutsideDomainError(
                    f"cannot continue {row_name!r} at T={T_K} K: its source phase "
                    "identity is unknown or composite",
                    declared_interval_K=declared_interval,
                    species=row_name,
                    source_row_id=source_ref,
                )
            stability_range = phase_identity.get("stability_range_K")
            melting_temperature = phase_identity.get("melting_temperature_K")
            if (
                not isinstance(stability_range, (list, tuple))
                or len(stability_range) != 2
                or melting_temperature is None
            ):
                raise ImccGasTemperatureOutsideDomainError(
                    f"cannot continue {row_name!r} at T={T_K} K: the source does "
                    "not provide both a crystal stability range and a melting point",
                    declared_interval_K=declared_interval,
                    species=row_name,
                    source_row_id=source_ref,
                )
            stability_min, stability_max = map(float, stability_range)
            melting_temperature = float(melting_temperature)
            if T_K >= melting_temperature:
                raise ImccGasTemperatureOutsideDomainError(
                    f"cannot continue {row_name!r} at T={T_K} K: this is at or "
                    f"above its source-printed melting point of {melting_temperature:g} K",
                    declared_interval_K=declared_interval,
                    species=row_name,
                    source_row_id=source_ref,
                )
            if not stability_min <= T_K <= stability_max:
                transition_detail = ""
                if T_K < stability_min:
                    transition = next(
                        (
                            item for item in phase_identity["transition_temperatures_K"]
                            if T_K < float(item["temperature_K"])
                        ),
                        None,
                    )
                    if transition is not None:
                        transition_detail = (
                            f"; the source prints a {transition.get('from', 'phase')} "
                            f"to {transition.get('to', 'phase')} transition at "
                            f"{float(transition['temperature_K']):g} K"
                        )
                raise ImccGasTemperatureOutsideDomainError(
                    f"cannot continue {row_name!r} at T={T_K} K: outside its "
                    f"source-printed stability range [{stability_min:g}, "
                    f"{stability_max:g}] K{transition_detail}",
                    declared_interval_K=declared_interval,
                    species=row_name,
                    source_row_id=source_ref,
                )
            continuation_edge_K = (
                declared_interval[0]
                if T_K < declared_interval[0]
                else declared_interval[1]
            )
            continuation_polymorph = str(phase_identity["polymorph"])

    if phase == "g":
        t = T_K / 1000.0
        try:
            t4 = t**4
        except OverflowError as exc:
            raise ImccGasEquilibriumRangeError(
                f"thermochemistry for {row_name} is outside the finite range at T={T_K} K"
            ) from exc
        A, B, C, D, E = (float(row[key]) for key in "ABCDE")
        enthalpy_primitive = (
            A * t + B * t**2 / 2.0 + C * t**3 / 3.0
            + D * t4 / 4.0 - E / t
        )
        cp = A + B * t + C * t**2 + D * t**3 + E / t**2
        entropy = (
            A * math.log(t) + B * t + C * t**2 / 2.0
            + D * t**3 / 3.0 - E / (2.0 * t**2) + float(row["G"])
        )
        # Premise: H_app includes dfH298 plus H(T)-H(298.15); the stored
        # Shomate primitive and F already sum to that formation-anchored value.
        # Algebra: G = 1000*(I_H + F) - T*S, matching _janaf_gibbs; subtracting
        # column H would break this identity by 1000*H when H carries dfH298.
        # Units: I_H and F are kJ/mol, H is kJ/mol, and S*T is J/mol. Sanity:
        # H=0 is unchanged; for H=42 kJ/mol the old subtraction misses 42,000 J/mol.
        h_app = enthalpy_primitive + float(row["F"])
        apparent_g = _janaf_gibbs(T_K, row)
        interval = int(row["T_interval"])
    else:
        condensate_T = (
            continuation_edge_K if continuation_edge_K is not None else T_K
        )
        t = condensate_T / 1000.0
        A, B, C, D, E = (
            float(row[key]) for key in ("dG_A", "dG_B", "dG_C", "dG_D", "dG_E")
        )
        try:
            t4 = t**4
        except OverflowError as exc:
            raise ImccGasEquilibriumRangeError(
                f"thermochemistry for {row_name} is outside the finite range at T={T_K} K"
            ) from exc
        h_increment = R_J_MOL_K * t**2 * (
            B + 2.0 * C * t + 3.0 * D * t**2 + 4.0 * E * t**3
        )
        h_app = R_J_MOL_K * float(row["dH298_R"]) + h_increment
        entropy = R_J_MOL_K * (
            A + 2.0 * B * t + 3.0 * C * t**2 + 4.0 * D * t**3 + 5.0 * E * t4
        )
        cp = R_J_MOL_K * (
            2.0 * B * t + 6.0 * C * t**2 + 12.0 * D * t**3 + 20.0 * E * t4
        )
        apparent_g = _lamor_gibbs(condensate_T, row)
        interval = None

        if continuation_edge_K is not None:
            # Premise: the source Gibbs polynomial fixes H, S, and Cp at the
            # nearest declared edge; outside it, Cp stays at that edge value
            # only within this source-identified phase's stability range and
            # below its printed melting point. Algebra: integrate dH/dT=Cp
            # and dS/dT=Cp/T to get ΔH=Cp*(T-T_edge)/1000 and
            # ΔS=Cp*ln(T/T_edge), then set G=1000*H-T*S. Units: Cp is
            # J/(mol K), ΔH is converted to kJ/mol, S is J/(mol K), and G is
            # J/mol. At T=T_edge both increments are zero, so H, S, and G
            # recover their edge values continuously.
            h_app, entropy, apparent_g = continue_constant_cp(
                h_app, entropy, cp, T_K, continuation_edge_K
            )

    for quantity, value in (
        ("Cp", cp), ("entropy", entropy), ("enthalpy", h_app),
        ("Gibbs energy", apparent_g),
    ):
        _thermochemistry_value(value, f"{row_name} {quantity}", T_K)

    continuation = None
    if phase == "g":
        authority = (
            _GAS_PROVENANCE_AUTHORITY.get(species, "unresolved")
            if _gas_rows_match_packaged(active_pack, (row,))
            else _EXTERNAL_DATAPACK_CLASS
        )
    else:
        _, _, _, packaged_oxide_rows, lam_parent_rows = (
            _packaged_pressure_signatures()
        )
        row_signature = _pressure_row_signature(row, _OXIDE_PRESSURE_COLUMNS)
        packaged_row = (
            row_signature in packaged_oxide_rows
            or row_signature in lam_parent_rows
        )
        if not packaged_row:
            authority = _EXTERNAL_DATAPACK_CLASS
        else:
            authority = _OXIDE_PROVENANCE_AUTHORITY.get(
                row_name,
                _OXIDE_PROVENANCE_AUTHORITY.get(species, "unresolved"),
            )
            liquid_authority_species = {
                record.species for record in liquid_reference_records()
            }
            if phase == "l" and row_name in liquid_authority_species:
                status = liquid_reference_authority(
                    row_name,
                    T_K,
                    selected_source_id=source_table_id or str(row["Ref"]),
                )
                if status is not None:
                    authority = status.authority.value

    if extrapolated and phase == "cr":
        continuation = (
            f"constant-Cp crystal continuation within "
            f"{continuation_polymorph} stability range"
        )
    elif extrapolated:
        continuation, _continuation_flags = _continuation_info(
            row_name,
            T_K,
            row,
            phase=phase,
            candidate_notices=active_pack._high_temperature_candidate_notices,
        )

    if phase == "g":
        anchor_record = _gas_formation_enthalpy_298_rows().get(
            source_table_id or ""
        )
        if anchor_record is not None:
            formation_enthalpy_298 = float(
                anchor_record["formation_enthalpy_298_kJ_mol"]
            )
            formation_enthalpy_source_id = source_table_id or None
        else:
            source_rows = active_pack.gas_df.loc[
                active_pack.gas_df.index == row_name
            ]
            if source_table_id is not None:
                source_rows = source_rows.loc[
                    source_rows["Ref"].map(_source_table_identifier)
                    == source_table_id
                ]
            anchor_rows = source_rows.loc[
                (source_rows["T_min"] <= 298.15)
                & (source_rows["T_max"] >= 298.15)
            ]
            if anchor_rows.empty:
                formation_enthalpy_298 = None
                formation_enthalpy_source_id = None
            else:
                anchor_row = anchor_rows.iloc[0]
                t_298 = 298.15 / 1000.0
                formation_enthalpy_298 = (
                    float(anchor_row["A"]) * t_298
                    + float(anchor_row["B"]) * t_298**2 / 2.0
                    + float(anchor_row["C"]) * t_298**3 / 3.0
                    + float(anchor_row["D"]) * t_298**4 / 4.0
                    - float(anchor_row["E"]) / t_298
                    + float(anchor_row["F"])
                )
                formation_enthalpy_source_id = (
                    source_table_id
                    or _source_table_identifier(str(anchor_row["Ref"]))
                    or None
                )
    elif "dH298_R" in row:
        formation_enthalpy_298 = R_J_MOL_K * float(row["dH298_R"])
        formation_enthalpy_source_id = (
            phase_identity.get("formation_enthalpy_source_id")
            if phase_identity is not None
            else None
        ) or source_table_id or source_ref or None
    else:
        formation_enthalpy_298 = None
        formation_enthalpy_source_id = None

    return SpeciesThermo(
        Cp_J_molK=float(cp),
        S_J_molK=float(entropy),
        H_app_kJ_mol=float(h_app),
        G_J_mol=float(apparent_g),
        source_row_id=str(row["Ref"]),
        source_table_id=source_table_id,
        T_interval=interval,
        T_min=float(row["T_min"]),
        T_max=float(row["T_max"]),
        derivatives_fit_implied=(
            phase != "g"
        ),
        extrapolated=extrapolated,
        declared_interval_K=declared_interval,
        continuation=continuation,
        authority=authority,
        phase_identity=phase_identity,
        formation_enthalpy_298_kJ_mol=formation_enthalpy_298,
        formation_enthalpy_source_id=formation_enthalpy_source_id,
    )


# --------------------------------------------------------------------------- #
# Mass-action: Kp derivation and partial-pressure evaluation
# --------------------------------------------------------------------------- #



_EXTERNAL_DATAPACK_CLASS = "external_datapack"


def _pressure_row_signature(
    row: pd.Series | _GasRow, columns: tuple[str, ...]
) -> tuple[object, ...]:
    """Species, interval start, Gibbs coefficients, and Ref.

    ``T_max`` and the gas ``H`` column do not enter G, so a change there is
    not a different pressure.
    """
    return (
        str(row.name),
        float(row["T_min"]),
        *(float(row[column]) for column in columns),
        str(row["Ref"]),
    )


def _frame_pressure_signatures(
    frame: pd.DataFrame, columns: tuple[str, ...]
) -> frozenset[tuple[object, ...]]:
    names = frame.index.to_numpy()
    starts = frame["T_min"].to_numpy()
    refs = frame["Ref"].to_numpy()
    numeric = tuple(frame[column].to_numpy() for column in columns)
    return frozenset(
        (
            str(names[position]),
            float(starts[position]),
            *(float(values[position]) for values in numeric),
            str(refs[position]),
        )
        for position in range(len(frame))
    )


def _read_packaged_table(name: str) -> tuple[pd.DataFrame, Path]:
    pd = _pandas()
    resource = _packaged_resource(name)
    display_path = _packaged_database_path(name)
    with resource.open("rb") as handle:
        frame = pd.read_csv(handle)
    frame, _notice = _drop_unnamed_columns(frame, resource, display_path)
    return frame.set_index("species_name"), display_path


@lru_cache(maxsize=1)
def _packaged_pressure_signatures() -> tuple[
    str,
    str,
    frozenset[tuple[object, ...]],
    frozenset[tuple[object, ...]],
    frozenset[tuple[object, ...]],
]:
    """Digests and Gibbs-cell signatures of the packaged tables.

    Read through the importlib resources, not ``load_gas_datapack``. An
    environment override must not become the reference the digests name. The
    final signature set contains the shipped LAM parent source rows.
    """
    pd = _pandas()
    gas_df, gas_path = _read_packaged_table(_PACKAGED_GAS_NAME)
    oxide_df, oxide_path = _read_packaged_table(_PACKAGED_CONDENSATE_NAME)
    pack = ImccGasDatapack(
        gas_df=gas_df,
        oxide_df=oxide_df,
        gas_path=gas_path,
        oxide_path=oxide_path,
    )
    lam_parent_resource = resources.files("openimcc").joinpath(
        "data/packs/sf04-published/condensate.csv"
    )
    with lam_parent_resource.open("rb") as handle:
        lam_parent_df = pd.read_csv(handle).set_index("species_name")
    lam_parent_rows = lam_parent_df.loc[
        lam_parent_df["Ref"].isin(_LAM_PARENT_REF_AUTHORITIES)
    ]
    return (
        pack.gas_table_digest,
        pack.condensate_table_digest,
        _frame_pressure_signatures(pack.gas_df, _GAS_PRESSURE_COLUMNS),
        _frame_pressure_signatures(pack.oxide_df, _OXIDE_PRESSURE_COLUMNS),
        _frame_pressure_signatures(lam_parent_rows, _OXIDE_PRESSURE_COLUMNS),
    )


def _channel_provenance(
    species: str,
    datapack: ImccGasDatapack,
    rows: list[tuple[str, pd.Series]],
) -> str:
    """Label a channel from the rows that enter its pressure.

    The static species map is the packaged authority. It stays for the
    packaged tables themselves, and for a pack whose used Gibbs cells are
    those packaged cells. Dropping an unused interval therefore does not
    relabel the channels that remain. A LAM parent keeps its transcribed
    class only when its coefficients match the shipped source row; a gas row
    beside it still has to match.
    """
    declared = _result_provenance_authority(
        species,
        tuple(row for kind, row in rows if kind == "oxide"),
    )
    gas_digest, oxide_digest, gas_rows, oxide_rows, lam_parent_rows = (
        _packaged_pressure_signatures()
    )
    if (
        datapack.gas_table_digest == gas_digest
        and datapack.condensate_table_digest == oxide_digest
    ):
        return declared
    for kind, row in rows:
        if kind == "gas":
            if (
                _pressure_row_signature(row, _GAS_PRESSURE_COLUMNS)
                not in gas_rows
            ):
                return _EXTERNAL_DATAPACK_CLASS
            continue
        row_signature = _pressure_row_signature(row, _OXIDE_PRESSURE_COLUMNS)
        if row_signature not in oxide_rows and row_signature not in lam_parent_rows:
            return _EXTERNAL_DATAPACK_CLASS
    return declared


def _gas_rows_match_packaged(
    datapack: ImccGasDatapack, rows: tuple[pd.Series, ...]
) -> bool:
    """True when ion Gibbs rows are the packaged gas rows."""
    gas_digest, oxide_digest, gas_rows, _oxide_rows, _lam_parent_rows = (
        _packaged_pressure_signatures()
    )
    if (
        datapack.gas_table_digest == gas_digest
        and datapack.condensate_table_digest == oxide_digest
    ):
        return True
    return all(
        _pressure_row_signature(row, _GAS_PRESSURE_COLUMNS) in gas_rows
        for row in rows
    )


def _activity_vector(
    activities: Sequence[float] | np.ndarray, parents: Sequence[str]
) -> np.ndarray:
    raw = np.asarray(activities, dtype=object)
    if raw.ndim == 0:
        raise TypeError(
            "activities must be a mapping or vector; for a melt result pass "
            "melt.parent_activity with parent_oxides=melt.parent_oxides"
        )
    if raw.shape[0] != len(parents):
        raise ValueError(
            f"activities vector length {raw.shape[0]} does not match "
            f"{len(parents)} parent oxides"
        )
    return raw


def evaluate_gas(
    activities: Mapping[str, float] | Sequence[float] | np.ndarray,
    T_K: float,
    fO2: float,
    datapack: ImccGasDatapack | None = None,
    parent_oxides: Sequence[str] | None = None,
    allow_extrapolation: bool = True,
    gas_species: Sequence[str] | str | None = None,
    include_ions: bool = False,
    *,
    composition_wt_pct: Mapping[str, float] | None = None,
    profile: str | Profile | None = None,
    strict_pack_standards: bool = False,
    sigma_log_fo2: float | None = None,
    sigma_T: float | None = None,
) -> ImccGasResult:
    """Compute equilibrium partial pressures for the SF04 retained gas set.

    Parameters
    ----------
    activities:
        Parent activities. Either a dict keyed by parent name, or a vector
        aligned with ``parent_oxides`` (default IMCC order). A dict key that
        is not a recognised parent or gas species raises
        ``ImccGasUnknownActivityError``. A recognised species that is not a
        parent is ignored. With a mapping, a recognised parent key outside an
        explicitly supplied ``parent_oxides`` raises ``ValueError``; add the
        key to ``parent_oxides`` to evaluate it. If ``parent_oxides`` is
        omitted, recognized parents in the mapping are included as before. A
        selected parent omitted from the dict is missing unless the supplied
        composition establishes a physical zero. Missing inputs omit affected
        channels and are reported in omitted_channels.
        Oxide parents use
        their liquid standard state; Hg/Au/Pd activities use the stable pure
        metal phase at T, with Au/Pd crystal-to-liquid steps retained. Hg's
        liquid function above 629.839 K is a flagged continuation. Sulfur uses
        caller-supplied
        ``S2`` fugacity relative to JANAF's 1-bar gas standard. Halogen channels
        similarly accept ``Br2``, ``I2``, ``Cl2``, and ``F2`` fugacity ratios;
        their halide products use the supported metal-oxide liquid activities.
        ``H2`` and ``N2`` accept ``f(parent)/p°``; ``C`` is
        relative to graphite. HCl, HF, HBr, and HI require both H2 and X2;
        PS requires both ``P2O5`` and ``S2`` activities.
        Convert every supplied parent activity to this gas model's standard:
        pure-liquid condensed parents or fugacity ratios on the 1-bar gas
        standard (and pure-metal standards where specified). Numeric values do
        not carry their source standard or provenance, so no conversion can be
        inferred when ``composition_wt_pct`` is omitted.
    T_K:
        Temperature in Kelvin. Must be finite and positive on this path.
    fO2:
        Oxygen fugacity, stored as the numerical value of p_O2 / p° with
        p° = 1 bar (pinned by the caller; no internal fO2 model is applied).
        Must be finite and positive on this path.
    datapack:
        Loaded JANAF + condensate thermodynamic tables.
    parent_oxides:
        Ordered parent names. Defaults to the IMCC-SF04 8-oxide basis; callers
        may add ``P2O5``, ``S2``, ``Br2``, ``I2``, ``Cl2``, ``F2``, ``H2``,
        ``C``, ``N2``, ``Hg``, ``Au``, or ``Pd`` when supplying those parent
        activities. For positive traces in ``composition_wt_pct`` whose parents
        this list excludes, even a single requested channel now returns an
        entry in ``omitted_channels`` where it previously could raise an error.
    allow_extrapolation:
        If True (default), evaluate finite temperatures outside the selected
        row and return a per-species ``domain_flags`` entry.  If False, refuse
        with ``ImccGasTemperatureOutsideDomainError`` instead.  Non-finite or
        non-positive T raises ``ValueError`` before this flag is consulted.
    gas_species:
        Optional retained-species subset.  The default evaluates every
        channel whose parent activity is supplied, subject to the shared
        datapack-row availability rule in ``_default_reactions``. Unknown
        species raise ``ImccGasSpeciesNotFoundError``; missing halide or S2
        parent activities are reported as per-species omissions without
        suppressing other requested channels.
    include_ions:
        If True, solve charge balance using the default neutral gas set, then
        append available fitted cations and every JANAF-supported anion whose
        neutral channel is present. The default keeps the established
        neutral-only mapping. Ion names in ``gas_species`` are included only
        with this option; otherwise, their opt-in reason is recorded in
        ``omitted_channels`` and other requested neutral channels are returned.
    composition_wt_pct:
        Optional melt composition keyed by oxide, in weight percent. This is
        used to resolve composition-scoped liquid-reference authority such as
        the K2O(l) measured-pressure window. When the selected profile's melt
        pack adds parent oxides beyond the eight IMCC parents (for example
        SrO in the Sr candidate), the composition is solved on that pack's
        basis and its parent activities are used for gas pressures. Registered trace
        components also activate the conservative melt-side major-bias bound:
        channels using a major retain its bound and advisory cap in their
        domain flags, even when the bound exceeds 0.01 dex. Nonzero or invalid
        components outside the melt basis and registered trace set are refused
        with the melt evaluator's typed error; finite numeric zero-valued
        unsupported keys are ignored.
    strict_pack_standards:
        If True, refuse when the selected melt pack has a known liquid-standard
        mismatch or missing declaration for the active tables.
    sigma_log_fo2:
        Optional standard uncertainty of log10(fO2/p°), in dex. None means
        the caller input is treated as exact and its uncertainty is unquantified.
    sigma_T:
        Optional standard uncertainty of temperature, in Kelvin. None means
        the caller input is treated as exact and its uncertainty is unquantified.

    Returns
    -------
    ImccGasResult
        A read-only mapping of partial pressures in bar.  ``unit`` is
        ``"bar"``; ``domain_flags`` names extrapolated source rows; and
        ``provenance_class`` carries the least-authoritative class returned by
        ``gas_species_provenance`` when the rows that enter the pressure are
        the packaged rows. A Gibbs cell that is not that packaged cell is
        ``external_datapack``, except a LAM1984 or LAM1987 parent row whose
        Gibbs coefficients match the shipped transcription.

    Derivation
    ----------
    Premise: for each retained gas species we write a single vaporization
    reaction with the parent oxide in the melt as the reactant and O2 as an
    explicit product when stoichiometry requires it:

        oxide(l)  =  n_gas * gas(g)  +  n_O2 * O2(g)                (1)

    For condensed parents, the standard Gibbs free energy change for (1) is
    assembled from JANAF gas product rows and the condensate parent G°(T) row:

        ΔG°(T) = n_gas * G°(gas, T) + n_O2 * G°(O2, T) - G°(oxide, T)   (2)

    Both tables are authored against the same elemental reference (elements
    in their 298 K standard states), so that baseline cancels in (2).  The
    standard equilibrium constant is

        K° = exp(-ΔG°(T) / (R T))                                    (3)

    with R in J/(mol K), ΔG° in J/mol, T in K; K° is dimensionless.
    Gas standard states are ideal gas at p° = 1 bar, so IUPAC K° uses
    dimensionless activities p_i / p° (IUPAC Recommendations 1994, eq. 49),
    not pressures with units of bar:

        K° = ((p_gas / p°)^n_gas * (p_O2 / p°)^n_O2) / a_oxide       (4)

    This function stores each gas pressure as the float ``p̃_i = p_i / p°``.
    With p° = 1 bar, ``p̃_i`` equals the numerical value of p_i in bar, and
    (4) is implemented as

        K° = (p̃_gas^n_gas * p̃_O2^n_O2) / a_oxide                    (4')

    without dividing by the ``BAR`` constant.  Solving for p̃_gas at the
    caller-pinned p̃_O2 = fO2:

    p̃_gas = (K° * a_oxide / fO2^n_O2)^(1 / n_gas)               (5)

    Sulfur uses the gas parent directly, with tuple coefficients n_S2,n_O2:

        n_S2 * S2(g) + n_O2 * O2(g) = species(g)

    Here ΔG° = G°(species) - n_S2*G°(S2) - n_O2*G°(O2), and
    p̃_gas = K° * a(S2)^n_S2 * fO2^n_O2. The caller supplies
    a(S2)=f(S2)/p° on the JANAF 1-bar gas reference.

        Halide rows use ``n_oxide*oxide(l) + n_X2*X2(g) =
        gas(g) + n_O2*O2(g)``. Their activity power is the reaction
        coefficient, and their oxygen-fugacity power is ``-n_O2``.

    The returned mapping reports those p̃_gas values as bar.  For the special
    retained species O2, p̃_O2 = fO2 by definition. For n_O2 = 0 the oxygen
    term vanishes, while p̃_gas = (K° * a_oxide)^(1/n_gas) still applies.

    Unit check: ΔG° / (R T) is dimensionless, so K° is dimensionless;
    p̃_i is dimensionless; the bar label on the return value is the p° = 1
    bar identification, not a leftover unit on K°.
    Sanity on this path: ΔG° → +∞ gives K° → 0 and p̃_gas → 0; a_oxide → 0
    gives p̃_gas → 0. For condensed-parent channels, n_O2 > 0 makes decreasing
    a finite positive fO2 raise p̃_gas as fO2^(-n_O2/n_gas). Sulfur channels
    consume O2, so p̃_gas scales as fO2^n_O2 and decreases as fO2 is lowered
    when n_O2 > 0. fO2 = 0 is refused (non-positive), so that limit is not returned.
    """
    suppress_receipt = _consume_trial_receipt_suppression()
    requested_parent_oxides = parent_oxides
    datapack, profile_name, selected_profile = _select_gas_datapack(
        datapack, profile
    )
    pack_standard_notices = _gas_pack_standard_notices(
        datapack, selected_profile, strict_pack_standards
    )
    selected_redox_pack = (
        _PACKAGED_REDOX_FEO_FIT
        if selected_profile is None
        else (
            selected_profile.redox_pack
            if selected_profile.redox_pack_path is not None
            else None
        )
    )
    profile_parent_oxides = (
        getattr(selected_profile.melt_pack, "parent_oxides", None)
        if selected_profile is not None
        else None
    )
    if profile_parent_oxides is not None:
        profile_parent_oxides = tuple(profile_parent_oxides)
    parent_oxides_explicit = parent_oxides is not None
    if parent_oxides is None:
        parent_oxides = (
            IMCC_PARENT_OXIDES
            if profile_parent_oxides is None
            else profile_parent_oxides
        )
    profile_melt_parents = set(profile_parent_oxides or ())
    profile_added_melt_parents = profile_melt_parents - set(IMCC_PARENT_OXIDES)

    omitted_channels: Mapping[str, str] = {}
    requested_channels: tuple[str, ...] | None = None
    requested_ions: set[str] = set()
    if gas_species is None:
        # Resolved after the inputs are validated: the default set depends on
        # parent_oxides and on which rows the datapack carries.
        reactions = None
    else:
        requested_channels = (
            (gas_species,) if isinstance(gas_species, str) else tuple(gas_species)
        )
        ion_names = set(_ION_GAS_SPECIES) | {"e-"}
        requested_ions = set(requested_channels) & ion_names
        if requested_ions and not include_ions:
            omitted_channels = {
                species: (
                    "ion channel omitted because include_ions=False; "
                    "pass include_ions=True to include this species"
                )
                for species in sorted(requested_ions)
            }
        neutral_requests = tuple(
            name for name in requested_channels if name not in requested_ions
        )
        missing = [name for name in neutral_requests if name not in _GAS_REACTIONS]
        if missing:
            raise ImccGasSpeciesNotFoundError(
                f"no IMCC-SF04 gas channel for species {missing!r}"
            )
        reactions = tuple(
            (name, _GAS_REACTIONS[name]) for name in neutral_requests
        )

    if not is_declared_real_scalar(T_K, allow_numeric_str=True):
        raise ValueError(
            f"temperature must be a real number, got {T_K!r}"
        )
    try:
        T = float(T_K)
    except OverflowError as exc:
        raise ValueError("temperature must be finite and positive") from exc
    if not is_declared_real_scalar(fO2, allow_numeric_str=True):
        raise ImccGasInvalidFugacityError(
            "fO2 must be finite and positive p_O2/p° (bar-relative, not "
            f"log10 fO2); got {fO2}"
        )
    try:
        p_O2 = float(fO2)
    except (OverflowError, TypeError, ValueError) as exc:
        raise ImccGasInvalidFugacityError(
            "fO2 must be finite and positive p_O2/p° (bar-relative, not "
            f"log10 fO2); got {fO2}"
        ) from exc
    if not math.isfinite(T) or T <= 0.0:
        raise ValueError(f"temperature must be finite and positive, got {T_K}")
    if not math.isfinite(p_O2) or p_O2 <= 0.0:
        raise ImccGasInvalidFugacityError(
            "fO2 must be finite and positive p_O2/p° (bar-relative, not "
            f"log10 fO2); got {fO2}"
        )

    def uncertainty_input(name: str, value: float | None) -> float | None:
        if value is None:
            return None
        if not is_declared_real_scalar(value, allow_numeric_str=True):
            raise ValueError(f"{name} must be a finite nonnegative real number")
        try:
            numeric = float(value)
        except (OverflowError, TypeError, ValueError) as exc:
            raise ValueError(
                f"{name} must be a finite nonnegative real number"
            ) from exc
        if not math.isfinite(numeric) or numeric < 0.0:
            raise ValueError(f"{name} must be a finite nonnegative real number")
        return numeric

    sigma_log_fo2 = uncertainty_input("sigma_log_fo2", sigma_log_fo2)
    sigma_T = uncertainty_input("sigma_T", sigma_T)

    def activity_as_float(name: str, value: Any) -> float:
        if not is_declared_real_scalar(value, allow_numeric_str=True):
            raise ValueError(
                f"activity for {name!r} must be a real number"
            )
        try:
            return float(value)
        except OverflowError as exc:
            raise ValueError(
                f"activity for {name!r} is too large to represent as a float"
            ) from exc

    if isinstance(activities, Mapping):
        # Default placeholders are checked for missing inputs before evaluation.
        # A key that is neither a parent nor a gas species is a misspelling. The
        # species S is not the parent S2, so that key must not be refused.
        unknown_activities = sorted(
            name
            for name in activities
            if name not in _REACTION_PARENT_OXIDES
            and name not in _GAS_REACTIONS
        )
        if unknown_activities:
            raise ImccGasUnknownActivityError(
                "activity key(s) not a recognised gas parent or species: "
                f"{unknown_activities}"
            )
        if parent_oxides_explicit:
            extra_parents = sorted(
                name
                for name in activities
                if name in _REACTION_PARENT_OXIDES
                and name not in parent_oxides
            )
            if extra_parents:
                raise ValueError(
                    "activity mapping contains recognised parent key(s) "
                    f"{extra_parents} outside parent_oxides; add them to "
                    "parent_oxides"
                )
        act = {
            name: activity_as_float(name, activities.get(name, 0.0))
            for name in parent_oxides
            if name in activities or name in IMCC_PARENT_OXIDES
        }
        if not parent_oxides_explicit:
            act.update(
                {
                    name: activity_as_float(name, activities[name])
                    for name in activities
                    if (
                        name in _REACTION_PARENT_OXIDES
                        and name not in act
                    )
                }
            )
    else:
        raw_arr = _activity_vector(activities, parent_oxides)
        arr = np.asarray(
            [
                activity_as_float(name, value)
                for name, value in zip(parent_oxides, raw_arr, strict=True)
            ],
            dtype=float,
        )
        act = {name: float(arr[i]) for i, name in enumerate(parent_oxides)}

    provided_parent_activities = (
        {
            name for name in activities
            if name in _REACTION_PARENT_OXIDES
        }
        if isinstance(activities, Mapping)
        else set(parent_oxides)
    )
    activity_uncertainties: dict[str, UncertaintyRecord | None] = {}

    def summed_trace_uncertainty(
        estimates: Sequence[TraceActivityEstimate],
    ) -> UncertaintyRecord | None:
        total = math.fsum(
            item.activity for item in estimates if item.activity is not None
        )
        if total <= 0.0:
            return None
        terms: dict[str, float] = {}
        systematic = []
        unquantified = []
        for item in estimates:
            if item.activity is None or item.uncertainty is None:
                continue
            weight = item.activity / total
            terms.update({
                source: terms.get(source, 0.0) + weight * contribution
                for source, contribution in item.uncertainty.terms.items()
            })
            systematic.extend(
                scale_systematic_intervals(item.uncertainty.systematic, weight)
            )
            unquantified.extend(item.uncertainty.unquantified)
        return uncertainty_record(
            terms,
            systematic=tuple(systematic),
            unquantified=tuple(unquantified),
        )

    envelope_status: str | None = None
    trace_fractions: Mapping[str, float] = {}
    trace_activity_estimates: dict[str, TraceActivityEstimate] = {}
    major_bias_flags: dict[str, TraceMajorBiasFlag] = {}
    trace_parent_refusals: dict[str, TraceGasChannelRefusal] = {}
    excluded_traces: dict[str, list[str]] = {}
    allowed_trace_parents = (
        set(parent_oxides)
        if parent_oxides_explicit
        else set(_REACTION_PARENT_OXIDES)
    )
    if composition_wt_pct is not None:
        from openimcc.model import (
            _require_mqm_candidate_scope,
            evaluate as evaluate_melt,
        )

        declared_major_weights: dict[str, float] = {}
        composition_parents = (
            IMCC_PARENT_OXIDES
            if profile_parent_oxides is None
            else profile_parent_oxides
        )
        for oxide in composition_parents:
            if oxide not in composition_wt_pct:
                continue
            raw_amount = composition_wt_pct[oxide]
            try:
                declared_major_weights[oxide] = float(raw_amount)
            except (OverflowError, TypeError, ValueError) as exc:
                raise ImccCompositionIncompleteError(
                    f"composition value for {oxide} is not a number: {raw_amount!r}"
                ) from exc
        if any(not math.isfinite(amount) for amount in declared_major_weights.values()):
            raise ImccCompositionIncompleteError(
                "composition contains non-finite values"
            )
        if any(amount < 0.0 for amount in declared_major_weights.values()):
            raise ImccCompositionIncompleteError(
                "composition contains negative values"
            )

        unsupported = {
            name: raw_amount
            for name, raw_amount in composition_wt_pct.items()
            if name not in composition_parents
            and trace_component_rule(name) is None
        }
        unsupported_requires_refusal = False
        for raw_amount in unsupported.values():
            finite_zero = False
            if is_declared_real_scalar(raw_amount, allow_numeric_str=True):
                try:
                    amount = float(raw_amount)
                except (OverflowError, TypeError, ValueError):
                    pass
                else:
                    finite_zero = math.isfinite(amount) and amount == 0.0
            if not finite_zero:
                unsupported_requires_refusal = True
                break
        if unsupported_requires_refusal:
            non_parent_composition = {
                name: amount
                for name, amount in composition_wt_pct.items()
                if name not in composition_parents
            }
            # Use the selected melt basis for the refusal. A key known to the
            # default pack may still be unsupported by this profile's pack.
            evaluate_melt(
                non_parent_composition,
                T,
                profile=selected_profile,
                basis_type="wt",
            )

        melt_composition = {
            name: amount
            for name, amount in composition_wt_pct.items()
            if name in composition_parents or trace_component_rule(name) is not None
        }
        declared_moles, _ = trace_fractions_from_wt(melt_composition)
        composition_moles = dict(declared_moles)
        candidate = (
            selected_profile.melt_pack.mqm_candidate
            if selected_profile is not None
            else None
        )
        if candidate is not None:
            _require_mqm_candidate_scope(
                composition_parents,
                np.asarray(
                    [
                        composition_moles.get(name, 0.0)
                        for name in composition_parents
                    ],
                    dtype=float,
                ),
                candidate,
            )
        # Convert elemental inputs onto the oxide formula-unit basis before
        # resolving their gas parents. When both forms are present, their
        # amounts add on that formula-unit basis. The oxide-equivalent weight
        # adds oxygen mass before formula-mole normalization. The gas parent is
        # the redox free-species activity, not the total formula fraction.
        # Sanity: the reviewer's 0.05 wt% Li hand check gives a(Li2O)=6.10e-7
        # (apparent gamma=2.8e-4) because Li sits in Li2SiO3.
        for element in ("Li", "Zn"):
            if element not in melt_composition:
                continue
            element_moles = composition_moles.pop(element)
            oxide, oxide_moles, cations_per_oxide = element_to_parent_oxide(
                element, element_moles
            )
            oxide_rule = trace_component_rule(oxide)
            assert oxide_rule is not None
            composition_moles[oxide] = (
                composition_moles.get(oxide, 0.0) + oxide_moles
            )
            melt_composition[oxide] = (
                float(melt_composition.get(oxide, 0.0))
                + oxide_moles * oxide_rule.molar_mass_g_mol
            )
            melt_composition.pop(element)
        total_moles = math.fsum(composition_moles.values())
        trace_fractions = {
            name: amount / total_moles
            for name, amount in composition_moles.items()
            if (
                amount > 0.0
                and name not in profile_melt_parents
                and trace_component_rule(name) is not None
            )
        }
        if trace_fractions or profile_added_melt_parents:
            melt_result = evaluate_melt(
                melt_composition,
                T,
                profile=profile,
                basis_type="wt",
                allow_extrapolation=True,
                allow_out_of_envelope=True,
            )
            activity_uncertainties.update(
                getattr(melt_result, "uncertainty", None) or {}
            )
            envelope_status = getattr(
                getattr(melt_result, "labels", None), "envelope_status", None
            )
            if profile_added_melt_parents:
                act.update(
                    {
                        name: melt_result.activity(name)
                        for name in selected_profile.melt_pack.parent_oxides
                    }
                )
            major_bias_flags = {
                item.major_oxide: item
                for item in melt_result.labels.notices
                if isinstance(item, TraceMajorBiasFlag)
            }
            trace_melt_pack = None
            trace_redox_pack = None
            if profile is not None:
                from openimcc.profiles import _resolve_profile

                trace_profile = _resolve_profile(profile)
                trace_melt_pack = trace_profile.melt_pack
                if trace_profile.redox_pack_path is not None:
                    trace_redox_pack = trace_profile.redox_pack
            memo = _TraceRedoxMemo(default_packs=profile is None)
            for oxide, x_trace in trace_fractions.items():
                trace_rule = trace_component_rule(oxide)
                carrier = trace_rule.gas_parent_oxide
                if parent_oxides_explicit and carrier and carrier not in allowed_trace_parents:
                    excluded_traces.setdefault(carrier, []).append(oxide)
                    continue
                element = trace_rule.review_gamma_element
                bischof = element in {"Ga", "In"}
                # The Bischof fractions use declared oxides and sample mass.
                # Oxygen added for Li and Zn gas parents belongs to neither.
                activity_moles = declared_moles if bischof else composition_moles
                estimate, _, _ = _resolve_trace_activity(
                    oxide,
                    x_trace,
                    activity_moles,
                    T,
                    fO2_bar=p_O2,
                    melt_pack=trace_melt_pack,
                    loaded_redox_pack=trace_redox_pack,
                    memo=memo,
                )
                if bischof and estimate.activity is not None:
                    fragment_row = next(
                        row
                        for row in load_activity_fragment(element)["rows"]
                        if row.get("parent_oxide") == oxide
                    )
                    parent_row = _nearest_interval_row(
                        datapack.oxide_df, oxide + "(l)", T, True
                    )
                    # The opt-in row already has the measured Bischof KEMS
                    # standard; applying this conversion again would count
                    # the same standard shift twice. The default NASA liquid
                    # row instead needs the measured liquid activity converted
                    # onto its reference before the gas reaction is evaluated.
                    if (
                        str(parent_row["Ref"]) != "BISCHOF-KEMS-2023"
                        and carrier in allowed_trace_parents
                        and carrier not in act
                    ):
                        slope, intercept = {
                            "Ga": (112079.0, 40.3),
                            "In": (90606.0, 33.1),
                        }[element]
                        gas_row = _nearest_interval_row(
                            datapack.gas_df, f"{element}(g)", T, True
                        )
                        oxygen_row = _nearest_interval_row(
                            datapack.gas_df, "O2(g)", T, True
                        )
                        nasa_parent_k_log = -(
                            2.0 * _janaf_gibbs(T, gas_row)
                            + 1.5 * _janaf_gibbs(T, oxygen_row)
                            - _lamor_gibbs(T, parent_row)
                        ) / (R_J_MOL_K * T)
                        bischof_parent_k_log = 2.0 * (
                            -slope / T + intercept
                        )
                        # Premise: the measured KEMS activity and the NASA
                        # liquid activity represent the same chemical potential:
                        # G_NASA + RT ln(a_NASA) = G_KEMS + RT ln(a_KEMS).
                        # Therefore a_NASA = a_KEMS*exp((G_KEMS-G_NASA)/RT).
                        # For M2O3(l) = 2M(g)+3/2O2(g), log K°=(G_parent-
                        # G_products)/(RT), so ln(a_NASA/a_KEMS) is exactly
                        # ln K_Bischof - ln K_NASA. R has J mol^-1 K^-1 and
                        # G has J mol^-1, making the exponent dimensionless.
                        # At 1674 K, the In conversion is about 0.00112.
                        conversion_row_id = str(fragment_row["row"])
                        conversion_log_ratio = (
                            bischof_parent_k_log - nasa_parent_k_log
                        )
                        conversion_failure: str | None = None
                        try:
                            standard_ratio = math.exp(conversion_log_ratio)
                        except (OverflowError, ValueError) as exc:
                            standard_ratio = 0.0
                            conversion_failure = f"{type(exc).__name__}: {exc}"
                        if (
                            conversion_failure is None
                            and (not math.isfinite(standard_ratio) or standard_ratio <= 0.0)
                        ):
                            conversion_failure = (
                                "conversion factor is not finite and positive"
                            )
                        converted_activity = (
                            estimate.activity * standard_ratio
                            if conversion_failure is None
                            else 0.0
                        )
                        converted_activity_range = (
                            (
                                estimate.activity_range[0] * standard_ratio,
                                estimate.activity_range[1] * standard_ratio,
                            )
                            if conversion_failure is None
                            and estimate.activity_range is not None
                            else None
                        )
                        if conversion_failure is None and (
                            not math.isfinite(converted_activity)
                            or converted_activity <= 0.0
                            or (
                                converted_activity_range is not None
                                and any(
                                    not math.isfinite(value) or value <= 0.0
                                    for value in converted_activity_range
                                )
                            )
                        ):
                            conversion_failure = (
                                "converted activity is outside the finite positive float range"
                            )
                        if conversion_failure is not None:
                            refusal = (
                                "Bischof KEMS-to-NASA parent-standard conversion "
                                f"row {conversion_row_id} refused; violated axes: "
                                f"temperature_K; {conversion_failure}"
                            )
                            trace_activity_estimates[oxide] = replace(
                                estimate,
                                activity=None,
                                activity_range=None,
                                code="trace_refused_nasa_standard_conversion",
                                reference=refusal,
                                violated_axes=("temperature_K",),
                                source_row_id=conversion_row_id,
                            )
                            continue
                        fit_window_low, fit_window_high = map(
                            float, fragment_row["temperature_window_K"]
                        )
                        in_fit_window = fit_window_low <= T <= fit_window_high
                        fit_window_label = (
                            f"{fit_window_low:g}–{fit_window_high:g} K"
                        )
                        from openimcc.review_gamma_activity import (
                            evaluate_review_gamma_activity,
                        )
                        fit_result = evaluate_review_gamma_activity(
                            element,
                            activity_moles,
                            T,
                            parent_oxide=oxide,
                            fO2_bar=p_O2,
                        )
                        unknown_fit_checks = {
                            "oxygen_fugacity_window_unchecked",
                            "oxygen_fugacity_window_unreported",
                        }
                        failed_fit_checks = tuple(
                            axis for axis in fit_result.notice.violated_axes
                            if axis not in unknown_fit_checks
                        )
                        unknown_checks = tuple(
                            axis for axis in fit_result.notice.violated_axes
                            if axis in unknown_fit_checks
                        )
                        fit_check_status = "; ".join(
                            part
                            for part in (
                                (
                                    "out of domain: "
                                    + ", ".join(failed_fit_checks)
                                    if failed_fit_checks
                                    else ""
                                ),
                                (
                                    "DEPENDS: " + ", ".join(unknown_checks)
                                    if unknown_checks
                                    else ""
                                ),
                            )
                            if part
                        )
                        if not fit_check_status:
                            conversion_range = (
                                f"inside the {fit_window_label} KEMS fit window"
                            )
                        elif not in_fit_window:
                            conversion_range = (
                                f"extrapolated outside the "
                                f"{fit_window_label} KEMS fit window; {fit_check_status}"
                            )
                        else:
                            conversion_range = fit_check_status
                        recommendation = (
                            "Applied the Bischof KEMS-to-NASA parent-standard conversion: "
                            "nasa_standard_activity_ratio_v1; review-γ activity "
                            "multiplied by the full activity ratio a_NASA/a_KEMS="
                            f"{standard_ratio:.12g} ({conversion_range}); "
                            "the ratio is exp((G_KEMS-G_NASA)/(RT))."
                        )
                        nasa_reference = estimate.reference
                        if nasa_reference is not None:
                            nasa_reference = nasa_reference.replace(
                                str(fragment_row["parent_standard_state"]),
                                f"pure liquid {oxide} on the NASA standard "
                                "(Bischof KEMS conversion v1)",
                            )
                        estimate = replace(
                            estimate,
                            code="nasa_standard_converted_activity_v1",
                            reference=nasa_reference,
                            activity=converted_activity,
                            activity_range=converted_activity_range,
                            parent_liquid_standard_offset=ParentLiquidStandardOffset(
                                code="parent_liquid_standard_offset",
                                factor=standard_ratio,
                                recommendation=recommendation,
                            ),
                        )
                trace_activity_estimates[oxide] = estimate

            carrier_estimates: dict[str, list[TraceActivityEstimate]] = {}
            for oxide, estimate in trace_activity_estimates.items():
                carrier = trace_component_rule(oxide).gas_parent_oxide
                if carrier is not None:
                    carrier_estimates.setdefault(carrier, []).append(estimate)
            review_gamma_standard_mismatches = {
                "Ag2O": (
                    "review-γ uses Assal (1997) liquid AgO0.5, while the gas "
                    "parent uses P672-Ag2O-LFS; no shipped standard conversion "
                    "is available"
                ),
                "Sb2O3": (
                    "review-γ uses Barin (1973) liquid Sb2O3, while the gas "
                    "parent uses P672-Sb2O3-LFS; no shipped standard conversion "
                    "is available"
                ),
                "Tl2O": (
                    "review-γ uses Lamoreaux (1987) liquid Tl2O, while the gas "
                    "parent uses the Pankratz P672 Tl2O row; no shipped standard "
                    "conversion is available"
                ),
            }
            for carrier, estimates in carrier_estimates.items():
                refused_estimates = tuple(
                    item for item in estimates if item.activity is None
                )
                if refused_estimates:
                    if carrier in act:
                        continue
                    trace_parent_refusals[carrier] = TraceGasChannelRefusal(
                        carrier,
                        "trace refused: " + "; ".join(
                            item.reference or item.code
                            for item in refused_estimates
                        ),
                        triggers=tuple(dict.fromkeys(
                            item.oxide for item in refused_estimates
                        )),
                    )
                    if carrier in allowed_trace_parents:
                        act[carrier] = 0.0
                    continue
                if carrier in act:
                    if (
                        carrier == "P2O5"
                        and carrier in provided_parent_activities
                    ):
                        expected_activity = math.fsum(
                            item.activity for item in estimates
                        )
                        if not math.isclose(
                            act[carrier], expected_activity,
                            rel_tol=1.0e-12, abs_tol=1.0e-15,
                        ):
                            trace_parent_refusals[carrier] = TraceGasChannelRefusal(
                                carrier,
                                "the supplied P2O5 activity differs from the "
                                "Jung-Hudon P2O5(l) trace estimate; the S/P "
                                "extension uses the incompatible half-P4O10(cr) "
                                "standard",
                                triggers=("P2O5",),
                            )
                        else:
                            activity_uncertainties[carrier] = summed_trace_uncertainty(
                                estimates
                            )
                    continue

                if carrier in _GAS_PHASE_PARENT_ROWS:
                    gas_ready_estimates = tuple(
                        item
                        for item in estimates
                        if (
                            item.oxide == "S"
                            and trace_component_rule(item.oxide).activity_fragment
                            == "S"
                        )
                    )
                    if gas_ready_estimates:
                        if carrier in allowed_trace_parents:
                            act[carrier] = math.fsum(
                                item.activity for item in gas_ready_estimates
                            )
                            activity_uncertainties[carrier] = summed_trace_uncertainty(
                                gas_ready_estimates
                            )
                        continue
                    triggers = tuple(item.oxide for item in estimates)
                    source = ", ".join(triggers)
                    if carrier == "S2":
                        reason = (
                            f"{source} supplies a liquid melt fraction, but gas "
                            "channels require a(S2)=f(S2)/p° on JANAF 1-bar "
                            "S2(g); no SO3-to-S2 fugacity model is available"
                        )
                    else:
                        reason = (
                            f"{source} supplies a melt mole fraction, but gas "
                            f"channels require f({carrier})/p° on JANAF 1-bar "
                            f"{carrier}(g); no {carrier} fugacity model is available"
                        )
                    trace_parent_refusals[carrier] = TraceGasChannelRefusal(
                        carrier, reason, triggers=triggers
                    )
                    if carrier in allowed_trace_parents:
                        act[carrier] = 0.0
                    continue

                if carrier in review_gamma_standard_mismatches:
                    trace_parent_refusals[carrier] = TraceGasChannelRefusal(
                        carrier,
                        review_gamma_standard_mismatches[carrier],
                        triggers=tuple(item.oxide for item in estimates),
                    )
                    if carrier in allowed_trace_parents:
                        act[carrier] = 0.0
                    continue

                if carrier in allowed_trace_parents:
                    act[carrier] = math.fsum(
                        item.activity for item in estimates
                    )
                    activity_uncertainties[carrier] = summed_trace_uncertainty(
                        estimates
                    )

    missing_activity_parents = {
        name for name in parent_oxides
        if name not in provided_parent_activities
        and (name in IMCC_PARENT_OXIDES or name not in act)
        and not (
            composition_wt_pct is not None
            and name in composition_parents
            and (name not in composition_wt_pct or float(composition_wt_pct[name]) == 0.0)
        )
        and not (profile_added_melt_parents and name in profile_melt_parents)
    }
    if reactions is None or (include_ions and requested_channels):
        reactions, omitted_channels = _default_reactions(
            tuple(dict.fromkeys((*act, *parent_oxides))), datapack, T
        )

    if requested_channels == ():
        for name, activity in act.items():
            if not math.isfinite(activity) or activity < 0.0:
                raise ValueError(
                    f"activity of {name!r} must be finite and >= 0, got {activity}"
                )

    omitted_channels = dict(omitted_channels)
    excluded_channels: dict[str, TraceGasChannelRefusal] = {}
    if excluded_traces:
        # Default selection skips absent parents. Check their rows without
        # evaluating an excluded standard or adding it to the pressure solve.
        gas_rows = set(datapack.gas_df.index)
        oxide_rows = set(datapack.oxide_df.index)
        neutrals = {name: name for name in _GAS_REACTIONS}
        if include_ions:
            for neutral, ion in (
                *_active_ion_pairs(datapack, _GAS_IONIZATION_PAIRS),
                *_active_ion_pairs(datapack, _GAS_ELECTRON_ATTACHMENTS),
            ):
                if neutral in _GAS_REACTIONS:
                    neutrals[ion] = neutral
        for species, neutral in neutrals.items():
            if requested_channels is not None and species not in requested_channels:
                continue
            parent = _GAS_REACTIONS[neutral][0]
            side = _side_parent(neutral)
            parents = {parent, side} - {"", None}
            excluded = sorted(parents & excluded_traces.keys())
            if not excluded:
                continue
            triggers = tuple(name for key in excluded for name in excluded_traces[key])
            reason = (
                f"{', '.join(triggers)} excluded by parent_oxides; "
                f"add {', '.join(excluded)} to parent_oxides and supply compatible activities"
            )
            missing = sorted(
                key for key in parents - excluded_traces.keys()
                if key not in act or key in missing_activity_parents
            )
            if missing:
                reason += "; missing parent activity: " + ", ".join(missing)
            rows = _missing_channel_rows(neutral, parent, side, gas_rows, oxide_rows, T)
            if rows:
                reason += "; missing from active table: " + ", ".join(rows)
            if "SO3" in triggers and "S" not in triggers:
                reason += "; no SO3-to-S2 fugacity model is available"
            excluded_channels[species] = TraceGasChannelRefusal(
                species, reason, triggers=triggers
            )
        omitted_channels.update(excluded_channels)
        reactions = tuple(item for item in reactions if item[0] not in excluded_channels)

    missing_alkali_halides = [
        f"Na{halogen}/K{halogen} (missing {halogen}2 fugacity)"
        for halogen in ("Cl", "F")
        if halogen in trace_fractions
        and f"{halogen}2" not in provided_parent_activities
    ]
    alkali_trace_notice = (
        "Alkali halide channels such as "
        + ", ".join(missing_alkali_halides)
        + " are omitted; total alkali volatility may be underestimated"
        if missing_alkali_halides else None
    )

    def channel_elements(species: str) -> set[str]:
        formula = re.sub(r"\((?:g|l|s)\)$", "", species)
        formula = re.sub(r"[+-]+$", "", formula)
        return set(re.findall(r"[A-Z][a-z]?", formula))

    def gas_trace_refusal(
        species: str,
        reaction: tuple[str, float, float] | None,
    ) -> TraceGasChannelRefusal | None:
        if reaction is not None:
            oxide, _, _ = reaction
            parents = {oxide, _side_parent(species)}
            mixed = _MIXED_GAS_REACTION_SIDE_PARENTS.get(species)
            if mixed is not None:
                parents.add(mixed[0])
            parent_refusals = tuple(
                (parent, trace_parent_refusals[parent])
                for parent in sorted(
                    parents, key=lambda parent: "" if parent is None else parent
                )
                if parent in trace_parent_refusals
            )
            if parent_refusals:
                triggers = tuple(sorted({
                    trigger
                    for _parent, refusal in parent_refusals
                    for trigger in refusal.triggers
                }))
                reason = "; ".join(sorted(
                    f"{parent}: {refusal.reason}"
                    for parent, refusal in parent_refusals
                ))
                for trigger in triggers:
                    estimate = trace_activity_estimates.get(trigger)
                    if isinstance(estimate, _UnavailableTraceActivity):
                        notice = _TraceParentNotEvaluated(species, reason, triggers=triggers)
                        notice.cause_code = estimate.cause_code
                        return notice
                return TraceGasChannelRefusal(species, reason, triggers=triggers)
        return None

    if (
        requested_channels is not None
        and len(requested_channels) == 1
        and requested_channels[0] not in excluded_channels
    ):
        selected_refusal = next(
            (
                refusal
                for species in requested_channels
                if (
                    refusal := gas_trace_refusal(
                        species,
                        _GAS_REACTIONS.get(species),
                    )
                ) is not None
            ),
            None,
        )
        if selected_refusal is not None and not (
            "fugacity model is available" in selected_refusal.reason
            or isinstance(selected_refusal, _TraceParentNotEvaluated)
        ):
            raise ImccComponentOutsideDomainError(str(selected_refusal))
    retained_reactions = []
    for gas_name, reaction in reactions:
        refusal = gas_trace_refusal(gas_name, reaction)
        if refusal is None:
            retained_reactions.append((gas_name, reaction))
        else:
            omitted_channels[gas_name] = refusal
    reactions = tuple(retained_reactions)

    retained_reactions = []
    for gas_name, reaction in reactions:
        parents = {reaction[0], _side_parent(gas_name)} - {"", None}
        missing = sorted(
            parent for parent in parents
            if parent in missing_activity_parents
            or (
                parent not in act
                and (
                    parent in {"Cl2", "F2", "S2"}
                    or (requested_channels is not None and len(requested_channels) > 1)
                )
            )
        )
        if missing:
            omitted_channels[gas_name] = "missing parent activity: " + ", ".join(missing)
        else:
            retained_reactions.append((gas_name, reaction))
    reactions = tuple(retained_reactions)
    if requested_channels is None and "P2O5" in act and "S2" not in act:
        omitted_channels.setdefault("PS", "missing parent activity: S2")

    for gas_name, (oxide, _n_gas, _n_O2) in reactions:
        if not oxide:
            continue
        if oxide not in act:
            raise ImccGasSpeciesNotFoundError(
                f"gas channel {gas_name!r} needs parent activity {oxide!r}, "
                "which is not in parent_oxides"
            )
        a_used = act[oxide]
        if not math.isfinite(a_used) or a_used < 0.0:
            raise ValueError(
                f"activity of {oxide!r} must be finite and >= 0, got {a_used}"
            )
        side_key = _side_parent(gas_name)
        if side_key:
            if side_key not in act:
                raise ImccGasSpeciesNotFoundError(
                    f"gas channel {gas_name!r} needs parent activity "
                    f"{side_key!r}, which is not in parent_oxides"
                )
            side_activity = act[side_key]
            if not math.isfinite(side_activity) or side_activity < 0.0:
                raise ValueError(
                    f"activity of {side_key!r} must be finite and >= 0, "
                    f"got {side_activity}"
                )

    # G°(O2, T) is needed only for reactions that produce or consume O2.
    needs_O2_row = any(n_O2 != 0.0 for _, (_, _, n_O2) in reactions) or any(
        species in _HALIDE_REACTIONS
        and species in _SIDE_REACTION_OXIDES
        and _SIDE_REACTION_OXIDES[species][2] != 0.0
        for species, _reaction in reactions
    )
    O2_row = None
    G_O2 = 0.0
    H_O2 = 0.0
    if needs_O2_row:
        O2_row = _nearest_interval_row(
            datapack.gas_df, "O2(g)", T, allow_extrapolation=allow_extrapolation
        )
        G_O2 = _janaf_gibbs(T, O2_row)
        H_O2 = _janaf_enthalpy(T, O2_row)

    result: dict[str, float] = {}
    domain_flags: dict[str, str | None] = {}
    provenance_class: dict[str, str] = {}
    uncertainties: dict[str, UncertaintyRecord | None] = {}
    uncertainty_reasons: dict[str, str] = {}
    liquid_statuses: dict[str, CertificationStatus] = {}
    for gas_name, (oxide, n_gas, n_O2) in reactions:
        activity_coefficients: dict[str, float] = {}
        fO2_coefficient = 0.0
        log_k_coefficient = 0.0
        delta_h_J_mol = 0.0
        flags: list[str] = []
        if (
            oxide == "P2O5" and selected_profile is not None
            and getattr(selected_profile.melt_pack, "_p2o5_channel_status", None)
            == "associates_incomplete"
        ):
            flags.append(
                "p2o5_associates_incomplete: only Mg and Ca phosphates are "
                "represented; no held-out phosphate-capacity or volatility "
                "data have scored this profile"
            )
        if alkali_trace_notice and channel_elements(gas_name) & {"Na", "K"}:
            flags.append(alkali_trace_notice)
        if gas_name == "O2":
            # O2 is the caller-pinned fO2 value, so this channel evaluates no
            # Gibbs row and must never inherit the O2(g) row's domain flag.
            result[gas_name] = p_O2
            uncertainty, reason = _gas_pressure_uncertainty(
                {},
                activity_uncertainties,
                fO2_coefficient=1.0,
                log_k_coefficient=0.0,
                delta_h_J_mol=0.0,
                T_K=T,
                sigma_log_fo2=sigma_log_fo2,
                sigma_T=sigma_T,
                activity_temperature_unquantified=False,
            )
            uncertainties[gas_name] = uncertainty
            if reason is not None:
                uncertainty_reasons[gas_name] = reason
            domain_flags[gas_name] = None
            provenance_class[gas_name] = _result_provenance_authority(
                gas_name, ()
            )
            continue

        gas_species = f"{gas_name}(g)"
        gas_row = _nearest_interval_row(
            datapack.gas_df, gas_species, T, allow_extrapolation=allow_extrapolation
        )
        G_gas = _janaf_gibbs(T, gas_row)
        H_gas = _janaf_enthalpy(T, gas_row)
        thermo_gas_gibbs_bands: tuple[tuple[float, float, str], ...] = ()
        thermo_gas_gibbs_sigmas: tuple[tuple[float, str], ...] = ()
        formation_enthalpy_band = _GAS_FORMATION_ENTHALPY_BANDS_J_MOL.get(
            gas_name
        )
        source_table_id = _source_table_identifier(str(gas_row["Ref"]))
        if (
            formation_enthalpy_band is not None
            and source_table_id == "O-012"
        ):
            half_width, source_id = formation_enthalpy_band
            thermo_gas_gibbs_bands = ((-half_width, half_width, source_id),)
        else:
            formation_record = _gas_formation_enthalpy_298_rows().get(
                source_table_id
            )
            if formation_record is not None and "uncertainty_kJ_mol" in formation_record:
                thermo_gas_gibbs_sigmas = ((
                    float(formation_record["uncertainty_kJ_mol"]) * 1000.0,
                    source_table_id,
                ),)
        flag = _outside_interval_flag(gas_species, T, gas_row)
        if flag is not None:
            flags.append(flag)
        _label, continuation_flags = _continuation_info(
            gas_species,
            T,
            gas_row,
            phase="g",
            candidate_notices=datapack._high_temperature_candidate_notices,
        )
        flags.extend(continuation_flags)
        # Rows whose G enters this channel. O2 is appended only when its
        # coefficient in ΔG is not zero.
        pressure_rows: list[tuple[str, pd.Series]] = [("gas", gas_row)]

        if O2_row is not None and (
            n_O2 != 0.0
            or gas_name in _HALIDE_REACTIONS
        ):
            flag = _outside_interval_flag("O2(g)", T, O2_row)
            if flag is not None:
                flags.append(flag)
            _label, continuation_flags = _continuation_info(
                "O2(g)",
                T,
                O2_row,
                phase="g",
                candidate_notices=datapack._high_temperature_candidate_notices,
            )
            flags.extend(continuation_flags)

        oxide_row = None
        H_oxide = 0.0
        if oxide:
            gas_parent_row = _GAS_PHASE_PARENT_ROWS.get(oxide)
            if gas_parent_row:
                if gas_parent_row == gas_species:
                    parent_row = gas_row
                else:
                    parent_row = _nearest_interval_row(
                        datapack.gas_df,
                        gas_parent_row,
                        T,
                        allow_extrapolation=allow_extrapolation,
                    )
                G_oxide = _janaf_gibbs(T, parent_row)
                H_oxide = _janaf_enthalpy(T, parent_row)
                pressure_rows.append(("gas", parent_row))
                flag = (
                    None
                    if gas_parent_row == gas_species
                    else _outside_interval_flag(gas_parent_row, T, parent_row)
                )
            else:
                oxide_name = _parent_standard_row(oxide, T)
                oxide_row = _oxide_row_for_T(
                    datapack.oxide_df,
                    oxide_name,
                    T,
                    allow_extrapolation=allow_extrapolation,
                )
                G_oxide = _lamor_gibbs(T, oxide_row)
                H_oxide = _lamor_enthalpy(T, oxide_row)
                pressure_rows.append(("oxide", oxide_row))
                flag = _outside_interval_flag(oxide_name, T, oxide_row)
            a_oxide = act[oxide]
            parent_present = a_oxide != 0.0
            if parent_present and flag is not None:
                flags.append(flag)
            oxide_flag_start = len(flags)
            if parent_present and oxide_row is not None:
                parent_phase = "s" if str(oxide_row["state"]) == "s" else "l"
                _label, continuation_flags = _continuation_info(
                    oxide_name,
                    T,
                    oxide_row,
                    phase=parent_phase,
                    candidate_notices=datapack._high_temperature_candidate_notices,
                    redox_pack=selected_redox_pack,
                )
                flags.extend(continuation_flags)
            if parent_present and oxide_row is not None and oxide_name in {
                record.species for record in liquid_reference_records()
            }:
                flags[oxide_flag_start:] = _liquid_reference_flags(
                    oxide_name,
                    T,
                    flags[oxide_flag_start:],
                    selected_row=oxide_row,
                    channel=gas_name,
                    composition_wt_pct=composition_wt_pct,
                    statuses=liquid_statuses,
                )
        else:
            G_oxide = 0.0
            a_oxide = 1.0

        hydrogen_halide_parent = _HYDROGEN_HALIDE_PARENTS.get(gas_name)
        mixed_side_parent = _MIXED_GAS_REACTION_SIDE_PARENTS.get(gas_name)
        if hydrogen_halide_parent:
            # 1/2 H2(g) + 1/2 X2(g) = HX(g); both activities use their
            # JANAF 1-bar gas references, and no oxygen enters the reaction.
            side_row_name = _parent_standard_row(hydrogen_halide_parent)
            side_row = _nearest_interval_row(
                datapack.gas_df,
                side_row_name,
                T,
                allow_extrapolation=allow_extrapolation,
            )
            G_side = _janaf_gibbs(T, side_row)
            H_side = _janaf_enthalpy(T, side_row)
            pressure_rows.append(("gas", side_row))
            flag = _outside_interval_flag(side_row_name, T, side_row)
            if flag is not None:
                flags.append(flag)
            dG = G_gas - n_gas * G_oxide - 0.5 * G_side
            delta_h_J_mol = H_gas - n_gas * H_oxide - 0.5 * H_side
            activity_coefficients = {
                parent: coefficient
                for parent, coefficient in (
                    (oxide, n_gas),
                    (hydrogen_halide_parent, 0.5),
                )
                if parent and coefficient != 0.0
            }
            log_k_coefficient = 1.0
            Kp = _finite_equilibrium_exp(-dG / (R_J_MOL_K * T))
            p_gas = Kp * a_oxide**n_gas * act[hydrogen_halide_parent]**0.5
        else:
            side_reactant = _SIDE_REACTION_OXIDES.get(gas_name)
        if not hydrogen_halide_parent and side_reactant:
            # Side-reaction rows balance the main parent plus another oxide.
            # The side table gives the extra oxide and O2 coefficients;
            # with product coefficient one, Kp puts product-side oxygen in
            # the denominator, so the pO2 exponent is -n_O2.
            side_oxide, n_oxide, side_n_O2 = side_reactant
            side_name = f"{side_oxide}(l)"
            side_row = _oxide_row_for_T(
                datapack.oxide_df,
                side_name,
                T,
                allow_extrapolation=allow_extrapolation,
            )
            G_side_oxide = _lamor_gibbs(T, side_row)
            H_side_oxide = _lamor_enthalpy(T, side_row)
            pressure_rows.append(("oxide", side_row))
            if side_n_O2 != 0.0 and O2_row is not None and (
                n_O2 != 0.0 or gas_name in _HALIDE_REACTIONS
            ):
                pressure_rows.append(("gas", O2_row))
            if act[side_oxide] != 0.0:
                flag = _outside_interval_flag(side_name, T, side_row)
                if flag is not None:
                    flags.append(flag)
                _label, continuation_flags = _continuation_info(
                    side_name,
                    T,
                    side_row,
                    phase="l",
                    candidate_notices=datapack._high_temperature_candidate_notices,
                    redox_pack=selected_redox_pack,
                )
                source_flags = list(continuation_flags)
                if side_name in {record.species for record in liquid_reference_records()}:
                    source_flags = _liquid_reference_flags(
                        side_name,
                        T,
                        source_flags,
                        selected_row=side_row,
                        channel=gas_name,
                        composition_wt_pct=composition_wt_pct,
                        statuses=liquid_statuses,
                    )
                flags.extend(source_flags)
            # The side table carries complete oxygen stoichiometry for new
            # halides whose reaction tuple has a zero O2 slot. Existing Na/K
            # rows keep using their tuple coefficient and unchanged arithmetic.
            side_G_O2 = (
                G_O2 if n_O2 != 0.0 or gas_name in _HALIDE_REACTIONS else 0.0
            )
            dG = G_gas + side_n_O2 * side_G_O2 - n_oxide * G_side_oxide - n_gas * G_oxide
            delta_h_J_mol = (
                H_gas + side_n_O2 * H_O2
                - n_oxide * H_side_oxide - n_gas * H_oxide
            )
            activity_coefficients = {
                parent: coefficient
                for parent, coefficient in (
                    (side_oxide, n_oxide),
                    (oxide, n_gas),
                )
                if parent and coefficient != 0.0
            }
            fO2_coefficient = -side_n_O2
            log_k_coefficient = 1.0
            Kp = _finite_equilibrium_exp(-dG / (R_J_MOL_K * T))
            log_pressure = (
                _log_mass_action_power(float(Kp), 1.0)
                + _log_mass_action_power(act[side_oxide], n_oxide)
                + _log_mass_action_power(a_oxide, n_gas)
                - _log_mass_action_power(p_O2, side_n_O2)
            )
            p_gas = _finite_mass_action_pressure(
                lambda: (
                    Kp
                    * act[side_oxide] ** n_oxide
                    * a_oxide**n_gas
                    / p_O2**side_n_O2
                ),
                log_pressure,
                gas_name,
            )
        elif mixed_side_parent:
            side_parent, n_side = mixed_side_parent
            side_name = _parent_standard_row(side_parent)
            side_row = _nearest_interval_row(
                datapack.gas_df,
                side_name,
                T,
                allow_extrapolation=allow_extrapolation,
            )
            G_side = _janaf_gibbs(T, side_row)
            H_side = _janaf_enthalpy(T, side_row)
            pressure_rows.append(("gas", side_row))
            if n_O2 != 0.0 and O2_row is not None:
                pressure_rows.append(("gas", O2_row))
            flag = _outside_interval_flag(side_name, T, side_row)
            if flag is not None:
                flags.append(flag)
            # P2O5(l) + S2(g) = 2 PS(g) + 5/2 O2(g). The tuple coefficients
            # are per mole of P2O5; solve mass action for the two PS products.
            dG = n_gas * G_gas + n_O2 * G_O2 - G_oxide - n_side * G_side
            delta_h_J_mol = (
                n_gas * H_gas + n_O2 * H_O2 - H_oxide - n_side * H_side
            )
            activity_coefficients = {
                parent: coefficient
                for parent, coefficient in (
                    (oxide, 1.0 / n_gas),
                    (side_parent, n_side / n_gas),
                )
                if parent and coefficient != 0.0
            }
            fO2_coefficient = -n_O2 / n_gas
            log_k_coefficient = 1.0 / n_gas
            Kp = _finite_equilibrium_exp(-dG / (R_J_MOL_K * T))
            log_pressure = (
                _log_mass_action_power(float(Kp), 1.0)
                + _log_mass_action_power(a_oxide, 1.0)
                + _log_mass_action_power(act[side_parent], n_side)
                - _log_mass_action_power(p_O2, n_O2)
            ) / n_gas
            p_gas = _finite_mass_action_pressure(
                lambda: (
                    Kp
                    * a_oxide
                    * act[side_parent] ** n_side
                    / p_O2**n_O2
                ) ** (1.0 / n_gas),
                log_pressure,
                gas_name,
            )
        elif not hydrogen_halide_parent and oxide in _GAS_PHASE_PARENT_ROWS:
            # Sulfur tuple: n_S2 S2(g) + n_O2 O2(g) = gas(g).
            # Kp = p_gas / (a_S2**n_S2 * fO2**n_O2), with ΔG° formed from
            # the same balanced reaction; a_S2 is caller-supplied f(S2)/p°.
            if n_O2 != 0.0 and O2_row is not None:
                pressure_rows.append(("gas", O2_row))
            dG = G_gas - n_gas * G_oxide - n_O2 * G_O2
            delta_h_J_mol = H_gas - n_gas * H_oxide - n_O2 * H_O2
            activity_coefficients = {oxide: n_gas}
            fO2_coefficient = n_O2
            log_k_coefficient = 1.0
            Kp = _finite_equilibrium_exp(-dG / (R_J_MOL_K * T))
            log_pressure = (
                _log_mass_action_power(float(Kp), 1.0)
                + _log_mass_action_power(a_oxide, n_gas)
                + _log_mass_action_power(p_O2, n_O2)
            )
            p_gas = _finite_mass_action_pressure(
                lambda: Kp * (a_oxide**n_gas) * (p_O2**n_O2),
                log_pressure,
                gas_name,
            )
        elif not hydrogen_halide_parent:
            # Condensed-parent reaction (1): oxide(l) = n_gas*gas(g) +
            # n_O2*O2(g). Keep its established arithmetic path unchanged.
            if n_O2 != 0.0 and O2_row is not None:
                pressure_rows.append(("gas", O2_row))
            dG = n_gas * G_gas + n_O2 * G_O2 - G_oxide
            delta_h_J_mol = n_gas * H_gas + n_O2 * H_O2 - H_oxide
            activity_coefficients = {oxide: 1.0 / n_gas} if oxide else {}
            fO2_coefficient = -n_O2 / n_gas
            log_k_coefficient = 1.0 / n_gas
            Kp = _finite_equilibrium_exp(-dG / (R_J_MOL_K * T))
            log_pressure = (
                _log_mass_action_power(float(Kp), 1.0)
                + _log_mass_action_power(a_oxide, 1.0)
                - _log_mass_action_power(p_O2, n_O2)
            ) / n_gas
            p_gas = _finite_mass_action_pressure(
                lambda: (Kp * a_oxide / (p_O2**n_O2)) ** (1.0 / n_gas),
                log_pressure,
                gas_name,
            )
        result[gas_name] = float(p_gas)
        zero_parent = next(
            (
                parent
                for parent, coefficient in activity_coefficients.items()
                if coefficient > 0.0 and act.get(parent) == 0.0
            ),
            None,
        )
        zero_reason = (
            f"pressure is zero because parent activity {zero_parent} is zero"
            if zero_parent is not None
            else None
        )
        uncertainty, reason = _gas_pressure_uncertainty(
            activity_coefficients,
            activity_uncertainties,
            fO2_coefficient=fO2_coefficient,
            log_k_coefficient=log_k_coefficient,
            delta_h_J_mol=delta_h_J_mol,
            T_K=T,
            sigma_log_fo2=sigma_log_fo2,
            sigma_T=sigma_T,
            activity_temperature_unquantified=(
                composition_wt_pct is not None
                and bool(activity_coefficients)
            ),
            thermo_gas_gibbs_bands_J_mol=thermo_gas_gibbs_bands,
            thermo_gas_gibbs_sigmas_J_mol=thermo_gas_gibbs_sigmas,
            zero_reason=zero_reason,
        )
        uncertainties[gas_name] = uncertainty
        if reason is not None:
            uncertainty_reasons[gas_name] = reason
        elements = channel_elements(gas_name) - {"O"}
        channel_estimates = tuple(
            estimate
            for oxide_name, estimate in trace_activity_estimates.items()
            if elements & set(re.findall(r"[A-Z][a-z]?", oxide_name)) - {"O"}
        )
        channel_major_flags: list[TraceMajorBiasFlag] = []
        major_parents = {oxide, _side_parent(gas_name)}
        mixed_parent = _MIXED_GAS_REACTION_SIDE_PARENTS.get(gas_name)
        if mixed_parent is not None:
            major_parents.add(mixed_parent[0])
        for major_parent in sorted(
            major_parents, key=lambda parent: "" if parent is None else parent
        ):
            major_flag = major_bias_flags.get(major_parent)
            if major_flag is not None:
                channel_major_flags.append(major_flag)
        # Report every biased reaction parent. Sort by its conservative
        # contribution to log10 pressure (|reaction coefficient| times that
        # parent's bias bound, matching uncertainty propagation), then oxide
        # name. The first flag is the primary when callers need one value;
        # each flag keeps its own parent-specific, unscaled bound.
        channel_major_flags.sort(
            key=lambda item: (
                -abs(activity_coefficients.get(item.major_oxide, 1.0))
                * item.bias_bound_dex,
                item.major_oxide,
            )
        )
        if channel_estimates:
            domain_flags[gas_name] = TraceActivityFlag(
                channel_estimates,
                context="gas",
                prior_flags=tuple(flags),
                major_flags=tuple(channel_major_flags),
            )
        elif channel_major_flags:
            if len(channel_major_flags) == 1:
                first_major_flag = channel_major_flags[0]
                domain_flags[gas_name] = TraceMajorBiasFlag(
                    first_major_flag.major_oxide,
                    first_major_flag.x_free,
                    first_major_flag.bias_bound_dex,
                    first_major_flag.scoreable,
                    limiting_bound_dex=first_major_flag.limiting_bound_dex,
                    limiting_cap_dex=first_major_flag.limiting_cap_dex,
                    prior_flags=tuple(dict.fromkeys((
                        *first_major_flag.prior_flags,
                        *flags,
                    ))),
                    additional_major_flags=first_major_flag.additional_major_flags,
                    envelope_flags=first_major_flag.envelope_flags,
                )
            else:
                first_major_flag = channel_major_flags[0]
                melt_prior_flags = tuple(
                    prior_flag
                    for major_flag in channel_major_flags
                    for prior_flag in major_flag.prior_flags
                )
                parent_flag_text = tuple(
                    str(major_flag) for major_flag in channel_major_flags[1:]
                )
                domain_flags[gas_name] = TraceMajorBiasFlag(
                    first_major_flag.major_oxide,
                    first_major_flag.x_free,
                    first_major_flag.bias_bound_dex,
                    all(item.scoreable for item in channel_major_flags),
                    limiting_bound_dex=first_major_flag.limiting_bound_dex,
                    limiting_cap_dex=first_major_flag.limiting_cap_dex,
                    prior_flags=tuple(dict.fromkeys((
                        *melt_prior_flags,
                        *parent_flag_text,
                        *flags,
                    ))),
                    additional_major_flags=tuple(channel_major_flags[1:]),
                    envelope_flags=first_major_flag.envelope_flags,
                )
        else:
            domain_flags[gas_name] = "; ".join(flags) or None
        provenance_class[gas_name] = _channel_provenance(
            gas_name, datapack, pressure_rows
        )

    if include_ions and requested_channels != ():
        _add_ion_channels(
            result,
            domain_flags,
            provenance_class,
            datapack,
            T,
            allow_extrapolation,
        )
        for species, pressure in result.items():
            if species in uncertainties:
                continue
            if pressure == 0.0:
                uncertainties[species] = None
                uncertainty_reasons[species] = (
                    "pressure is exactly zero; log10 uncertainty is undefined"
                )
                continue
            unquantified = [
                "thermo_data",
                "ion_equilibrium_closure",
                "ion_activity_propagation",
            ]
            if sigma_log_fo2 is None:
                unquantified.append("caller_fo2")
            else:
                unquantified.append("ion_fO2_dependence")
            if sigma_T is None:
                unquantified.append("caller_temperature")
            else:
                unquantified.append("ion_temperature_dependence")
            uncertainties[species] = uncertainty_record(
                unquantified=tuple(unquantified)
            )
        closure_neutral_pressure = sum(
            value
            for name, value in result.items()
            if not name.endswith(("+", "-"))
        )

        # Charge balance belongs to the full default gas. Retain requested
        # neutrals and their charge channels only after that closure is solved.
        neutral_names = {
            name for name in result if not name.endswith(("+", "-"))
        }
        neutral_ions = {
            ion
            for neutral, ion in (
                *_active_ion_pairs(datapack, _GAS_IONIZATION_PAIRS),
                *_active_ion_pairs(datapack, _GAS_ELECTRON_ATTACHMENTS),
            )
            if neutral in neutral_names
        }
        if requested_channels is not None:
            requested_neutrals = set(requested_channels) - requested_ions
            unavailable_neutrals = requested_neutrals - result.keys() - omitted_channels.keys()
            if unavailable_neutrals:
                raise ImccGasSpeciesNotFoundError(
                    f"requested gas channels are unavailable for this gas: "
                    f"{sorted(unavailable_neutrals)!r}"
                )
            requested_ions |= neutral_ions & {
                ion
                for neutral, ion in (
                    *_active_ion_pairs(datapack, _GAS_IONIZATION_PAIRS),
                    *_active_ion_pairs(datapack, _GAS_ELECTRON_ATTACHMENTS),
                )
                if neutral in requested_neutrals
            }
            # An ion of a neutral whose trace parent was not evaluated is
            # omitted for the same reason; the other channels still return.
            for neutral, ion in (
                *_active_ion_pairs(datapack, _GAS_IONIZATION_PAIRS),
                *_active_ion_pairs(datapack, _GAS_ELECTRON_ATTACHMENTS),
            ):
                refusal = omitted_channels.get(neutral)
                if (
                    ion in requested_ions
                    and ion not in result
                    and isinstance(refusal, _TraceParentNotEvaluated)
                ):
                    notice = _TraceParentNotEvaluated(
                        ion, refusal.reason, triggers=refusal.triggers
                    )
                    notice.cause_code = refusal.cause_code
                    omitted_channels[ion] = notice
            unavailable_ions = (
                requested_ions - result.keys() - omitted_channels.keys()
            )
            if unavailable_ions:
                raise ImccGasSpeciesNotFoundError(
                    f"requested ion channels are unavailable for this gas: "
                    f"{sorted(unavailable_ions)!r}"
                )
            keep = requested_neutrals | requested_ions | {"e-"}
            result = {name: value for name, value in result.items() if name in keep}
            domain_flags = {
                name: value for name, value in domain_flags.items() if name in keep
            }
            provenance_class = {
                name: value for name, value in provenance_class.items() if name in keep
            }
            uncertainties = {
                name: value for name, value in uncertainties.items() if name in keep
            }
            uncertainty_reasons = {
                name: value
                for name, value in uncertainty_reasons.items()
                if name in keep
            }

        if closure_neutral_pressure > 1.0:
            closure_notice = (
                f"summed neutral pressure {closure_neutral_pressure:.6g} bar "
                "exceeds 1 bar; "
                "ideal-gas ion closure is not credible at this pressure"
            )
            for name, flag in domain_flags.items():
                if name.endswith(("+", "-")):
                    domain_flags[name] = "; ".join(
                        filter(None, (flag, closure_notice))
                    )

    p_species = tuple(
        name for name in ("P", "P2", "P4", "PO", "PO2", "P4O6", "P4O10", "PS")
        if name in result
    )
    p_total = math.fsum(result[name] for name in p_species)
    exceeded = tuple(name for name in p_species if result[name] > 1.0)
    if exceeded or p_total > 1.0:
        notice = PGasPressureNotice(
            "p_gas_exceeds_one_bar_complete_volatilisation",
            "P would leave essentially completely; the fixed-composition dilute "
            "equilibrium is not physical above 1 bar.",
            exceeded or p_species,
            p_total,
        )
        flag = f"{notice.code}: {notice.message}"
        for species in p_species:
            domain_flags[species] = "; ".join(filter(None, (domain_flags.get(species), flag)))

    identity = _gas_result_identity(datapack, profile_name)
    receipt_options = {
        "parent_oxides": requested_parent_oxides,
        "allow_extrapolation": allow_extrapolation,
        "gas_species": gas_species,
        "include_ions": include_ions,
        "composition_wt_pct": composition_wt_pct,
        "strict_pack_standards": strict_pack_standards,
    }
    if sigma_log_fo2 is not None:
        receipt_options["sigma_log_fo2"] = sigma_log_fo2
    if sigma_T is not None:
        receipt_options["sigma_T"] = sigma_T
    gas_result = ImccGasResult(
        result,
        unit="bar",
        domain_flags=domain_flags,
        provenance_class=provenance_class,
        omitted_channels=omitted_channels,
        liquid_reference_status=liquid_statuses,
        uncertainty=uncertainties,
        uncertainty_reasons=uncertainty_reasons,
        _profile_identity=identity,
        _pack_standard_notices=pack_standard_notices,
        _envelope_status=envelope_status,
        receipt=(
            None
            if suppress_receipt
            else build_calculation_receipt(
                request={
                    "activities": activities,
                    "T_K": T_K,
                    "fO2": fO2,
                    "profile": profile_name,
                    "options": {
                        **receipt_options,
                    },
                },
                data_digests=(
                    {"gas": identity[1], "condensate": identity[2]}
                    if identity is not None else {}
                ),
                solver={},
            )
        ),
    )
    return gas_result



_FORMULA_PART = re.compile(r"([A-Z][a-z]?)(\d*)")
# log10(pO2/bar) search bracket. The upper edge (1 bar) is a physical ceiling,
# not a numerical convenience: the effusion law J ∝ p/√(M T) holds only in
# molecular flow, where the mean free path λ ≫ orifice diameter d.
# λ = k_B T / (√2 π σ² p); with σ ≈ 3.6e-10 m at 2000 K, λ ≈ 0.5 µm × (1 bar / p).
# Knudsen orifices are ~0.1–1 mm, so molecular flow (λ/d ≳ 1) already requires a
# total pressure ≲ 1e-3 bar. That total-pressure line is
# ``_KNUDSEN_TOTAL_PRESSURE_BAR``. A root above 1 bar therefore lies far outside
# the model's validity and is refused rather than returned. The lower edge
# (1e-30 bar) is below any physically resolvable oxygen pressure.
_KNUDSEN_TOTAL_PRESSURE_BAR = 1e-3
_OXYGEN_BALANCE_BRACKET = (-30.0, 0.0)


class OxygenBalanceSpeciesMetadata(NamedTuple):
    """Formula and pO2 scaling data for one oxygen-balance gas species."""

    molar_mass: float
    oxygen_atoms: float
    parent_oxygen_demand: float
    pO2_exponent: float


def _formula_atoms(formula: str) -> dict[str, int]:
    """Count atoms in a retained gas or parent-oxide formula."""
    group = re.fullmatch(r"\(([^()]+)\)(\d+)", formula)
    if group:
        subformula, multiplier = group.groups()
        return {
            element: number * int(multiplier)
            for element, number in _formula_atoms(subformula).items()
        }
    parts = _FORMULA_PART.findall(formula)
    if not parts or "".join(element + count for element, count in parts) != formula:
        raise ImccGasOxygenBalanceError(
            f"cannot parse retained formula {formula!r} for oxygen balance"
        )
    atoms: dict[str, int] = {}
    for element, count in parts:
        atoms[element] = atoms.get(element, 0) + int(count or 1)
    return atoms


def oxygen_balance_species_metadata(
    species_parent_oxides: Mapping[str, str | None | Sequence[str]],
    *,
    pO2_exponents: Mapping[str, float] | None = None,
) -> dict[str, OxygenBalanceSpeciesMetadata]:
    """Return formula, parent-demand, and pO2 exponent metadata by species.

    A single parent formula retains the side-reactant rule: other elements in
    mixed products do not carry that parent's oxygen demand. For multiple
    parents, each non-oxygen element must occur in exactly one listed formula;
    its atom count is multiplied by that parent's O/metal ratio. For M_x O_y
    from parent M_a O_b, the pO2 exponent is (y - x*b/a) / 2. Parentless
    oxygen species use y / 2. Supply pO2_exponents to override or define
    custom tables. Mixed products whose elements come from melt oxides should
    list every parent, for example {'AlSiO': ('Al2O3', 'SiO2')}.
    """
    overrides = pO2_exponents or {}
    unknown_overrides = overrides.keys() - species_parent_oxides.keys()
    if unknown_overrides:
        raise ImccGasOxygenBalanceError(
            "pO2 exponent override names are absent from species metadata: "
            f"{sorted(unknown_overrides)}"
        )
    metadata: dict[str, OxygenBalanceSpeciesMetadata] = {}
    for species, parent in species_parent_oxides.items():
        atoms = _formula_atoms(species)
        mass = sum(_ATOMIC_MASS_G_MOL[element] * number for element, number in atoms.items())
        oxygen_atoms = atoms.get("O", 0)
        if isinstance(parent, str) and parent:
            parent_atoms = _formula_atoms(parent)
            parent_elements = set(parent_atoms) - {"O"}
            parent_metals = sum(parent_atoms[element] for element in parent_elements)
            if parent_metals <= 0:
                raise ImccGasOxygenBalanceError(
                    f"parent oxide {parent!r} has no metal atoms for oxygen balance"
                )
            parent_ratio = parent_atoms.get("O", 0) / parent_metals
            parent_element_atoms = sum(
                atoms.get(element, 0) for element in parent_elements
            )
            parent_oxygen = parent_ratio * parent_element_atoms
            exponent = (oxygen_atoms - parent_oxygen) / 2.0
        elif isinstance(parent, Sequence) and not isinstance(parent, str):
            # Premise: each listed parent supplies its assigned product
            # elements congruently. Algebra: demand = Σ n_i(O/metal)_i, then
            # exponent = (product O - demand)/2; demand is O atoms per product
            # molecule and the exponent is dimensionless. AlSiO gives 1.5 +
            # 2 = 3.5 and -1.25; Si2O2 from SiO2 gives demand 4 and -1.
            species_elements = set(atoms) - {"O"}
            parent_ratios: dict[str, list[float]] = {}
            for parent_formula in parent:
                if not isinstance(parent_formula, str) or not parent_formula:
                    raise ImccGasOxygenBalanceError(
                        f"invalid parent oxide for {species!r}: {parent_formula!r}"
                    )
                parent_atoms = _formula_atoms(parent_formula)
                parent_elements = set(parent_atoms) - {"O"}
                supplied_elements = parent_elements & species_elements
                if not supplied_elements:
                    raise ImccGasOxygenBalanceError(
                        f"parent oxide {parent_formula!r} supplies no element "
                        f"of species {species!r}"
                    )
                parent_metals = sum(
                    parent_atoms[element] for element in parent_elements
                )
                if parent_metals <= 0:
                    raise ImccGasOxygenBalanceError(
                        f"parent oxide {parent_formula!r} has no metal atoms "
                        "for oxygen balance"
                    )
                parent_ratio = parent_atoms.get("O", 0) / parent_metals
                for element in supplied_elements:
                    parent_ratios.setdefault(element, []).append(parent_ratio)
            parent_oxygen = 0.0
            for element in sorted(species_elements):
                ratios = parent_ratios.get(element, ())
                if not ratios:
                    raise ImccGasOxygenBalanceError(
                        f"no listed parent oxide supplies element {element!r} "
                        f"of species {species!r}"
                    )
                if len(ratios) > 1:
                    raise ImccGasOxygenBalanceError(
                        f"multiple listed parent oxides supply element "
                        f"{element!r} of species {species!r}"
                    )
                parent_oxygen += atoms[element] * ratios[0]
            exponent = (oxygen_atoms - parent_oxygen) / 2.0
        elif parent is None or parent == "":
            parent_oxygen = 0.0
            exponent = oxygen_atoms / 2.0
        else:
            raise ImccGasOxygenBalanceError(
                f"invalid parent metadata for {species!r}: {parent!r}"
            )
        if species in overrides:
            try:
                exponent = float(overrides[species])
            except (TypeError, ValueError, OverflowError) as exc:
                raise ImccGasOxygenBalanceError(
                    f"invalid pO2 exponent for {species!r}"
                ) from exc
        if not math.isfinite(exponent):
            raise ImccGasOxygenBalanceError(
                f"invalid pO2 exponent for {species!r}: {exponent}"
            )
        metadata[species] = OxygenBalanceSpeciesMetadata(
            mass, oxygen_atoms, parent_oxygen, exponent
        )
    return metadata


def gas_channel_metadata(
    activities: Mapping[str, float] | Sequence[float] | np.ndarray,
    temperature_K: float,
    datapack: ImccGasDatapack,
    *,
    parent_oxides: Sequence[str] | None = None,
    include_ions: bool = False,
) -> Mapping[str, GasChannelMetadata]:
    """Expose selected reaction-channel stoichiometry and table availability.

    Neutral weights reuse :func:`oxygen_balance_species_metadata` and the
    retained reaction tables, including the side-oxide and gas-parent rules
    used by the legacy oxygen balance. Charged channels use full neutral
    formula attribution; their neutral pO2 exponent is not asserted. Parent
    selection, activity vector shape and values, and temperature validation
    follow :func:`evaluate_gas`.
    """
    if not is_declared_real_scalar(temperature_K, allow_numeric_str=True):
        raise ValueError(f"temperature must be a real number, got {temperature_K!r}")
    try:
        temperature = float(temperature_K)
    except OverflowError as exc:
        raise ValueError("temperature must be finite and positive") from exc
    if not math.isfinite(temperature) or temperature <= 0.0:
        raise ValueError(f"temperature must be finite and positive, got {temperature_K}")

    explicit_parents = parent_oxides is not None
    parents = list(IMCC_PARENT_OXIDES if parent_oxides is None else parent_oxides)
    if isinstance(activities, Mapping):
        unknown = sorted(
            name for name in activities
            if name not in _REACTION_PARENT_OXIDES and name not in _GAS_REACTIONS
        )
        if unknown:
            raise ImccGasUnknownActivityError(
                "activity key(s) not a recognised gas parent or species: "
                f"{unknown}"
            )
        if explicit_parents:
            extra = sorted(
                name for name in activities
                if name in _REACTION_PARENT_OXIDES and name not in parents
            )
            if extra:
                raise ValueError(
                    "activity mapping contains recognised parent key(s) "
                    f"{extra} outside parent_oxides; add them to parent_oxides"
                )
        else:
            parents.extend(
                name for name in activities
                if name in _REACTION_PARENT_OXIDES and name not in parents
            )
    def activity_as_float(name: str, value: Any) -> float:
        if not is_declared_real_scalar(value, allow_numeric_str=True):
            raise ValueError(f"activity for {name!r} must be a real number")
        try:
            return float(value)
        except OverflowError as exc:
            raise ValueError(
                f"activity for {name!r} is too large to represent as a float"
            ) from exc

    if isinstance(activities, Mapping):
        activity_values = {
            name: activity_as_float(name, activities[name])
            for name in parents if name in activities
        }
        if not explicit_parents:
            activity_values.update(
                (name, activity_as_float(name, activities[name]))
                for name in activities
                if name in _REACTION_PARENT_OXIDES and name not in activity_values
            )
    else:
        raw = _activity_vector(activities, parents)
        activity_values = {
            name: activity_as_float(name, value)
            for name, value in zip(parents, raw, strict=True)
        }

    channels, omitted = _default_reactions(parents, datapack, temperature)
    selected_by_name = dict(channels)
    selected_by_name.update(
        (name, _GAS_REACTIONS[name]) for name in omitted
    )
    omitted = dict(omitted)
    for name, (parent, _, _) in channels:
        required = {parent, _side_parent(name)} - {"", None}
        missing = required - activity_values.keys()
        if missing:
            omitted[name] = "missing parent activity: " + ", ".join(sorted(missing))
    for species, (parent, _n_gas, _n_o2) in channels:
        if species in omitted:
            continue
        if parent:
            value = activity_values.get(parent)
            if value is None:
                raise ImccGasSpeciesNotFoundError(
                    f"gas channel {species!r} needs parent activity {parent!r}, "
                    "which is not in parent_oxides"
                )
            if not math.isfinite(value) or value < 0.0:
                raise ValueError(
                    f"activity of {parent!r} must be finite and >= 0, got {value}"
                )
        side_parent = _side_parent(species)
        if side_parent:
            value = activity_values.get(side_parent)
            if value is None:
                raise ImccGasSpeciesNotFoundError(
                    f"gas channel {species!r} needs parent activity "
                    f"{side_parent!r}, which is not in parent_oxides"
                )
            if not math.isfinite(value) or value < 0.0:
                raise ValueError(
                    f"activity of {side_parent!r} must be finite and >= 0, got {value}"
                )
    neutral_parents = {
        name: _oxygen_balance_parent(name, reaction[0])
        for name, reaction in selected_by_name.items()
    }
    base = oxygen_balance_species_metadata(neutral_parents)
    result: dict[str, GasChannelMetadata] = {}
    for name, reaction in selected_by_name.items():
        data = base[name]
        policy = _reaction_oxygen_policy(name, reaction)
        data = data._replace(
            parent_oxygen_demand=policy.parent_oxygen_demand,
            pO2_exponent=policy.pO2_exponent,
        )
        result[name] = GasChannelMetadata(
            name, data.oxygen_atoms, data.parent_oxygen_demand, 0,
            name not in omitted, policy.pO2_exponent,
        )

    if include_ions:
        ion_pairs = (*_GAS_IONIZATION_PAIRS, *_GAS_ELECTRON_ATTACHMENTS)
        ion_rows = set(datapack.gas_df.index)
        for neutral, ion in ion_pairs:
            if neutral not in result:
                continue
            neutral_data = result[neutral]
            formula = neutral
            atoms = _formula_atoms(formula)
            result[ion] = GasChannelMetadata(
                ion,
                float(atoms.get("O", 0)),
                neutral_data.parent_oxygen_demand,
                1 if ion.endswith("+") else -1,
                f"{ion}(g)" in ion_rows and neutral_data.available,
                None,
            )
        result["e-"] = GasChannelMetadata(
            "e-", 0.0, 0.0, -1,
            "e-(g)" in ion_rows, None,
        )
    return MappingProxyType(result)


def _checked_oxygen_fsum(values: Iterable[float], label: str) -> float:
    terms = tuple(values)
    if any(not math.isfinite(value) for value in terms):
        cause = OverflowError(f"{label} contains a non-finite term")
        raise ImccGasOxygenBalanceError(str(cause)) from cause
    try:
        total = math.fsum(terms)
    except (OverflowError, ValueError) as exc:
        raise ImccGasOxygenBalanceError(
            f"{label} aggregation overflow: {exc}"
        ) from exc
    if not math.isfinite(total):
        cause = OverflowError(f"{label} sum is non-finite")
        raise ImccGasOxygenBalanceError(str(cause)) from cause
    return total


def weighted_oxygen_balance_from_pressure_model(
    pressure_model: Callable[[float], Mapping[str, float]],
    oxygen_weights: Mapping[str, float],
    *,
    conductance_mol_m2_s_Pa: Mapping[str, float],
    bulk_pressures_bar: Mapping[str, float],
    log10_pO2_bracket: tuple[float, float],
    bulk_plane: str | None = None,
) -> WeightedOxygenBalanceResult:
    """Solve a frozen, engine-neutral signed net-flux oxygen balance.

    ``pressure_model`` maps log10(pO2/bar) to equilibrium pressures in bar.
    Conductances are mol m^-2 s^-1 Pa^-1; bar-to-Pa conversion occurs here
    exactly once. The scan only provides sampled root-count evidence for
    arbitrary callbacks, not a global uniqueness proof. The returned signed
    root is re-evaluated and refused unless its residual is at most 1e-12
    times the absolute weighted-transfer scale. If pressure-subtraction
    roundoff could explain a failed relative closure, the typed refusal
    includes that diagnostic. The result exposes the transfer scale and its
    forward/backward components. Applied-flux closure uses the same relative
    scale with no absolute floor; zero transfer is reported explicitly and
    never certified as applied closure. ``bulk_plane`` names the plane the
    caller's bulk pressures describe; it is echoed in the result and not
    interpreted.
    """
    if bulk_plane is not None and (not isinstance(bulk_plane, str) or not bulk_plane.strip()):
        raise ImccGasOxygenBalanceError("bulk_plane must be a nonempty string or None")
    names = tuple(oxygen_weights)
    if not names or set(names) != set(conductance_mol_m2_s_Pa) or set(names) != set(bulk_pressures_bar):
        raise ImccGasOxygenBalanceError(
            "weights, conductances, and bulk pressures must have the same nonempty species keys"
        )
    weights: dict[str, float] = {}
    conductance: dict[str, float] = {}
    bulk: dict[str, float] = {}
    for name in names:
        if not all(
            is_declared_real_scalar(values[name], allow_numeric_str=True)
            for values in (
                oxygen_weights,
                conductance_mol_m2_s_Pa,
                bulk_pressures_bar,
            )
        ):
            raise ImccGasOxygenBalanceError(f"invalid frozen input for {name!r}")
        try:
            weights[name] = float(oxygen_weights[name])
            conductance[name] = float(conductance_mol_m2_s_Pa[name])
            bulk[name] = float(bulk_pressures_bar[name])
        except (TypeError, ValueError, OverflowError) as exc:
            raise ImccGasOxygenBalanceError(f"invalid frozen input for {name!r}") from exc
        if not math.isfinite(weights[name]):
            raise ImccGasOxygenBalanceError(f"non-finite oxygen weight for {name!r}")
        if not math.isfinite(conductance[name]) or conductance[name] < 0.0:
            raise ImccGasOxygenBalanceError(f"conductance for {name!r} must be finite and nonnegative")
        if not math.isfinite(bulk[name]) or bulk[name] < 0.0:
            raise ImccGasOxygenBalanceError(f"bulk pressure for {name!r} must be finite and nonnegative")
    if not all(
        is_declared_real_scalar(value, allow_numeric_str=True)
        for value in log10_pO2_bracket
    ):
        raise ImccGasOxygenBalanceError("invalid weighted oxygen-balance bracket")
    try:
        low, high = map(float, log10_pO2_bracket)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ImccGasOxygenBalanceError("invalid weighted oxygen-balance bracket") from exc
    if not (math.isfinite(low) and math.isfinite(high) and low < high):
        raise ImccGasOxygenBalanceError(f"invalid weighted oxygen-balance bracket {log10_pO2_bracket}")

    evaluations = 0

    def weighted_pressure_magnitude(name: str, pressure: float) -> float:
        magnitude = abs(weights[name]) * conductance[name] * pressure * 1e5
        if not math.isfinite(magnitude):
            cause = OverflowError(f"weighted pressure-transfer term overflow for {name!r}")
            raise ImccGasOxygenBalanceError(str(cause)) from cause
        if weights[name] != 0.0 and conductance[name] != 0.0 and pressure != 0.0 and magnitude == 0.0:
            raise ImccGasOxygenBalanceError(
                f"weighted pressure-transfer term underflow for {name!r}"
            )
        return magnitude

    def evaluate(logp: float) -> tuple[float, dict[str, float], dict[str, float]]:
        nonlocal evaluations
        evaluations += 1
        try:
            raw = pressure_model(logp)
        except Exception as exc:
            raise ImccGasOxygenBalanceError(
                f"pressure model refused log10(pO2/bar)={logp}: {exc}"
            ) from exc
        if not isinstance(raw, MappingABC) or set(raw) != set(names):
            raise ImccGasOxygenBalanceError(
                f"pressure model must return exactly the declared species at log10(pO2/bar)={logp}"
            )
        pressures: dict[str, float] = {}
        fluxes: dict[str, float] = {}
        for name in names:
            try:
                pressure = float(raw[name])
            except (TypeError, ValueError, OverflowError) as exc:
                raise ImccGasOxygenBalanceError(f"invalid pressure for {name!r}") from exc
            if not math.isfinite(pressure) or pressure < 0.0:
                raise ImccGasOxygenBalanceError(f"pressure for {name!r} must be finite and nonnegative")
            pressures[name] = pressure
            delta = pressure - bulk[name]
            fluxes[name] = conductance[name] * delta * 1e5
            if not math.isfinite(fluxes[name]):
                raise ImccGasOxygenBalanceError(f"non-finite flux for {name!r}")
            if conductance[name] != 0.0 and delta != 0.0 and fluxes[name] == 0.0:
                raise ImccGasOxygenBalanceError(f"flux underflow for {name!r}")
        terms = [weights[name] * fluxes[name] for name in names]
        if any(
            weights[name] != 0.0 and fluxes[name] != 0.0 and term == 0.0
            for name, term in zip(names, terms, strict=True)
        ):
            raise ImccGasOxygenBalanceError("weighted oxygen-flux term underflow")
        if any(not math.isfinite(term) for term in terms):
            cause = OverflowError("weighted oxygen-flux term is non-finite")
            raise ImccGasOxygenBalanceError(str(cause)) from cause
        residual = _checked_oxygen_fsum(terms, "weighted oxygen-flux residual")
        return residual, pressures, fluxes

    nodes = np.linspace(low, high, 81)
    samples = [evaluate(float(node))[0] for node in nodes]
    if all(value == 0.0 for value in samples):
        raise ImccGasOxygenBalanceError("weighted oxygen-flux residual is identically zero; pO2 is underdetermined")
    increasing = all(right >= left for left, right in zip(samples, samples[1:]))
    decreasing = all(right <= left for left, right in zip(samples, samples[1:]))
    monotonicity = "increasing" if increasing and not decreasing else "decreasing" if decreasing and not increasing else "constant" if increasing else "nonmonotone"
    roots: list[tuple[float, float]] = []
    for index, value in enumerate(samples):
        if value == 0.0:
            roots.append((float(nodes[index]), float(nodes[index])))
    for index, (left, right) in enumerate(zip(samples, samples[1:])):
        if (left < 0.0 < right) or (right < 0.0 < left):
            roots.append((float(nodes[index]), float(nodes[index + 1])))
    if len(roots) != 1:
        raise ImccGasOxygenBalanceError(
            f"weighted oxygen-flux residual has {len(roots)} sampled roots in {log10_pO2_bracket}"
        )
    root_bracket = roots[0]
    if root_bracket[0] == root_bracket[1]:
        root = root_bracket[0]
    else:
        try:
            root = float(brentq(
                lambda value: evaluate(value)[0], *root_bracket,
                xtol=5e-324,
            ))
        except (ValueError, RuntimeError) as exc:
            raise ImccGasOxygenBalanceError(f"weighted oxygen-flux solve failed: {exc}") from exc
    residual, pressures, fluxes = evaluate(root)
    weighted_terms = [weights[name] * fluxes[name] for name in names]
    if any(not math.isfinite(term) for term in weighted_terms):
        cause = OverflowError("returned weighted oxygen-flux term is non-finite")
        raise ImccGasOxygenBalanceError(str(cause)) from cause
    forward_scale = _checked_oxygen_fsum(
        (max(term, 0.0) for term in weighted_terms),
        "forward weighted-flux scale",
    )
    backward_scale = _checked_oxygen_fsum(
        (max(-term, 0.0) for term in weighted_terms),
        "backward weighted-flux scale",
    )
    scale = _checked_oxygen_fsum(
        (abs(term) for term in weighted_terms),
        "absolute weighted-transfer scale",
    )
    equilibrium_scale = _checked_oxygen_fsum(
        (weighted_pressure_magnitude(name, pressures[name]) for name in names),
        "equilibrium weighted pressure-transfer scale",
    )
    bulk_scale = _checked_oxygen_fsum(
        (weighted_pressure_magnitude(name, bulk[name]) for name in names),
        "bulk weighted pressure-transfer scale",
    )
    gross_scale = _checked_oxygen_fsum(
        (equilibrium_scale, bulk_scale), "gross weighted pressure-transfer scale",
    )
    if scale == 0.0 and residual != 0.0:
        raise ImccGasOxygenBalanceError("zero weighted transfer has a nonzero residual")
    relative_closes = scale > 0.0 and abs(residual) / scale <= 1e-12
    if scale > 0.0 and not relative_closes:
        # Premise: near equilibrium, each callback and bulk pressure is a
        # rounded binary64 value; when their ratio is within [1/2, 2],
        # Sterbenz's lemma makes their subtraction exact, leaving at most half
        # an ULP of representation error in each pressure. For species i,
        # propagate that budget as |weight_i| * conductance_i * 1e5 Pa/bar *
        # (ulp(p_i)+ulp(bulk_i))/2, then sum it in mol m^-2 s^-1, the units of
        # weighted flux. Identical pressure subtractions with exactly opposing
        # weights share and cancel their representation budget. Sanity check:
        # when both callback and bulk operands are 1 and 2 bar, with
        # conductances 1 and sqrt(2), this is
        # 1e5 * [2*ulp(1) + 2*sqrt(2)*ulp(2)]/2 ~= 8.50e-11 mol m^-2 s^-1.
        roundoff_groups: dict[tuple[float, float, float], list[float]] = {}
        for name, term in zip(names, weighted_terms):
            if term == 0.0:
                continue
            key = (pressures[name], bulk[name], conductance[name])
            roundoff_groups.setdefault(key, []).append(weights[name])
        roundoff_terms = []
        for (
            (pressure, bulk_pressure, channel_conductance), group_weights
        ) in roundoff_groups.items():
            group_weight = _checked_oxygen_fsum(
                group_weights, "pressure-subtraction roundoff weights",
            )
            if group_weight == 0.0:
                continue
            pressure_ulp_sum = math.ulp(pressure) + math.ulp(bulk_pressure)
            budget = (
                0.5 * abs(group_weight) * channel_conductance * 1e5
                * pressure_ulp_sum
            )
            if not math.isfinite(budget) or budget == 0.0:
                # Preserve the ordinary operation order above when it is
                # representable. Otherwise combine binary exponents first so
                # an intermediate overflow or underflow does not change a
                # finite final pressure-roundoff budget.
                mantissa = 1.0
                exponent = 0
                for factor in (
                    0.5, abs(group_weight), channel_conductance, 1e5,
                    pressure_ulp_sum,
                ):
                    factor_mantissa, factor_exponent = math.frexp(factor)
                    mantissa *= factor_mantissa
                    exponent += factor_exponent
                try:
                    budget = math.ldexp(mantissa, exponent)
                except OverflowError:
                    budget = math.inf
            roundoff_terms.append(budget)
        pressure_roundoff_budget = _checked_oxygen_fsum(
            roundoff_terms, "pressure-subtraction roundoff budget",
        )
        relative_residual = abs(residual) / scale
        if abs(residual) <= pressure_roundoff_budget:
            reason = (
                "closure not resolvable at float64 pressure resolution "
                "near equilibrium"
            )
            diagnostics = {
                "reason": reason,
                "residual_mol_m2_s": residual,
                "relative_residual": relative_residual,
                "relative_tolerance": 1e-12,
                "absolute_weighted_transfer_scale_mol_m2_s": scale,
                "pressure_roundoff_budget_mol_m2_s": pressure_roundoff_budget,
            }
            raise ImccGasOxygenBalanceError(
                f"{reason} (residual={residual}, "
                f"relative_residual={relative_residual}, "
                f"relative_tolerance=1e-12, "
                f"pressure_roundoff_budget={pressure_roundoff_budget})",
                diagnostics=diagnostics,
            )
        raise ImccGasOxygenBalanceError(
            "returned weighted oxygen-flux root failed signed closure "
            f"(residual={residual}, scale={scale}, "
            f"relative_residual={relative_residual}, relative_tolerance=1e-12)"
        )
    applied_terms = [
        weights[name] * max(fluxes[name], 0.0) for name in names
    ]
    if any(not math.isfinite(term) for term in applied_terms):
        cause = OverflowError("applied weighted-flux term is non-finite")
        raise ImccGasOxygenBalanceError(str(cause)) from cause
    applied = _checked_oxygen_fsum(
        applied_terms, "applied weighted oxygen-flux residual"
    )
    applied_closes = scale > 0.0 and abs(applied) / scale <= 1e-12
    closure_state = (
        "zero_transfer" if scale == 0.0
        else "closed" if applied_closes else "not_closed"
    )
    root_count_evidence = "sampled; finite scan does not prove global uniqueness"
    try:
        p_o2 = 10.0**root
    except OverflowError as exc:
        raise ImccGasOxygenBalanceError("root pO2 is outside the finite pressure range") from exc
    if not math.isfinite(p_o2) or p_o2 <= 0.0:
        raise ImccGasOxygenBalanceError("root pO2 is outside the finite pressure range")
    return WeightedOxygenBalanceResult(
        p_o2, pressures, fluxes, residual, scale, equilibrium_scale,
        bulk_scale, gross_scale, forward_scale,
        backward_scale, applied, applied_closes, closure_state,
        root_bracket, 1, root_count_evidence,
        monotonicity, evaluations, bulk_plane,
    )


def oxygen_balance_from_pressure_model(
    pressure_model: Callable[[float], Mapping[str, float]],
    species: Mapping[str, OxygenBalanceSpeciesMetadata],
    *,
    bracket: tuple[float, float] = _OXYGEN_BALANCE_BRACKET,
) -> tuple[float, Mapping[str, float], dict[str, object]]:
    """Solve the generic Knudsen oxygen-balance root for a pressure model.

    The declared exponents establish the expected monotonic direction of each
    flux term. The supplied model is evaluated directly, so it may bend between
    pressure nodes as long as its oxygen-balance residual has a bracketed root.
    """
    validated_species: dict[str, OxygenBalanceSpeciesMetadata] = {}
    for name, data in species.items():
        try:
            molar_mass = float(data.molar_mass)
            oxygen_atoms = float(data.oxygen_atoms)
            parent_oxygen_demand = float(data.parent_oxygen_demand)
            pO2_exponent = float(data.pO2_exponent)
        except (AttributeError, TypeError, ValueError, OverflowError) as exc:
            raise ImccGasOxygenBalanceError(
                f"invalid oxygen-balance metadata for species {name!r}"
            ) from exc
        if not all(map(math.isfinite, (
            molar_mass, oxygen_atoms, parent_oxygen_demand, pO2_exponent,
        ))):
            raise ImccGasOxygenBalanceError(
                f"oxygen-balance metadata for species {name!r} must be finite"
            )
        if molar_mass <= 0.0:
            raise ImccGasOxygenBalanceError(
                f"molar_mass for species {name!r} must be positive"
            )
        if oxygen_atoms < 0.0:
            raise ImccGasOxygenBalanceError(
                f"oxygen_atoms for species {name!r} must be nonnegative"
            )
        if parent_oxygen_demand < 0.0:
            raise ImccGasOxygenBalanceError(
                f"parent_oxygen_demand for species {name!r} must be nonnegative"
            )
        validated_species[name] = OxygenBalanceSpeciesMetadata(
            molar_mass, oxygen_atoms, parent_oxygen_demand, pO2_exponent,
        )
    species = validated_species
    for name, data in species.items():
        weight = (
            data.oxygen_atoms - data.parent_oxygen_demand
        ) / math.sqrt(data.molar_mass)
        if weight * data.pO2_exponent < 0.0:
            raise ImccGasOxygenBalanceError(
                f"oxygen-balance flux is non-monotone for retained species {name!r} "
                f"(weight={weight}, pO2 exponent={data.pO2_exponent})"
            )
    if not any(
        (data.oxygen_atoms - data.parent_oxygen_demand) * data.pO2_exponent > 0.0
        for data in species.values()
    ):
        raise ImccGasOxygenBalanceError(
            "oxygen-balance flux is not strictly monotone for declared species"
        )

    model_evaluations = 0

    def at(logp: float) -> tuple[float, Mapping[str, float], float, float]:
        nonlocal model_evaluations
        model_evaluations += 1
        pressures = pressure_model(logp)
        if not isinstance(pressures, MappingABC):
            raise ImccGasOxygenBalanceError(
                f"pressure model must return a mapping at log10(pO2/bar)={logp}"
            )
        validated: dict[str, float] = {}
        for name in species:
            try:
                pressure = float(pressures[name])
            except (KeyError, TypeError, ValueError, OverflowError) as exc:
                raise ImccGasOxygenBalanceError(
                    f"pressure model is missing or has invalid pressure for "
                    f"species {name!r} at log10(pO2/bar)={logp}"
                ) from exc
            if not math.isfinite(pressure) or pressure < 0.0:
                raise ImccGasOxygenBalanceError(
                    f"pressure model returned non-finite or negative pressure for "
                    f"species {name!r} at log10(pO2/bar)={logp}: {pressure!r}"
                )
            validated[name] = pressure
        oxygen_flux = _checked_oxygen_fsum(
            (
                data.oxygen_atoms * validated[name] / math.sqrt(data.molar_mass)
                for name, data in species.items()
            ),
            "oxygen-balance oxygen flux",
        )
        parent_flux = _checked_oxygen_fsum(
            (
                data.parent_oxygen_demand * validated[name] / math.sqrt(data.molar_mass)
                for name, data in species.items()
            ),
            "oxygen-balance parent flux",
        )
        if oxygen_flux < 0.0 or parent_flux < 0.0:
            raise ImccGasOxygenBalanceError(
                f"oxygen-balance aggregate flux scales must be nonnegative "
                f"at log10(pO2/bar)={logp}"
            )
        if not (math.isfinite(oxygen_flux) and math.isfinite(parent_flux)):
            raise ImccGasOxygenBalanceError(
                f"oxygen-balance flux is non-finite at log10(pO2/bar)={logp}"
            )
        return oxygen_flux - parent_flux, pressures, oxygen_flux, parent_flux

    low, high = bracket
    if not (math.isfinite(low) and math.isfinite(high) and low < high):
        raise ImccGasOxygenBalanceError(f"invalid oxygen-balance bracket {bracket}")
    if high > 0.0:
        raise ImccGasOxygenBalanceError(
            "oxygen-balance bracket exceeds pO2 = 1 bar, outside the Knudsen "
            "molecular-flow regime where the effusion law holds"
        )
    f_low, f_high = at(low)[0], at(high)[0]
    if high == 0.0 and f_high < 0.0:
        raise ImccGasOxygenBalanceError(
            "oxygen-balance root lies above pO2 = 1 bar, outside the Knudsen "
            "molecular-flow regime where the effusion law holds; no value returned "
            f"(F(1 bar)={f_high})"
        )
    if not (f_low < 0.0 < f_high):
        raise ImccGasOxygenBalanceError(
            f"oxygen-balance root is not bracketed on {bracket}: "
            f"F(low)={f_low}, F(high)={f_high}"
        )
    root_xtol = 1e-12
    try:
        root, solver = brentq(
            lambda value: at(value)[0], low, high, xtol=root_xtol,
            full_output=True, disp=False,
        )
    except (ValueError, RuntimeError) as exc:
        raise ImccGasOxygenBalanceError(f"oxygen-balance solve failed: {exc}") from exc
    if not solver.converged:
        raise ImccGasOxygenBalanceError("oxygen-balance solve did not converge")

    residual, pressures, oxygen_flux, parent_flux = at(root)
    max_exponent = max(
        (abs(data.pO2_exponent) for data in species.values()), default=1.0
    )
    # At a power-law root, |dF/dlog10(pO2)| / max(fluxes) is bounded by
    # 2*ln(10)*max(|k|): positive and negative flux sums are equal, and
    # |nO-demand| <= nO+demand. Thus this residual tolerance follows the
    # 1e-12 dex Brent xtol while allowing the solver's default relative tol.
    solver_logp_tol = root_xtol + 4.0 * math.ulp(1.0) * max(abs(low), abs(high))
    residual_tolerance = max(
        32.0 * math.ulp(1.0),
        2.0 * math.log(10.0) * max(1.0, max_exponent) * solver_logp_tol,
    )

    def require_resolved_relative_scale(scale: float) -> None:
        # The relative certificate is |F|/scale <= tolerance. One ULP of the
        # flux scale is a fractional resolution of ulp(scale)/scale; require
        # that quantum to be at most one tenth of the tolerance. For subnormal
        # scales ulp(scale) = 2^-1074, so scale must be at least
        # 2^-1074/(tolerance*0.1); zero has no relative denominator.
        if not math.isfinite(scale) or scale <= 0.0:
            raise ImccGasOxygenBalanceError(
                "oxygen-balance physical flux scale must be finite and positive; "
                "relative closure is unresolved"
            )
        if math.ulp(scale) / scale > residual_tolerance * 0.1:
            raise ImccGasOxygenBalanceError(
                "oxygen-balance relative closure is unresolved at the "
                "requested tolerance"
            )

    physical_residual_scale = max(oxygen_flux, parent_flux)
    require_resolved_relative_scale(physical_residual_scale)
    relative_residual = abs(residual) / physical_residual_scale
    root_path = "direct"
    refinement_evaluations = 0
    iterations = solver.iterations
    if relative_residual > residual_tolerance:
        if not (f_low < 0.0 < f_high):
            raise ImccGasOxygenBalanceError(
                "oxygen-balance residual exceeds tolerance and no sign change "
                f"certifies refinement (residual={residual}, "
                f"F(low)={f_low}, F(high)={f_high})"
            )
        initial_model_evaluations = model_evaluations
        try:
            root, refinement_solver = brentq(
                lambda value: at(value)[0], low, high,
                xtol=root_xtol / 1000.0,
                full_output=True, disp=False,
            )
        except (ValueError, RuntimeError) as exc:
            raise ImccGasOxygenBalanceError(
                "oxygen-balance refinement failed for true residual "
                f"{residual}: {exc}"
            ) from exc
        if not refinement_solver.converged:
            raise ImccGasOxygenBalanceError(
                "oxygen-balance refinement did not converge for true residual "
                f"{residual}"
            )
        iterations += refinement_solver.iterations
        refinement_evaluations = model_evaluations - initial_model_evaluations
        residual, pressures, oxygen_flux, parent_flux = at(root)
        physical_residual_scale = max(oxygen_flux, parent_flux)
        require_resolved_relative_scale(physical_residual_scale)
        relative_residual = abs(residual) / physical_residual_scale
        if relative_residual > residual_tolerance:
            raise ImccGasOxygenBalanceError(
                "oxygen-balance refinement did not meet residual tolerance "
                f"{residual_tolerance} (true residual={residual}, "
                f"relative residual={relative_residual})"
            )
        root_path = "refined"
    oxygen_carriers = sorted(
        (
            (
                name,
                data.oxygen_atoms * float(pressures[name]) / math.sqrt(data.molar_mass),
            )
            for name, data in species.items()
            if data.oxygen_atoms > 0
        ),
        key=lambda item: item[1],
        reverse=True,
    )[:5]
    metal_carriers = sorted(
        (
            (
                name,
                data.parent_oxygen_demand
                * float(pressures[name])
                / math.sqrt(data.molar_mass),
            )
            for name, data in species.items()
            if data.parent_oxygen_demand > 0
        ),
        key=lambda item: item[1],
        reverse=True,
    )[:5]
    total_pressure_bar = math.fsum(
        pressure
        for pressure in map(float, pressures.values())
        if math.isfinite(pressure)
    )
    diagnostics: dict[str, object] = {
        "mode": "oxygen_balance_effusion",
        "residual": relative_residual,
        "bracket": bracket,
        "iterations": iterations,
        "dominant_O_carriers": oxygen_carriers,
        "dominant_metal_carriers": metal_carriers,
        "total_pressure_bar": total_pressure_bar,
        "knudsen_regime": total_pressure_bar <= _KNUDSEN_TOTAL_PRESSURE_BAR,
        "root_solver": {
            "path": root_path,
            "model_evaluations": model_evaluations,
            "refinement_evaluations": refinement_evaluations,
            "residual_tolerance": residual_tolerance,
        },
    }
    return 10.0**root, pressures, diagnostics


def evaluate_gas_oxygen_balance(
    activities: Mapping[str, float] | Sequence[float] | np.ndarray,
    T_K: float,
    datapack: ImccGasDatapack | None = None,
    parent_oxides: Sequence[str] | None = None,
    allow_extrapolation: bool = True,
    imposed_parents: Sequence[str] | None = None,
    include_ions: bool = False,
    *,
    profile: str | Profile | None = None,
) -> tuple[float, ImccGasResult, dict[str, object]]:
    """Solve pO2 that balances oxygen in the Knudsen effusion flux.

    Species flux is ``J_i = p_i A W / sqrt(2 pi M_i R T)``. The common
    aperture, Clausing, and temperature factors cancel, leaving
    ``F = sum_i (nO_i - (nuO/nuM)_parent nM_i) p_i / sqrt(M_i) = 0``.
    Existing equilibria give ``p_i ∝ pO2**k_i``. For condensed-parent
    reactions, the signed oxygen coefficient is ``-2 nO2/n_gas`` and
    ``k_i = -nO2/n_gas``. For the S2(g)-parent reactions, they are ``2 nO2``
    and ``k_i = nO2``. Halides use an explicit oxide oxygen demand; each
    parent oxide here contains one O atom, so demand is ``n_oxide`` and the
    product-side exponent is ``-n_O2 = -n_oxide/2``. Their signed oxygen coefficient and pressure
    exponent have matching signs, so
    ``dF/dlog10(pO2) = ln(10) sum_i C_i k_i pO2**k_i >= 0``. Parentless O and
    O2 terms have positive coefficients and exponents 1/2 and 1. F is strictly
    increasing when an oxygen-bearing channel exists, so a sign-changing
    bracket contains one root. Brent's ``xtol=1e-12`` dex is well below
    source-table precision. Flux terms use pressures in bar and molar masses
    in g/mol; the common scale cancels. The upper bracket is the 1 bar
    molecular-flow ceiling.

    With ``include_ions=True``, charge closure is recalculated at each trial
    pressure. Each metal ion retains its neutral molecule's full oxygen count
    and parent-oxide demand per molecule. The ion's effective pO2 exponent is
    taken from that parent for the generic solver's monotonicity check; charge
    closure makes the actual ion pressure composition-dependent, so the generic
    monotonicity proof does not strictly cover the ion contribution. Before
    solving, a fixed 64-interval scan checks the allowed pO2 bracket and refuses
    when it finds multiple simple sign-changing intervals. A finite scan cannot
    rule out a tangent root between samples.
    Positive ions are counted as ambipolar ion/electron pairs effusing at the
    ion mass. Counting free electrons at their own mass would apply the
    ``1/sqrt(m_e)`` factor to a beam that cannot escape with net charge; this
    paired approximation enforces quasi-neutral effusion. Negative ions are
    excluded from the balance: the model's attachment channels do not define
    their compensating positive beam partner, so assigning an independent
    mass-weighted anion flux would violate the same ambipolar constraint.

    Returns ``(pO2_bar, partial_pressures, diagnostics)``. Partial pressures
    match :func:`evaluate_gas` with the selected ion setting; diagnostics
    contain relative residual, the
    log10(bar) bracket, iteration count, the five strongest O and parent
    oxygen carriers, the summed finite partial pressures, and whether that
    total is at or below the 1e-3 bar molecular-flow line. The returned root
    is unchanged when the total is above that line.

    ``imposed_parents`` names external gas reservoirs such as ``("N2",)`` or
    ``("C",)`` for a nitrogen or CO2 sweep. Their species remain in the
    returned pressure map but are excluded from the melt-derived oxygen
    balance. Names whose activity was not supplied are ignored. The default is
    no imposed reservoirs; a bare string is rejected because it is not a
    sequence of parent keys.

    Every supplied non-oxide gas parent and condensed parent contributes its
    oxygen-carrying species to the melt-derived oxygen demand unless named in
    ``imposed_parents``. Metal vapours carry no oxygen. With ``parent_oxides``
    omitted, recognised oxide parents in a mapping (for example ``Cr2O3``)
    enter the balance as they enter the returned pressures. Parent oxides
    omitted from an explicit ``parent_oxides`` sequence remain excluded.
    """
    requested_parent_oxides = parent_oxides
    requested_imposed_parents = (
        imposed_parents
        if imposed_parents is None or isinstance(imposed_parents, str)
        else tuple(imposed_parents)
    )
    datapack, profile_name, selected_profile = _select_gas_datapack(
        datapack, profile
    )
    parent_oxides_explicit = parent_oxides is not None
    if parent_oxides is None:
        parent_oxides = IMCC_PARENT_OXIDES
    if isinstance(imposed_parents, str):
        raise TypeError("imposed_parents must be a sequence of parent-key strings")
    imposed = frozenset(requested_imposed_parents or ())
    nonoxide_parents = _nonoxide_parent_keys()
    unknown_imposed = imposed - nonoxide_parents
    if unknown_imposed:
        raise ValueError(
            "imposed_parents must name gas-parent activity keys; unknown: "
            f"{sorted(unknown_imposed)}"
        )
    if not is_declared_real_scalar(T_K, allow_numeric_str=True):
        raise ValueError("temperature must be a real number")
    try:
        T = float(T_K)
    except OverflowError as exc:
        raise ValueError("temperature must be finite and positive") from exc
    if not math.isfinite(T) or T <= 0.0:
        raise ValueError(f"temperature must be finite and positive, got {T_K}")

    available_parents = list(parent_oxides)
    if isinstance(activities, Mapping):
        # Without an explicit list, evaluate_gas auto-includes every
        # recognised parent in the mapping, oxides included. The balance must
        # count the same channels the pressure callback returns, or the root
        # ignores oxygen carried by those gases. An explicit list keeps
        # excluding unlisted oxides; non-oxide parents are added either way.
        available_parents.extend(
            parent
            for parent in activities
            if (
                parent in nonoxide_parents
                or (
                    not parent_oxides_explicit
                    and parent in _REACTION_PARENT_OXIDES
                )
            )
            and parent not in available_parents
        )
    channels, _omitted_channels = _default_reactions(
        tuple(available_parents), datapack, T
    )
    balance_channels = tuple(
        (species, reaction)
        for species, reaction in channels
        # An imposed reservoir only removes a balance channel when its activity
        # was supplied and the channel was therefore constructed above.
        if reaction[0] not in imposed and _side_parent(species) not in imposed
        and (not isinstance(activities, Mapping) or (
            {reaction[0], _side_parent(species)} - {"", None} <= activities.keys()
        ))
    )
    species_data = oxygen_balance_species_metadata({
        species: _oxygen_balance_parent(species, parent)
        for species, (parent, _n_gas, _n_O2) in balance_channels
    })
    for species, reaction in balance_channels:
        data = species_data[species]
        policy = _reaction_oxygen_policy(species, reaction)
        if not math.isclose(
            data.pO2_exponent, policy.pO2_exponent, abs_tol=1e-12
        ):
            raise ImccGasOxygenBalanceError(
                f"gas reaction metadata for {species!r} violates oxygen balance"
            )
        species_data[species] = data._replace(
            parent_oxygen_demand=policy.parent_oxygen_demand,
            pO2_exponent=policy.pO2_exponent,
        )

    ion_parents: dict[str, str] = {}
    if include_ions:
        # Their exponent uses the parent's declared exponent as an effective
        # monotonicity proxy; the true charge-closure response is composition
        # dependent (see limitation in this function's docstring).
        for neutral, ion in _active_ion_pairs(datapack, _GAS_IONIZATION_PAIRS):
            if neutral not in species_data:
                continue
            neutral_data = species_data[neutral]
            # Premise: ionization changes charge only, so an oxide molecule and
            # its cation retain the same atoms and parent-oxide demand per molecule.
            # Atom balance: the flux coefficient is y - x*(nu_O/nu_M), so keep
            # the full oxygen count y and full demand instead of dividing by x.
            # Cs2O+ check: y=1 and x*(nu_O/nu_M)=2*(1/2)=1, giving 1-1=0;
            # the molecule's one oxygen atom is counted once.
            ion_data = OxygenBalanceSpeciesMetadata(
                # Electron mass is negligible at the precision of the gas
                # atomic masses and the ambipolar pair is assigned ion mass.
                neutral_data.molar_mass,
                neutral_data.oxygen_atoms,
                neutral_data.parent_oxygen_demand,
                neutral_data.pO2_exponent,
            )
            # This weight/exponent product must have the same nonnegative
            # sign as the neutral contribution for the generic solver.
            weight = (
                ion_data.oxygen_atoms - ion_data.parent_oxygen_demand
            ) / math.sqrt(ion_data.molar_mass)
            if weight * ion_data.pO2_exponent < 0.0:
                raise ImccGasOxygenBalanceError(
                    f"ion oxygen-balance flux is non-monotone for {ion!r}"
                )
            species_data[ion] = ion_data
            ion_parents[ion] = neutral

    def pressure_model(logp: float) -> ImccGasResult:
        pressure_activities = activities
        if isinstance(activities, Mapping) and parent_oxides_explicit:
            # Drop only recognised parents left out of the explicit selection,
            # so they stay out of the pressures as they stay out of the
            # balance channels. Every other key still reaches evaluate_gas,
            # which keeps refusing unknown keys.
            included_parents = set(available_parents)
            pressure_activities = {
                name: value
                for name, value in activities.items()
                if not (
                    name in _REACTION_PARENT_OXIDES
                    and name not in included_parents
                )
            }
        token = _SUPPRESS_TRIAL_RECEIPTS.set(True)
        try:
            return evaluate_gas(
                pressure_activities,
                T,
                10.0**logp,
                datapack if selected_profile is None else None,
                parent_oxides=(
                    tuple(available_parents) if parent_oxides_explicit else None
                ),
                allow_extrapolation=allow_extrapolation,
                include_ions=include_ions,
                profile=selected_profile,
            )
        finally:
            _SUPPRESS_TRIAL_RECEIPTS.reset(token)

    if include_ions:
        # Charge closure makes ion pressures composition-dependent, so sample
        # the actual residual before passing it to the generic Brent contract.
        # Sixty-four equal log-pressure intervals are deterministic and detect
        # multiple simple roots when each root changes sign between samples;
        # no finite grid can exclude a tangent root between adjacent samples.
        low, high = _OXYGEN_BALANCE_BRACKET
        grid_size = 64
        log_pressures = np.linspace(low, high, grid_size + 1)
        residuals: list[float] = []
        for log_pressure in log_pressures:
            trial_pressures = pressure_model(float(log_pressure))
            residuals.append(math.fsum(
                (data.oxygen_atoms - data.parent_oxygen_demand)
                * float(trial_pressures[name]) / math.sqrt(data.molar_mass)
                for name, data in species_data.items()
            ))
        intervals: list[tuple[float, float]] = []
        previous_nonzero: int | None = None
        for index, residual in enumerate(residuals):
            if residual == 0.0:
                continue
            if (
                previous_nonzero is not None
                and residuals[previous_nonzero] * residual < 0.0
            ):
                intervals.append((
                    float(log_pressures[previous_nonzero]),
                    float(log_pressures[index]),
                ))
            previous_nonzero = index
        if len(intervals) > 1:
            rendered = ", ".join(
                f"[{left:g}, {right:g}]" for left, right in intervals
            )
            raise ImccGasOxygenBalanceError(
                "ion oxygen-balance residual has multiple sign-changing intervals "
                f"in log10(pO2/bar): {rendered}"
            )
    p_o2, pressures, diagnostics = oxygen_balance_from_pressure_model(
        pressure_model, species_data
    )
    identity = _gas_result_identity(datapack, profile_name)
    if include_ions:
        diagnostics["ions_included"] = True
        diagnostics["ion_fraction_by_element"] = {
            ion.removesuffix("+"): (
                float(pressures[ion]) / (
                    float(pressures[ion]) + float(pressures[neutral])
                )
                if float(pressures[ion]) + float(pressures[neutral]) > 0.0
                else 0.0
            )
            for ion, neutral in ion_parents.items()
            if ion.endswith("+") and ion in pressures and neutral in pressures
        }
    return p_o2, replace(
        pressures,
        _profile_identity=identity,
        receipt=build_calculation_receipt(
            request={
                "activities": activities,
                "T_K": T_K,
                "profile": profile_name,
                "options": {
                    "parent_oxides": requested_parent_oxides,
                    "allow_extrapolation": allow_extrapolation,
                    "imposed_parents": requested_imposed_parents,
                    "include_ions": include_ions,
                },
            },
            data_digests=(
                {"gas": identity[1], "condensate": identity[2]}
                if identity is not None else {}
            ),
            solver={
                "log10_pO2_bracket": _OXYGEN_BALANCE_BRACKET,
                "root_xtol": 1e-12,
                "residual_tolerance": diagnostics["root_solver"]["residual_tolerance"],
                **(
                    {"refinement_xtol": 1e-15}
                    if diagnostics["root_solver"]["path"] == "refined"
                    else {}
                ),
                **({"ion_scan_intervals": 64} if include_ions else {}),
            },
        ),
    ), diagnostics


def evaluate_gas_saturation(
    parent_activities: Mapping[str, float] | Sequence[float] | np.ndarray,
    temperature_K: float,
    datapack: ImccGasDatapack | None = None,
    *,
    parent_oxides: Sequence[str] | None = None,
    include_ions: bool = False,
    allow_extrapolation: bool = False,
    log10_pO2_bracket: tuple[float, float] = (-100.0, 100.0),
    profile: str | Profile | None = None,
    strict_pack_standards: bool = False,
) -> ImccGasSaturationResult:
    """Solve saturated vapor over a fixed melt composition and temperature.

    Activities are held fixed at this temperature. Oxygen closure is the
    pressure weighted stoichiometric balance; this is an equilibrium vapor
    model, not the Knudsen flux closure.
    """
    suppress_receipt = _consume_trial_receipt_suppression()
    requested_parent_oxides = parent_oxides
    datapack, profile_name, selected_profile = _select_gas_datapack(
        datapack, profile
    )
    pack_standard_notices = _gas_pack_standard_notices(
        datapack, selected_profile, strict_pack_standards
    )
    if not is_declared_real_scalar(temperature_K, allow_numeric_str=True):
        raise ValueError("temperature must be a real number")
    try:
        temperature_K = float(temperature_K)
    except (OverflowError, TypeError, ValueError) as exc:
        raise ValueError("temperature must be finite and positive") from exc
    if parent_oxides is None:
        if isinstance(parent_activities, Mapping):
            parents = tuple(k for k in parent_activities if k in _REACTION_PARENT_OXIDES)
        else:
            parents = IMCC_PARENT_OXIDES
    else:
        parents = tuple(parent_oxides)
    reactions, omitted = _default_reactions(parents, datapack, float(temperature_K))
    # For E_aO_b(l) -> n_g E_cO_d(g) + n_O2 O2(g), each mole of
    # channel pressure represents gas molecules while the corresponding
    # parent oxygen is b/n_g per gas molecule. Thus its oxygen excess is
    # (n_g*d-b)/n_g = -2*n_O2/n_g atoms per molecule. Unit check: multiplying
    # by bar gives oxygen-atom pressure. For pure MO -> M + 1/2 O2, if the
    # atomic-O dissociation channel is absent, the metal's -1 coefficient
    # cancels O2's +2 coefficient at pM=2 pO2; with O(g), its +1 term also
    # enters, giving pM=pO+2 pO2.
    weights: dict[str, float] = {"O2": 2.0}
    exponents: dict[str, float] = {"O2": 1.0}
    for species, reaction in reactions:
        if species == "O2":
            continue
        policy = _reaction_oxygen_policy(species, reaction)
        weights[species] = policy.saturation_oxygen_weight
        exponents[species] = policy.pO2_exponent
    if include_ions:
        for neutral, ion in (
            *_active_ion_pairs(datapack, _GAS_IONIZATION_PAIRS),
            *_active_ion_pairs(datapack, _GAS_ELECTRON_ATTACHMENTS),
        ):
            weights[ion] = weights.get(neutral, 0.0)
            exponents[ion] = exponents.get(neutral, 0.0)

    lo, hi = map(float, log10_pO2_bracket)
    if not math.isfinite(lo) or not math.isfinite(hi) or lo >= hi:
        raise ImccGasSaturationError("invalid saturation pO2 bracket")
    try:
        endpoint_pressures = (10.0**lo, 10.0**hi)
    except OverflowError as exc:
        raise ImccGasSaturationError(
            "saturation pO2 bracket is outside the finite pressure range"
        ) from exc
    if not all(math.isfinite(value) and value > 0.0 for value in endpoint_pressures):
        raise ImccGasSaturationError(
            "saturation pO2 bracket is outside the finite pressure range"
        )

    def state(logp: float):
        token = _SUPPRESS_TRIAL_RECEIPTS.set(True)
        try:
            return evaluate_gas(
                parent_activities,
                temperature_K,
                10.0 ** logp,
                datapack if selected_profile is None else None,
                parent_oxides=parents, allow_extrapolation=allow_extrapolation,
                include_ions=include_ions,
                profile=selected_profile,
                strict_pack_standards=strict_pack_standards,
            )
        finally:
            _SUPPRESS_TRIAL_RECEIPTS.reset(token)

    def residual(logp: float) -> float:
        pressures = state(logp)
        return math.fsum(weights.get(name, 0.0) * pressure for name, pressure in pressures.items())

    # The sign criterion proves monotonicity for independent mass action
    # channels. Coupled charge closure may invalidate that proof, so scan it.
    sign_terms = [weights[name] * exponents.get(name, 0.0) for name in weights]
    monotone = (
        not include_ions
        and all(term >= -1e-15 for term in sign_terms)
        and any(term > 1e-15 for term in sign_terms)
    )
    if monotone:
        f_lo, f_hi = residual(lo), residual(hi)
        brackets = [(lo, hi)] if f_lo * f_hi < 0 else ([(lo, lo)] if f_lo == 0 else [(hi, hi)] if f_hi == 0 else [])
    else:
        grid = np.linspace(lo, hi, 81)
        vals = [residual(float(x)) for x in grid]
        brackets = [(float(grid[i]), float(grid[i])) for i in range(len(grid)) if vals[i] == 0]
        brackets.extend(
            (float(grid[i]), float(grid[i + 1]))
            for i in range(len(grid) - 1)
            if vals[i] * vals[i + 1] < 0
        )
    if len(brackets) != 1:
        raise ImccGasSaturationError(
            f"oxygen-stoichiometry residual has {len(brackets)} roots in pO2 bracket; refusing ambiguous saturation"
        )
    bracket = brackets[0]
    if bracket[0] == bracket[1]:
        root = bracket[0]
    else:
        root = float(brentq(residual, *bracket, xtol=1e-12))
    result = state(root)
    identity = _gas_result_identity(datapack, profile_name)
    channels = dict(result)
    p_total = math.fsum(channels.values())
    species_pressures = dict(channels)
    # Current retained reaction rows use one channel per species; preserve the
    # channel map explicitly so future repeated products can be accounted for.
    return ImccGasSaturationResult(
        10.0 ** root, species_pressures, channels, p_total,
        {name: p / p_total for name, p in channels.items()} if p_total else {},
        "fixed_composition_saturation",
        {"log10_pO2_bracket": bracket, "oxygen_residual": residual(root),
         "monotonicity_sign_criterion": monotone,
         "root_uniqueness": "proved" if monotone else "sampled",
         "include_ions": include_ions,
         "omitted_channels": omitted},
        result.domain_flags,
        _profile_identity=identity,
        _pack_standard_notices=pack_standard_notices,
        receipt=(
            None
            if suppress_receipt
            else build_calculation_receipt(
                request={
                    "parent_activities": parent_activities,
                    "temperature_K": temperature_K,
                    "profile": profile_name,
                    "options": {
                        "parent_oxides": requested_parent_oxides,
                        "include_ions": include_ions,
                        "allow_extrapolation": allow_extrapolation,
                        "log10_pO2_bracket": log10_pO2_bracket,
                        "strict_pack_standards": strict_pack_standards,
                    },
                },
                data_digests={
                    "gas": identity[1] if identity is not None else None,
                    "condensate": identity[2] if identity is not None else None,
                },
                solver={
                    "log10_pO2_bracket": bracket,
                    "brentq_xtol": 1e-12,
                    **({"root_scan_points": 81} if not monotone else {}),
                },
            )
        ),
        liquid_reference_status=getattr(result, "liquid_reference_status", {}),
        provenance_class=result.provenance_class,
    )


def gas_boiling_temperature(
    parent_activities: Mapping[str, float] | Sequence[float] | np.ndarray,
    datapack: ImccGasDatapack | None = None,
    ambient_pressure_bar: float | None = None,
    T_bracket: tuple[float, float] | None = None,
    *,
    parent_oxides: Sequence[str] | None = None,
    include_ions: bool = False,
    allow_extrapolation: bool = False,
    profile: str | Profile | None = None,
) -> tuple[float, ImccGasSaturationResult]:
    """Find boiling T with caller activities held fixed throughout the bracket."""
    datapack, profile_name, _selected_profile = _select_gas_datapack(
        datapack, profile
    )
    if ambient_pressure_bar is None or T_bracket is None:
        raise TypeError("ambient_pressure_bar and T_bracket are required")
    if not is_declared_real_scalar(
        ambient_pressure_bar, allow_numeric_str=True
    ):
        raise ValueError("ambient_pressure_bar must be finite and positive")
    try:
        ambient_pressure_bar = float(ambient_pressure_bar)
    except (OverflowError, TypeError, ValueError) as exc:
        raise ValueError(
            "ambient_pressure_bar must be finite and positive"
        ) from exc
    if not math.isfinite(ambient_pressure_bar) or ambient_pressure_bar <= 0:
        raise ValueError("ambient_pressure_bar must be finite and positive")
    if not all(
        is_declared_real_scalar(value, allow_numeric_str=True)
        for value in T_bracket
    ):
        raise ImccGasSaturationError("invalid boiling temperature bracket")
    low, high = map(float, T_bracket)
    if not math.isfinite(low) or not math.isfinite(high) or not (0 < low < high):
        raise ImccGasSaturationError("invalid boiling temperature bracket")
    cache: dict[float, ImccGasSaturationResult] = {}

    def saturation_state(T: float) -> ImccGasSaturationResult:
        token = _SUPPRESS_TRIAL_RECEIPTS.set(True)
        try:
            return evaluate_gas_saturation(
                parent_activities, T, datapack, parent_oxides=parent_oxides,
                include_ions=include_ions, allow_extrapolation=allow_extrapolation,
            )
        finally:
            _SUPPRESS_TRIAL_RECEIPTS.reset(token)

    def residual(T: float) -> float:
        state = saturation_state(T)
        cache[T] = state
        return state.P_sat_bar - ambient_pressure_bar
    f_low, f_high = residual(low), residual(high)
    if f_low * f_high > 0:
        raise ImccGasSaturationError("boiling temperature is not bracketed by T_bracket")
    temperature = low if f_low == 0 else high if f_high == 0 else float(brentq(residual, low, high, xtol=1e-8))
    state = cache.get(temperature) or saturation_state(temperature)
    diagnostics = dict(state.diagnostics)
    diagnostics.update({
        "ambient_pressure_bar": ambient_pressure_bar,
        "temperature_bracket_K": (low, high),
        "boiling_residual_bar": state.P_sat_bar - ambient_pressure_bar,
    })
    identity = _gas_result_identity(datapack, profile_name)
    return temperature, ImccGasSaturationResult(
        state.pO2_bar, state.species_pressures_bar, state.channel_pressures_bar,
        state.P_sat_bar, state.mole_fractions, state.mode, diagnostics,
        state.domain_flags,
        _profile_identity=identity,
        receipt=build_calculation_receipt(
            request={
                "parent_activities": parent_activities,
                "ambient_pressure_bar": ambient_pressure_bar,
                "T_bracket": T_bracket,
                "profile": profile_name,
                "options": {
                    "parent_oxides": parent_oxides,
                    "include_ions": include_ions,
                    "allow_extrapolation": allow_extrapolation,
                },
            },
            data_digests={
                "gas": identity[1] if identity is not None else None,
                "condensate": identity[2] if identity is not None else None,
            },
            solver={
                "temperature_bracket_K": (low, high),
                "temperature_brentq_xtol": 1e-8,
                "log10_pO2_bracket": (-100.0, 100.0),
                "pO2_brentq_xtol": 1e-12,
            },
        ),
        liquid_reference_status=getattr(state, "liquid_reference_status", {}),
        provenance_class=state.provenance_class,
    )
