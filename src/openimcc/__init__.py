"""openimcc -- ideal mixing of complex components for silicate melts.

Public surface. Three groups: the solve, the refusal hierarchy, and the gas
layer.

Raw ``solve_*`` kernel entry points are deliberately NOT exported. The gas
layer exposes ``oxygen_balance_from_pressure_model`` as a generic root core
for callers that supply an independent pressure model; it does not bypass the
IMCC adapter's
domain and envelope checks, which remain in ``evaluate``.

``backend.py`` is not part of this package. The MeltBackend subclasses are glue
for the simulator that spawned this code and stay upstream -- they import this
package, never the other way round.
"""

from __future__ import annotations

import json
from importlib import import_module, metadata
from pathlib import Path
from typing import TYPE_CHECKING
from urllib.parse import urlparse
from urllib.request import url2pathname

from openimcc.model import (
    EngineBindingIdentity,
    ImccAdapterLabels,
    ImccComponentOutsideDomainError,
    ImccCompositionIncompleteError,
    ImccCompositionOutsideValidatedEnvelopeError,
    ImccDatapack,
    ExcessGibbsTerm,
    ImccFerricInputUnsupportedError,
    ImccInvalidWarmStartError,
    ImccLoadedDatapack,
    ImccMQMCandidateKernelRequiresAdapterError,
    ImccMQMCandidateNonconvexError,
    ImccMQMCandidateOutOfScopeError,
    ImccMalformedDatapackError,
    ImccNonconvergenceError,
    PackRowParticipation,
    ImccRefusal,
    ImccResult,
    ImccSPComponentRequiresExtensionError,
    ImccTOutsideDatapackDomainError,
    ImccTraceLimitExceededError,
    ImccTraceMajorBiasError,
    ImccUnprovenDatapackError,
    evaluate,
    engine_binding_identity,
    label_research_datapack,
    list_excess_gibbs_interactions,
    load_datapack,
)
from openimcc.coefficient_ancestry import coefficient_ancestry
from openimcc.kernel import (
    ImccDataframeUnavailableError,
    ImccSpeciesNotFoundError,
    ImccSpeciesPairMultipleRootsError,
    ImccSpeciesPairUnstableError,
)
from openimcc.redox import (
    RedoxEndpointError,
    RedoxExcessGibbsUnsupportedError,
    RedoxInputError,
    RedoxNoLiveCoupleError,
    RedoxNumericalError,
    RedoxResult,
    evaluate_redox,
)
from openimcc.standards import (
    ImccLiquidStandardMismatchError,
    LiquidStandardMismatch,
    PackStandardNotice,
    PackLiquidStandards,
    active_liquid_standards,
    check_pack_standards,
    pack_liquid_standards,
    pack_row_liquid_standards,
)
from openimcc.diagnostics import (
    CrystalNotice,
    CrystalStatus,
    LiquidOnlyNotice,
    LiquidusBracket,
    SaturationIndex,
    liquid_only_notice,
    liquidus_bracket,
    saturation_indices,
)
from openimcc.declared_assemblage import (
    DeclaredAssemblageResult,
    EquilibriumRefusal,
    PhaseEquilibriumLabels,
    evaluate_declared_assemblage,
)
from openimcc.trace_melt import Cr3TraceActivity, cr3_trace_activity
from openimcc.p2o5 import (
    P2O5ActivityNotice,
    P2O5ActivityResult,
    P2O5FeIIINotice,
    evaluate_p2o5_activity,
)
from openimcc.mqm_mgo_sio2 import MgOSiO2MQMResult, evaluate_mgo_sio2_mqm
from openimcc.sulfur import (
    SulfurComparisonBand,
    SulfurNotice,
    SulfurResult,
    evaluate_sulfur,
)
from openimcc.trace_components import (
    TraceActivityEstimate,
    TraceActivityFlag,
    supported_trace_oxides,
)
from openimcc.uncertainty import UncertaintyRecord


def _resolve_version() -> str:
    """Installed distribution version, or an honest admission.

    A fabricated version attached to a scientific result is worse than an
    unknown one, because it looks reproducible and is not.
    """
    try:
        distribution = metadata.distribution("openimcc")
        imported_package = Path(__file__).resolve()
        installed_package = Path(
            distribution.locate_file("openimcc/__init__.py")
        ).resolve()
        if installed_package == imported_package:
            return distribution.version

        direct_url = distribution.read_text("direct_url.json")
        if direct_url is not None:
            metadata_entry = json.loads(direct_url)
            if metadata_entry.get("dir_info", {}).get("editable") is True:
                url = urlparse(metadata_entry["url"])
                if url.scheme == "file":
                    project_dir = Path(url2pathname(url.path)).resolve()
                    package_dir = imported_package.parent
                    if package_dir in (
                        (project_dir / "src/openimcc").resolve(),
                        (project_dir / "openimcc").resolve(),
                    ):
                        return distribution.version
    except Exception:
        pass
    return "0+unknown"


__version__ = _resolve_version()


# --------------------------------------------------------------------------
# Gas layer: exported, but imported lazily.
#
# gas.py is the only module that needs pandas, and `pip install openimcc`
# (core) deliberately does not pull it. If this module imported gas eagerly,
# a core install would fail on `import openimcc` -- so the whole dependency
# tiering, and the CI job that guards it, would be fiction.
#
# PEP 562 module __getattr__ gives `from openimcc import evaluate_gas` without
# paying that cost: the import happens on first attribute access, and a core
# install raises ImportError there, naming the extra, rather than at package
# import.
# --------------------------------------------------------------------------

_GAS_EXPORTS = frozenset({
    "BAR",
    "IMCC_GAS_CHANNEL_SPECIES",
    "IMCC_GAS_UNAVAILABLE_SPECIES",
    "IMCC_GAS_WORKBOOK_IN_DOMAIN_SPECIES",
    "IMCC_PARENT_OXIDES",
    "ImccGasDatapack",
    "ImccGasDuplicateIntervalError",
    "ImccGasIngestionWarning",
    "ImccGasSourceOverrideWarning",
    "ImccGasInvalidFugacityError",
    "ImccGasInvalidIntervalError",
    "ImccGasUnknownActivityError",
    "ImccGasUnrecognizedSourceError",
    "ImccGasEquilibriumRangeError",
    "ImccGasOxygenBalanceError",
    "ImccGasSaturationError",
    "ImccGasSaturationResult",
    "ImccGasResult",
    "LiquidReferenceNotice",
    "PGasPressureNotice",
    "ImccGasSpeciesNotFoundError",
    "ImccGasCrystalPolymorphError",
    "ImccGasTemperatureOutsideDomainError",
    "R_J_MOL_K",
    "SpeciesThermo",
    "default_gas_channels",
    "evaluate_gas",
    "evaluate_gas_oxygen_balance",
    "evaluate_gas_saturation",
    "gas_boiling_temperature",
    "oxygen_balance_species_metadata",
    "oxygen_balance_from_pressure_model",
    "weighted_oxygen_balance_from_pressure_model",
    "gas_species_provenance",
    "load_gas_datapack",
    "species_thermo",
    "element_to_parent_oxide",
})

if TYPE_CHECKING:  # so type checkers and IDEs still see the gas names
    from openimcc.profiles import (
        Profile,
        ProfileConflictError,
        ProfileError,
        ProfileRedoxUnavailableError,
        load_profile,
    )
    from openimcc.gas import (
        BAR,
        IMCC_GAS_CHANNEL_SPECIES,
        IMCC_GAS_UNAVAILABLE_SPECIES,
        IMCC_GAS_WORKBOOK_IN_DOMAIN_SPECIES,
        IMCC_PARENT_OXIDES,
        ImccGasDatapack,
        ImccGasDuplicateIntervalError,
        ImccGasIngestionWarning,
        ImccGasSourceOverrideWarning,
        ImccGasInvalidFugacityError,
        ImccGasInvalidIntervalError,
        ImccGasUnknownActivityError,
        ImccGasUnrecognizedSourceError,
        ImccGasEquilibriumRangeError,
        ImccGasOxygenBalanceError,
        ImccGasSaturationError,
        ImccGasSaturationResult,
        ImccGasResult,
        LiquidReferenceNotice,
        PGasPressureNotice,
        ImccGasSpeciesNotFoundError,
        ImccGasCrystalPolymorphError,
        ImccGasTemperatureOutsideDomainError,
        R_J_MOL_K,
        SpeciesThermo,
        default_gas_channels,
        element_to_parent_oxide,
        evaluate_gas,
        evaluate_gas_oxygen_balance,
        evaluate_gas_saturation,
        gas_boiling_temperature,
        oxygen_balance_species_metadata,
        oxygen_balance_from_pressure_model,
        gas_species_provenance,
        load_gas_datapack,
        species_thermo,
    )
    from openimcc.liquid_reference import (
        AuthorityWindow,
        CertificationStatus,
        EvidenceReference,
        FeOLiquidStandard,
        FeOLiquidStandardOffset,
        LiquidReferenceAuthority,
        LiquidReferenceRecord,
        feo_liquid_standard,
        feo_liquid_standard_offset,
        liquid_reference_authority,
        liquid_reference_records,
    )
    import openimcc.subsolidus as subsolidus


def __getattr__(name: str):
    if name == "subsolidus":
        return import_module(".subsolidus", __name__)
    if name in {
        "Profile",
        "ProfileError",
        "ProfileConflictError",
        "ProfileRedoxUnavailableError",
        "load_profile",
    }:
        from openimcc import profiles
        return getattr(profiles, name)
    if name in {
        "AuthorityWindow", "CertificationStatus", "EvidenceReference", "LiquidReferenceAuthority",
        "FeOLiquidStandard", "FeOLiquidStandardOffset", "LiquidReferenceRecord",
        "feo_liquid_standard", "feo_liquid_standard_offset",
        "liquid_reference_authority", "liquid_reference_records",
    }:
        from openimcc import liquid_reference
        return getattr(liquid_reference, name)
    if name in _GAS_EXPORTS:
        try:
            from openimcc import gas
        except ImportError as exc:  # pragma: no cover - depends on install extras
            raise ImportError(
                f"openimcc.{name} needs the gas layer, which requires pandas. "
                'Install it with: pip install "openimcc[gas]"'
            ) from exc
        return getattr(gas, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)


__all__ = [
    "__version__",
    "coefficient_ancestry",
    # --- solve ------------------------------------------------------------
    "load_datapack",
    "load_profile",
    "Profile",
    "list_excess_gibbs_interactions",
    "evaluate",
    "supported_trace_oxides",
    "engine_binding_identity",
    "EngineBindingIdentity",
    "label_research_datapack",
    "ImccDatapack",
    "ExcessGibbsTerm",
    "ImccLoadedDatapack",
    "ImccResult",
    "ImccAdapterLabels",
    # --- refusals ---------------------------------------------------------
    # ImccRefusal is the base: `except ImccRefusal` catches every typed
    # decline, which is what makes the exit-2 contract usable from Python as
    # well as from the shell. Exporting only the leaves would force callers to
    # enumerate them and to re-enumerate on every release.
    "ImccRefusal",
    "ImccLiquidStandardMismatchError",
    "ImccTOutsideDatapackDomainError",
    "ImccCompositionOutsideValidatedEnvelopeError",
    "ImccCompositionIncompleteError",
    "ImccComponentOutsideDomainError",
    "ImccSpeciesNotFoundError",
    "ImccSpeciesPairUnstableError",
    "ImccSpeciesPairMultipleRootsError",
    "ImccMQMCandidateKernelRequiresAdapterError",
    "ImccMQMCandidateNonconvexError",
    "ImccMQMCandidateOutOfScopeError",
    "ImccDataframeUnavailableError",
    "ImccSPComponentRequiresExtensionError",
    "ImccTraceLimitExceededError",
    "ImccTraceMajorBiasError",
    "ImccFerricInputUnsupportedError",
    "ImccMalformedDatapackError",
    "ProfileError",
    "ProfileConflictError",
    "ProfileRedoxUnavailableError",
    "ImccUnprovenDatapackError",
    "ImccNonconvergenceError",
    "ImccInvalidWarmStartError",
    # --- crystal saturation and liquidus diagnostics --------------------
    "CrystalStatus",
    "CrystalNotice",
    "SaturationIndex",
    "LiquidusBracket",
    "LiquidOnlyNotice",
    "saturation_indices",
    "liquidus_bracket",
    "liquid_only_notice",
    # --- declared crystal assemblages -------------------------------
    "DeclaredAssemblageResult",
    "EquilibriumRefusal",
    "PhaseEquilibriumLabels",
    "evaluate_declared_assemblage",
    "subsolidus",
    # --- opt-in Fe redox --------------------------------------------------
    "evaluate_redox",
    "RedoxResult",
    "RedoxInputError",
    "RedoxExcessGibbsUnsupportedError",
    "RedoxNoLiveCoupleError",
    "RedoxEndpointError",
    "RedoxNumericalError",
    # --- liquid reference standards --------------------------------------
    "PackLiquidStandards",
    "PackStandardNotice",
    "LiquidStandardMismatch",
    "active_liquid_standards",
    "pack_liquid_standards",
    "pack_row_liquid_standards",
    "check_pack_standards",
    # --- pack row participation -------------------------------------------
    "PackRowParticipation",
    "TraceActivityEstimate",
    "TraceActivityFlag",
    "UncertaintyRecord",
    # --- opt-in trace-melt activity candidates ---------------------------
    "Cr3TraceActivity",
    "cr3_trace_activity",
    # --- opt-in dilute P2O5 activity ------------------------------------
    "P2O5ActivityNotice",
    "P2O5ActivityResult",
    "P2O5FeIIINotice",
    "evaluate_p2o5_activity",
    # --- opt-in experimental MgO–SiO2 MQM binary ------------------------
    "MgOSiO2MQMResult",
    "evaluate_mgo_sio2_mqm",
    # --- opt-in sulfur solubility and matte saturation -------------------
    "SulfurNotice",
    "SulfurComparisonBand",
    "SulfurResult",
    "evaluate_sulfur",
    # --- gas (lazy; needs the [gas] extra) --------------------------------
    "load_gas_datapack",
    "evaluate_gas",
    "evaluate_gas_oxygen_balance",
    "evaluate_gas_saturation",
    "gas_boiling_temperature",
    "oxygen_balance_species_metadata",
    "oxygen_balance_from_pressure_model",
    "weighted_oxygen_balance_from_pressure_model",
    "gas_species_provenance",
    "ImccGasDatapack",
    "ImccGasDuplicateIntervalError",
    "ImccGasIngestionWarning",
    "ImccGasSourceOverrideWarning",
    "ImccGasInvalidFugacityError",
    "ImccGasInvalidIntervalError",
    "ImccGasUnknownActivityError",
    "ImccGasUnrecognizedSourceError",
    "ImccGasEquilibriumRangeError",
    "ImccGasOxygenBalanceError",
    "ImccGasSaturationError",
    "ImccGasSaturationResult",
    "ImccGasResult",
    "LiquidReferenceNotice",
    "PGasPressureNotice",
    "ImccGasSpeciesNotFoundError",
    "ImccGasCrystalPolymorphError",
    "ImccGasTemperatureOutsideDomainError",
    "SpeciesThermo",
    "species_thermo",
    "CertificationStatus",
    "AuthorityWindow",
    "EvidenceReference",
    "FeOLiquidStandard",
    "FeOLiquidStandardOffset",
    "LiquidReferenceAuthority",
    "LiquidReferenceRecord",
    "feo_liquid_standard",
    "feo_liquid_standard_offset",
    "liquid_reference_authority",
    "liquid_reference_records",
    "default_gas_channels",
    "element_to_parent_oxide",
    # BAR is exported on purpose. evaluate_gas returns pressures in BAR while
    # the simulator's own vapour layer returns Pa -- exactly 5 dex apart. That
    # difference is invisible in a log-residual table, so the unit belongs at
    # the public surface where a caller trips over it.
    "BAR",
]
