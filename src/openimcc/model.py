"""IMCC-SF04 domain adapter: JSON datapack loader and caller-facing API.

Wraps the kernel from ``openimcc.kernel`` with a JSON datapack loader, a
wt-to-mol basis converter, and a caller-facing label block.

This module is the MODEL half and is deliberately free of simulator policy:
its only non-model dependency is ``openimcc.scalar_boundary`` (a stdlib-only
leaf). The ``MeltBackend`` surface used by ``resolve_backend`` lives in
the simulator's backend glue.
"""

from __future__ import annotations

import json
import hashlib
import math
from dataclasses import dataclass, field, replace
from fractions import Fraction
from importlib import resources
from pathlib import Path
from collections.abc import Mapping, Sequence
from types import MappingProxyType
from typing import TYPE_CHECKING, Any, Dict, Optional

import numpy as np

from openimcc._constants import (
    MOLAR_MASS_G_MOL as _OXIDE_MOLAR_MASS_G_MOL,
    R_J_MOL_K as _R_J_MOL_K,
)
from openimcc.json_utils import (
    DuplicateJsonKeyError,
    reject_duplicate_json_keys,
)

if TYPE_CHECKING:
    from openimcc.gas import ImccGasDatapack
    from openimcc.profiles import Profile

from openimcc.kernel import (
    ImccComponentOutsideDomainError,
    ImccCompositionIncompleteError,
    ImccDatapack,
    ImccFerricInputUnsupportedError,
    ImccInvalidWarmStartError,
    ImccMQMCandidateKernelRequiresAdapterError,
    ImccMQMCandidateNonconvexError,
    ImccMQMCandidateOutOfScopeError,
    MqmCandidatePairParameter,
    MqmCandidateTernaryParameter,
    MqmCandidateBlock,
    ImccNonconvergenceError,
    PackRowParticipation,
    ImccRefusal,
    ImccResult,
    ImccTOutsideDatapackDomainError,
    ImccTraceMajorBiasError,
    _KernelBindingManifest,
    _cache_pack_digests,
    _PUBLISHED_DATAPACK_SHA256,
    _PUBLISHED_MODEL_ID,
    _EXCESS_GIBBS_MODEL_ID,
    _kernel_datapack_binding_payload,
    _label_loaded_datapack,
    _mqm_candidate_component_basis_correction,
    _mqm_candidate_parent_activity_factors,
    _mqm_candidate_pool_moles_from_parents,
    _published_datapack_manifest_hash,
    _solve_imcc_sf04_with_seed,
    label_research_datapack,
    solve_imcc_sf04,
)
from openimcc.scalar_boundary import is_declared_real_scalar
from openimcc.receipt import build_calculation_receipt
from openimcc.trace_envelope_calibration import (
    CR_CALIBRATED_ENVELOPE_ID,
    ENVELOPE_T_RANGE_K,
    MN_CALIBRATED_ENVELOPE_ID,
)
from openimcc.trace_components import (
    _TRACE_COMPONENT_MAX_MOLE_FRACTION,
    _TRACE_COMPONENT_MAX_TOTAL_MOLE_FRACTION,
    _TRACE_STRICT_BOUND_CAP_DEX,
    TraceActivityFlag,
    TraceActivityEstimate,
    TraceComponentsOutsideMeltModelNotice,
    TraceMajorBiasFlag,
    _single_cation_oxide_counts,
    _TraceRedoxMemo,
    _resolve_trace_activity,
    trace_component_rule,
    trace_activity_bias_estimate,
)
from openimcc.uncertainty import uncertainty_record


DEFAULT_MELT_PACK_NAME = "imcc-sf04-d066-v4.json"
DEFAULT_D066_VERSION = "1.0.6-d066-v4"
_NO_FEO_LIQUID_CANDIDATE = object()
_FEO_LIQUID_CANDIDATE_ABSENT = object()

_EXPECTED_PARENT_OXIDES = (
    "SiO2",
    "MgO",
    "FeO",
    "CaO",
    "Al2O3",
    "TiO2",
    "Na2O",
    "K2O",
)

_PUBLISHED_CORE_ROWS = 38

_D066_MODEL_ID = "IMCC-SF04-D066"
_MQM_CANDIDATE_V1_VERSION = "1.0.0-d066-mqm-candidate-v1"
_MQM_CANDIDATE_V2_VERSION = "1.0.0-d066-mqm-candidate-v2"
_MQM_CANDIDATE_V3_VERSION = "1.0.0-d066-mqm-candidate-v3"
_MQM_CANDIDATE_V4_VERSION = "1.0.0-d066-mqm-candidate-v4"
_MQM_CANDIDATE_VERSIONS = {
    _MQM_CANDIDATE_V1_VERSION,
    _MQM_CANDIDATE_V2_VERSION,
    _MQM_CANDIDATE_V3_VERSION,
    _MQM_CANDIDATE_V4_VERSION,
}
_SR_CANDIDATE_MODEL_ID = "IMCC-SF04-D066-SR-CANDIDATE"
_P2O5_CANDIDATE_MODEL_ID = "IMCC-SF04-D066-P2O5-CANDIDATE"
_SR_CANDIDATE_PARENT_OXIDES = _EXPECTED_PARENT_OXIDES + ("SrO",)
_P2O5_CANDIDATE_PARENT_OXIDES = _EXPECTED_PARENT_OXIDES + ("P2O5",)
_SR_CANDIDATE_ROWS = (
    "SrAl2O4", "SrAl4O7", "SrAl12O19", "Sr3Al2O6",
    "Sr4Al2O7", "SrSiO3", "Sr2SiO4",
)
_P2O5_CANDIDATE_ROWS = ("Mg3(PO4)2", "Ca3(PO4)2")
_D066_CORE_ROWS = (
    "Mg2SiO4", "MgSiO3", "MgAl2O4", "MgTiO3", "MgTi2O5", "Mg2TiO4",
    "Al6Si2O13", "CaAl2O4", "CaAl4O7", "Ca12Al14O33", "CaSiO3",
    "CaAl2Si2O8", "CaMgSi2O6", "Ca2MgSi2O7", "Ca2Al2SiO7", "CaTiO3",
    "Ca2SiO4", "CaTiSiO5", "FeTiO3", "Fe2SiO4", "FeAl2O4", "CaAl12O19",
    "Mg2Al4Si5O18", "Na2SiO3", "Na2Si2O5", "NaAlSiO4", "NaAlSi3O8",
    "NaAlO2", "Na2TiO3", "NaAlSi2O6", "K2SiO3", "K2Si2O5", "KAlSiO4",
    "KAlSi3O8", "KAlO2", "KAlSi2O6", "K2Si4O9", "KCaAlSi2O7",
)
_D066_TRANSLATED_ROWS = frozenset(
    {"KAlSiO4", "KAlSi3O8", "KAlO2", "KAlSi2O6"}
)
_D066_REFERENCE_UNKNOWN_ROWS = frozenset(
    {"K2SiO3", "K2Si2O5", "K2Si4O9"}
)
_D066_E25_ROWS = frozenset({"KCaAlSi2O7"})
_D066_CARRIED_PUBLISHED_ROWS = frozenset(
    name
    for name in _D066_CORE_ROWS
    if name not in (
        _D066_TRANSLATED_ROWS
        | _D066_REFERENCE_UNKNOWN_ROWS
        | _D066_E25_ROWS
    )
)
_D066_ROW_COVERAGE = MappingProxyType(
    {
        name: label
        for rows, label in (
            (_D066_TRANSLATED_ROWS, "D-translated-d066"),
            (_D066_REFERENCE_UNKNOWN_ROWS, "D-reference-unknown"),
            (_D066_E25_ROWS, "D-e25-kcaalsi2o7"),
            (_D066_CARRIED_PUBLISHED_ROWS, "D-carried-published"),
        )
        for name in rows
    }
)
_D066_E25_INACTIVE_REASON = "E25: out of liquid domain; owner-confirmed"

_SP_EXTENSION_MODEL_ID = "IMCC-SF04-EXT"
_SP_EXTENSION_PARENTS = ("S", "P2O5")
_SP_EXTENSION_TIER = "EXT-SP"
_SP_EXTENSION_FLAG = "enable_sp_extension"
_SP_EXTENSION_PROVENANCE_CLASS = "extension-compound-thermo"
_ENVELOPE_RELATIVE_SLACK = 1.0e-5
_ACID_SINK_FAMILY_SHARE = 0.20
_PARENT_CATION_SYMBOL = MappingProxyType(
    {
        "SiO2": "Si",
        "MgO": "Mg",
        "FeO": "Fe",
        "CaO": "Ca",
        "Al2O3": "Al",
        "TiO2": "Ti",
        "Na2O": "Na",
        "K2O": "K",
        "S": "S",
        "P2O5": "P",
    }
)
# Data derivation (2026-09-25; no solver retune):
# (a) The smallest strict-path validated ratio is 1.95684635346e-3
#     (kume2000_s145, 1823 K), and every SF04 Table 5 rock also remains
#     unflagged.
# (b) At 1473 K, evaluate both binaries with both overrides and scan
#     X_Me2O=.450,.451,...,.500. For each point, residual is
#     log10(a_model(Me2O)) minus the linear bridge between the published
#     anchors. The relevant boundary rows are:
#
#       binary       X       ratio             bridge residual   below floor  flag
#       K2O-SiO2     .493    2.183642e-3       +1.33              no           no
#       K2O-SiO2     .494    1.864382e-3       +1.40              yes          yes
#       K2O-SiO2     .495    1.547655e-3       +1.47              yes          yes
#       K2O-SiO2     .496    1.233415e-3       +1.57              yes          yes
#       Na2O-SiO2    .497    2.472783e-3       +0.47              no           no
#       Na2O-SiO2    .498    1.644304e-3       +0.64              yes          yes
#       Na2O-SiO2    .499    8.225617e-4       +0.93              yes          yes
#       Na2O-SiO2    .500    5.783685e-5       +2.07              yes          yes
#
# The K bridge is -7.46 at X=.457 to -7.27 at X=.500; the Na bridge is
# -6.220 at X=.450 to -5.622 at X=.500. The largest (b) ratio below the
# floor is therefore 1.86438232260e-3 at K2O-SiO2 X=.494. The same 0.001
# scan at the other temperatures gives this compact stability table (the
# first sub-floor point is also the largest sub-floor point in each scan):
#
#       T (K)   K2O-SiO2 X / ratio       Na2O-SiO2 X / ratio
#       1373    .493 / 1.762926e-3       .498 / 1.410644e-3
#       1473    .494 / 1.864382e-3       .498 / 1.644304e-3
#       1573    .495 / 1.863152e-3       .498 / 1.879865e-3
#
# Every stability-table ratio stays below the final cut; the 1473 K
# published-anchor evidence sets the lower bound.
# The admissible window is (1.86438232260e-3, 1.95684635346e-3), so use
# their geometric mean, sqrt(product) = 1.91005490744e-3. This is a
# predict-and-flag threshold, not a coefficient change.
_SPECIES_COVERAGE_EDGE_RATIO = 1.9100549074388355e-3
# The benchmark range uses the tracked Hastie case-4 K points and the bench
# runner's default gas pack. Key by the complete melt-pack identity so a new
# or external pack cannot inherit another pack's measured bias.
_SCORED_D066_V5_IDENTITY = (
    "IMCC-SF04-D066",
    "13a185563870ec1a9c20d51bd25fb58df08c9bbbbdf7b2212b0f43ead64738cf",
)
_FEO_HESS_CANDIDATE_IDENTITY = (
    "IMCC-SF04-D066",
    "055573b12e60221473bfcf0b0d3b0681b23de1dea062bf67c229059c82cb53aa",
)

# Evidence scores are keyed once by complete pack identity. Values are the
# family-specific benchmark text for alkali bias, or None when that family has
# a scored notice but no pack-specific text value.
_SCORED_PACK_IDENTITIES = MappingProxyType(
    {
        (
            "IMCC-SF04",
            "ae979b68295f6e653fb1c37d6b381f06cb0be8d4c5b421e673420a6e4596357c",
        ): MappingProxyType({"alkali-bias": "−1.20 to −1.26 dex"}),
        (
            "IMCC-SF04-EXT",
            "de51a9bcf52724fd4b06e9cb639779f31189d86ecf304073fd72fc3019f29770",
        ): MappingProxyType({"alkali-bias": "−1.20 to −1.26 dex"}),
        (
            "IMCC-SF04-D066",
            "02c88c04fe09f8f494adda8a76e1f95fee536d11b2b6d66639aaea097fce5e75",
        ): MappingProxyType({"alkali-bias": "−1.17 to −1.22 dex"}),
        (
            "IMCC-SF04-D066",
            "45e12de67ee8effa56fe3935e12e66e0dda2ea73ce877dc598ccda3faaea453f",
        ): MappingProxyType({"alkali-bias": "−1.17 to −1.22 dex"}),
        (
            "IMCC-SF04-D066",
            "25125d24b9a7f3907773811c245b8137f40e46794caba5ce12f9ea26b7a49ce8",
        ): MappingProxyType({"alkali-bias": "−1.17 to −1.22 dex"}),
        (
            "IMCC-SF04-D066",
            "efd2330f57d366b660e100d821806054b59134cb95b6404e1f9c27b5e468893e",
        ): MappingProxyType({"alkali-bias": "−1.18 to −1.24 dex"}),
        (
            "IMCC-SF04-D066",
            "252f8705a3d04799ab9131836785992ffbedb6e01c98780c849498f4836804f2",
        ): MappingProxyType({"alkali-bias": "−1.18 to −1.24 dex"}),
        (
            "IMCC-SF04-D066",
            "0879f5a8e94dfd844ed5cfcd900677b496a89e717a85f320b3e0b374ebcdc3b0",
        ): MappingProxyType(
            {
                "alkali-bias": "−1.18 to −1.24 dex",
                "melt-composition-envelope": None,
            }
        ),
        _SCORED_D066_V5_IDENTITY: MappingProxyType(
            {
                "alkali-bias": "−1.17 to −1.22 dex",
                "na2o-activity-bias": None,
                "cao-sio2-activity-bias": None,
                "cao-tio2-activity-bias": None,
                "multicomponent-activity-pattern": None,
                "anorthite-row-sensitivity": None,
                "silicate-vapour-product-low-near-liquidus": None,
                "low-temperature-uncertain": None,
            }
        ),
        (
            "IMCC-SF04-D066",
            "ac88aa2272c50d1cbf300634737c5d0071bddee0cd0f0483a6530c4a4992c393",
        ): MappingProxyType({"alkali-bias": "−1.18 to −1.24 dex"}),
        _FEO_HESS_CANDIDATE_IDENTITY: MappingProxyType(
            {"feo-hess-candidate": None}
        ),
    }
)


def _melt_notice_score(family: str, identity: tuple[str, str]) -> str:
    """Return whether this complete pack identity has scored a notice family."""
    return (
        "scored"
        if family in _SCORED_PACK_IDENTITIES.get(identity, {})
        else "unscored"
    )


class _CodedMeltNotice(str):
    """String-compatible melt notice carrying its source family and score."""

    family: str
    score: str
    metadata: Mapping[str, object]

    def __new__(
        cls,
        message: str,
        family: str,
        score: str,
        metadata: Mapping[str, object] | None = None,
    ):
        notice = super().__new__(cls, message)
        notice.family = family
        notice.score = score
        if metadata is not None:
            notice.metadata = MappingProxyType(dict(metadata))
        return notice

    def __reduce__(self):
        args = (str(self), self.family, self.score)
        if hasattr(self, "metadata"):
            args += (dict(self.metadata),)
        return type(self), args


def _coded_melt_notice(
    family: str,
    score: str,
    message: str,
    metadata: Mapping[str, object] | None = None,
) -> str:
    """Attach code, score, and optional metadata while preserving notice text."""
    return _CodedMeltNotice(message, family, score, metadata)


_ALKALI_BIAS_BENCH_URL = "https://github.com/simonrowland/openimcc"

# At 1673 K the 38 held-out Mathieu rows with x(CaO+MgO) in [0.30, 0.40)
# have median +0.77 dex (range +0.37 to +1.20); below 0.30, the three rows
# are mixed (−0.26 to +1.37). This makes 0.30 the lowest observed basicity
# boundary with a consistently positive residual. Basicity is the CaO+MgO
# mole fraction on the complete parent-oxide basis. Independently, Na2O/SiO2
# >= 1 catches the severe low-silica Mathieu and Na-rich Pak binary errors.
# Scored on D066 v5 only; candidate identities do not inherit these residuals.
_NA2O_ACTIVITY_BIAS_UNSCORED_NOTICE = (
    "na2o-activity-bias-unscored: Na2O activity and Na(g) pressure bias evidence "
    "was measured on D066 v5; this pack has not been scored."
)
_NA2O_ACTIVITY_BIAS_RATIO_MIN = 1.0
_NA2O_ACTIVITY_BIAS_BASICITY_MIN = 0.30
_NA2O_ACTIVITY_BIAS_NOTICE = (
    "na2o-activity-bias: Na2O activity and Na(g) pressure are over-predicted. "
    "At 1673 K only (temperature dependence untested), held-out Mathieu "
    "(2009) CMAS rows show: x(CaO+MgO) 0.30–<0.40, median +0.77 dex "
    "(range +0.37 to +1.20; n=12); x(CaO+MgO) >= 0.40 with Na2O/SiO2 < 1, "
    "median +1.53 dex (range +0.81 to +2.67; n=17); Na2O/SiO2 >= 1, "
    "median +4.29 dex (range +4.03 to +4.46; n=6). Pak et al. (1989) "
    "Na-rich binary points at Na2O/SiO2 ratios 1.5 and 1 are +2.76 and "
    "+1.74 dex; its Ca-bearing points at x(CaO) 0.32 and 0.42 are +0.49 and "
    "+0.67 dex; higher-silica Ca-free points are slightly negative. Evidence: "
    "R. Mathieu, PhD thesis, INPL Nancy (2009), "
    "https://docnum.univ-lorraine.fr/public/INPL/2009_MATHIEU_R.pdf (method: "
    "Mathieu et al. 2008, DOI 10.1016/j.jnoncrysol.2008.07.004); Pak et al. "
    "1989, DOI 10.2355/isijinternational.29.318. The cause remains unresolved."
)

_K_AL_OVERSEQUESTRATION_MIN_FRACTION = 0.5
_K_AL_ASSOCIATES = frozenset(
    {"KAlO2", "KAlSiO4", "KAlSi2O6", "KAlSi3O8", "KCaAlSi2O7"}
)
_K_AL_OVERSEQUESTRATION_NOTICE = (
    "k-al-over-sequestration: the one-particle mixing-entropy limit can "
    "over-sequester K in K-Al associates, biasing p(K) low; measured on one "
    "aluminous illite melt as about 1 dex or more (Hastie et al. 1981, NBSIR "
    "81-2279 sec. 8.2, Beaver's Bend illite; "
    "https://doi.org/10.6028/NBS.IR.81-2279); not validated for basaltic or "
    "other compositions and not a calibrated correction."
)

# The 0.2% trigger is an intentionally permissive sampled onset, not a
# per-melt leverage estimate: in a boundary-focused FC87-vs-v5 row-swap sweep,
# no sampled melt with a maximum parent log-activity shift >=0.1 dex was
# missed, but 10 of 162 firings (6.2%) shifted by less than 0.1 dex. Those
# false alerts were at trace CaO (0.1-0.2 wt%) and Al2O3 (0.1-1 wt%) in this
# grid. A firing means the row may matter, not that it does; 0.2% is not a
# physical crossover or an error bound. A per-evaluate row-swap solve would
# add a second speciation solve, a cost a disclosure does not justify. The
# gate fires on most Ca-Al-Si melts, like the K-Al notice; sweep details are in
# docs/validation/anorthite-disposition.md.
_ANORTHITE_ROW_SENSITIVITY_MIN_AL_FRACTION = 0.002
_ANORTHITE_ROW_SENSITIVITY_NOTICE = (
    "anorthite-row-sensitivity: this is a model-sensitivity disclosure; "
    "the D066 v5 row was chosen on thermochemical consistency. Model-output "
    "shifts, not observed residuals: the isolated published FC87 row swap "
    "raises p(Na) and p(K) about 0.13–0.21 dex in basalt and regolith "
    "compositions, and p(Na) about 0.5 dex in a Na-bearing highland "
    "anorthosite at 1800–2100 K. On the alkali-free Stolyarova, Shornikov & "
    "Shultz (1996) CAS grid at 1933 K, log10 activities shift by up to "
    "0.425 dex for Al2O3, 0.244 dex for CaO, and 0.291 dex for SiO2. "
    "Published activity comparisons are mixed. See "
    "docs/validation/anorthite-disposition.md. It is not a calibrated correction."
)
_ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE = (
    "anorthite-row-sensitivity-unscored: the CaAl2Si2O8 row-sensitivity "
    "evidence was evaluated on D066 v5; this pack has not "
    "been scored."
)


def _na2o_activity_bias_notice(
    parent_oxides: Sequence[str],
    moles: np.ndarray,
    model_id: str,
    binding_digest: str,
) -> str | None:
    """Flag Na-bearing melts in either held-out composition region."""
    score = _melt_notice_score("na2o-activity-bias", (model_id, binding_digest))
    notice = (
        _NA2O_ACTIVITY_BIAS_NOTICE
        if score == "scored"
        else _NA2O_ACTIVITY_BIAS_UNSCORED_NOTICE
    )
    try:
        na_index = parent_oxides.index("Na2O")
        silica_index = parent_oxides.index("SiO2")
    except ValueError:
        return None
    na = float(moles[na_index])
    silica = float(moles[silica_index])
    if na <= 0.0:
        return None
    if silica > 0.0 and na / silica >= _NA2O_ACTIVITY_BIAS_RATIO_MIN:
        return _coded_melt_notice("na2o-activity-bias", score, notice)
    basicity = 0.0
    total = float(moles.sum())
    if total <= 0.0:
        return None
    for name in ("CaO", "MgO"):
        if name in parent_oxides:
            basicity += float(moles[parent_oxides.index(name)])
    if basicity / total >= _NA2O_ACTIVITY_BIAS_BASICITY_MIN:
        return _coded_melt_notice("na2o-activity-bias", score, notice)
    return None


def _complex_fractions_by_name(result: ImccResult) -> dict[str, float]:
    complex_names = result.species_names[len(result.parent_oxides):]
    return dict(
        zip(complex_names, (float(value) for value in result.complex_x), strict=True)
    )


def _k_al_oversequestration_notice(
    result: ImccResult,
    kernel_pack: ImccDatapack,
    model_id: str,
    binding_digest: str,
) -> str | None:
    """Flag solved melts with at least half their K in K-Al associates."""
    try:
        k_index = result.parent_oxides.index("K2O")
    except ValueError:
        return None
    analytical_k = float(result.parent_x[k_index])
    if analytical_k <= 0.0 or result.D <= 0.0:
        return None

    # Each listed row binds 0.5 mol K2O. complex_x is per total-species mole,
    # D = analytical-basis moles / total-species moles, and parent_x(K2O) is
    # analytical K2O per basis mole. Thus sum(nu*g)/(D*parent_x) is the
    # fraction of analytical K2O in these complexes.
    #
    # Why 0.5: the structural error is in how the ideal associated solution
    # counts mixing entropy. Each complex is one particle, so binding K into
    # large K-Al-Si complexes removes K configurational entropy that a
    # real aluminosilicate melt keeps. That error acts on whichever K is bound,
    # so the predicted mu(K2O), and hence p(K), is controlled by the K-Al
    # complexes only once they hold the majority of the K inventory. Below
    # that, free K2O and K-Si complexes dominate a(K2O) and the K-Al rows only
    # perturb it. "At least half" is therefore a sensitivity gate: the point
    # from which this structural limit governs the K prediction. It is not a
    # physical crossover, and it does not predict the size of the error; the
    # cited magnitude belongs to the single experiment, whose fraction is
    # about 0.99998, far above the gate. Al-free K2O-SiO2 melts give 0 and
    # never trigger.
    complex_fractions = _complex_fractions_by_name(result)
    bound_k = sum(
        float(kernel_pack.nu[k_index, row_index])
        * complex_fractions.get(name, 0.0)
        for row_index, name in enumerate(kernel_pack.reactions)
        if name in _K_AL_ASSOCIATES
    )
    fraction = bound_k / (float(result.D) * analytical_k)
    if fraction < _K_AL_OVERSEQUESTRATION_MIN_FRACTION:
        return None
    score = _melt_notice_score(
        "k-al-over-sequestration", (model_id, binding_digest)
    )
    return _coded_melt_notice(
        "k-al-over-sequestration", score, _K_AL_OVERSEQUESTRATION_NOTICE
    )


def _anorthite_row_sensitivity_notice(
    result: ImccResult,
    kernel_pack: ImccDatapack,
    model_id: str,
    binding_digest: str,
) -> str | None:
    """Flag solved melts with enough analytical Al2O3 bound in anorthite."""
    try:
        al_index = result.parent_oxides.index("Al2O3")
        row_index = kernel_pack.reactions.index("CaAl2Si2O8")
    except ValueError:
        return None
    analytical_al = float(result.parent_x[al_index])
    if analytical_al <= 0.0 or result.D <= 0.0:
        return None

    # complex_x is per total-species mole, D converts that to analytical-basis
    # moles, and nu_Al is the row's Al2O3 stoichiometry. The inclusive threshold
    # is the first >0.1-dex row-swap leverage found on the documented CAS grid;
    # composition-dependent shifts make it neither a physical crossover nor
    # an error bound.
    complex_fraction = _complex_fractions_by_name(result).get(
        "CaAl2Si2O8", 0.0
    )
    bound_al = (
        float(kernel_pack.nu[al_index, row_index])
        * complex_fraction
    )
    fraction = bound_al / (float(result.D) * analytical_al)
    if fraction < _ANORTHITE_ROW_SENSITIVITY_MIN_AL_FRACTION:
        return None

    score = _melt_notice_score(
        "anorthite-row-sensitivity", (model_id, binding_digest)
    )
    message = (
        _ANORTHITE_ROW_SENSITIVITY_NOTICE
        if score == "scored"
        else _ANORTHITE_ROW_SENSITIVITY_UNSCORED_NOTICE
    )
    return _coded_melt_notice("anorthite-row-sensitivity", score, message)


def _alkali_bias_notice(model_id: str, binding_digest: str) -> str:
    identity = (model_id, binding_digest)
    score = _melt_notice_score("alkali-bias", identity)
    if score == "unscored":
        message = (
            "K predictions against Hastie 1981 KEMS pressures (case 4) have "
            f"not been evaluated for this {model_id} pack; see "
            f"{_ALKALI_BIAS_BENCH_URL}"
        )
    else:
        measured_bias = _SCORED_PACK_IDENTITIES[identity]["alkali-bias"]
        message = (
            f"K predictions from {model_id} remain low against Hastie 1981 KEMS "
            f"pressures (case 4: {measured_bias}); see {_ALKALI_BIAS_BENCH_URL}; "
            "K2Si2O5 source choice: docs/validation/k2si2o5-disposition.md"
        )
    return _coded_melt_notice("alkali-bias", score, message)


# CaO–SiO2 activity-bias notice. Derivation from Kume 2000, Omori and
# Sanbongi 1961, and Stolyarova 1991. The residuals support a notice, not
# a coefficient change. The measured text is only for the typed D066 v5
# identity in the scored-pack table. Any other loaded identity
# inside the same composition and temperature gate gets the unscored
# code, so a later pack cannot inherit this evidence.
#
# Independent silica activities support a low bias from roughly x(CaO)=0.42.
# On D066 v4, Kume 2000
# Table 1 at 1873 K had mean residual −0.507 dex (range −0.641 to −0.334),
# and Omori–Sanbongi 1961 silica activities, converted from β-cristobalite to
# liquid, had mean residual −0.441 dex (range −0.722 to −0.192). The D066 v5
# refit raises predicted log10(a(SiO2)) 0.045–0.410 dex over
# x(CaO)=[0.42, 0.56) at 1873–1933 K. In the strong interval the shift is
# non-monotonic, spanning 0.076–0.479 dex and peaking near x(CaO)=0.614.
# The cited measurements still show a low
# silica activity, but prior residual magnitudes are not carried as current
# pack scores. The basic side
# approaches Ca2SiO4. There the direct Stolyarova 1991 Table IIb
# comparison reaches about 0.6–1.0 dex low for x(CaO)≈0.56–0.67, but
# Table IIb's absolute scale conflicts with the same paper's Table Ib
# pSiO and atomic-oxygen pressures. At x(CaO)=0.62 the D066 v4 pressure-
# implied residual is 0.25–0.29 dex low. The pack has no Ca3SiO5 associate; the
# notice continues through x(CaO)=0.70. No target data were available at
# 1973 K, so that map is outside the notice window.
#
# Gates use the loaded parent mole vector after wt→mol conversion,
# including extension parents when they are present. Effectively binary when
# the named pair makes up at least 0.98 of total parent moles and every other
# parent is below 0.01 of the total. Both pair amounts must be positive.
_BINARY_PAIR_MIN_SHARE = 0.98
_BINARY_PAIR_OTHER_PARENT_MAX = 0.01


def _effectively_binary_pair_moles(
    parent_oxides: Sequence[str],
    moles: np.ndarray,
    first_oxide: str,
    second_oxide: str,
) -> tuple[float, float, float] | None:
    try:
        first_index = parent_oxides.index(first_oxide)
        second_index = parent_oxides.index(second_oxide)
    except ValueError:
        return None
    total = float(moles.sum())
    if total <= 0.0:
        return None
    first = float(moles[first_index])
    second = float(moles[second_index])
    if first <= 0.0 or second <= 0.0:
        return None
    binary = first + second
    if binary / total < _BINARY_PAIR_MIN_SHARE:
        return None
    for index, name in enumerate(parent_oxides):
        if name in (first_oxide, second_oxide):
            continue
        if float(moles[index]) / total >= _BINARY_PAIR_OTHER_PARENT_MAX:
            return None
    return first, second, binary


def _effectively_within_parent_set_moles(
    parent_oxides: Sequence[str],
    moles: np.ndarray,
    allowed_oxides: Sequence[str],
) -> bool:
    """Whether allowed parents cover 98% and each excluded parent is <1%."""
    total = float(np.sum(moles))
    if total <= 0.0:
        return False
    allowed = set(allowed_oxides)
    allowed_amount = math.fsum(
        float(moles[index])
        for index, name in enumerate(parent_oxides)
        if name in allowed
    )
    if allowed_amount / total < _BINARY_PAIR_MIN_SHARE:
        return False
    return all(
        float(moles[index]) / total < _BINARY_PAIR_OTHER_PARENT_MAX
        for index, name in enumerate(parent_oxides)
        if name not in allowed
    )


def _mqm_candidate_in_scope(
    parent_oxides: Sequence[str],
    moles: np.ndarray,
    candidate: MqmCandidateBlock | None,
) -> bool:
    if candidate is None:
        return True
    if candidate.pair_parameters:
        if not _effectively_within_parent_set_moles(
            parent_oxides,
            moles,
            candidate.parent_oxide_names or candidate.free_pool,
        ):
            return False
        if {"NaO0.5", "KO0.5"} & set(candidate.free_pool):
            parent_moles = {
                name: float(moles[index])
                for index, name in enumerate(parent_oxides)
            }
            alkali_component_moles = 2.0 * math.fsum(
                parent_moles.get(name, 0.0) for name in ("Na2O", "K2O")
            )
            if alkali_component_moles > 0.0:
                silica_moles = parent_moles.get("SiO2", 0.0)
                subsystem_moles = silica_moles + alkali_component_moles
                # At the orthosilicate M4SiO4, 1 SiO2 and 4 MO0.5
                # component moles give X_SiO2 = 1/(1+4) = 0.20.
                if silica_moles / subsystem_moles < 0.20:
                    return False
        return True
    return _effectively_binary_pair_moles(
        parent_oxides, moles, "MgO", "SiO2"
    ) is not None


def _require_mqm_candidate_scope(
    parent_oxides: Sequence[str],
    moles: np.ndarray,
    candidate: MqmCandidateBlock | None,
) -> None:
    if not _mqm_candidate_in_scope(parent_oxides, moles, candidate):
        assert candidate is not None
        raise ImccMQMCandidateOutOfScopeError(
            candidate.parent_oxide_names or candidate.free_pool
        )


# Sub-basis x(CaO) = n_CaO / (n_CaO + n_SiO2):
#   moderate: 0.42 <= x(CaO) < 0.56
#   strong:   0.56 <= x(CaO) <= 0.70
# Temperature is inclusive on [1873, 1933] K. Below 1873 K, above 1933 K,
# and at the unvalidated 1973 K map, the notice is absent. A miss on any
# gate emits nothing. The notice does not alter activities.
_CAO_SIO2_XCAO_MODERATE_MIN = 0.42
_CAO_SIO2_XCAO_STRONG_MIN = 0.56
_CAO_SIO2_XCAO_MAX = 0.70
_CAO_SIO2_T_MIN_K = 1873.0
_CAO_SIO2_T_MAX_K = 1933.0
# Scored on the D066 v5 identity only. A different
# model_id or binding_digest does not inherit these residuals.
_CAO_SIO2_NOTICE_CODE = "cao-sio2-activity-bias"
_CAO_SIO2_UNSCORED_CODE = "cao-sio2-activity-bias-unscored"
_CAO_SIO2_MODERATE_NOTICE = (
    f"{_CAO_SIO2_NOTICE_CODE}: moderate — effectively binary CaO–SiO2 melt "
    "with x(CaO) in [0.42, 0.56) on the CaO–SiO2 sub-basis at 1873–1933 K; "
    "Kume 2000 and Omori–Sanbongi 1961 show low a(SiO2); this pack raises "
    "predicted log10(a(SiO2)) by 0.045–0.410 dex over x(CaO)=[0.42, 0.56)"
)
_CAO_SIO2_STRONG_NOTICE = (
    f"{_CAO_SIO2_NOTICE_CODE}: strong — effectively binary CaO–SiO2 melt "
    "with x(CaO) in [0.56, 0.70] on the CaO–SiO2 sub-basis at 1873–1933 K, "
    "near Ca2SiO4; no Ca3SiO5 associate. Stolyarova 1991 Table IIb's "
    "0.6–1.0 dex low scale conflicts with Table Ib. That comparison's prior "
    "default residuals are not carried as v5 scores; this pack shifts predicted "
    "log10(a(SiO2)) non-monotonically by 0.076–0.479 dex, peaking near "
    "x(CaO)=0.614"
)


# Shornikov et al. (2020), Table 3 reports the KEMS pressures; Table 5 gives
# pure-liquid-standard activities, a(CaO) from Eq. 23 and a(TiO2) from Eq. 22,
# independently checked against Eqs. 17–18. Using that preferred pair for all
# ten 2278 K points, the D066 v5 residuals
# log10(predicted/measured) span −0.790 to +0.499 dex for CaO and −1.543 to
# −0.009 dex for TiO2. Between x(TiO2)=0.3791 and 0.4666, CaO is high by
# +0.235 to +0.499 dex and TiO2 is low by 1.348 to 1.543 dex. Table 2's
# x(TiO2)=0.5 comparators establish the 2100–2315 K evidence window. A
# two-associate refit was tried and not adopted pending independent data.
_CAO_TIO2_XTIO2_MIN = 0.379
_CAO_TIO2_XTIO2_MAX = 0.693
_CAO_TIO2_T_MIN_K = 2100.0
_CAO_TIO2_T_MAX_K = 2315.0
_CAO_TIO2_NOTICE_CODE = "cao-tio2-activity-bias"
_CAO_TIO2_UNSCORED_CODE = "cao-tio2-activity-bias-unscored"
_CAO_TIO2_NOTICE = (
    f"{_CAO_TIO2_NOTICE_CODE}: effectively binary CaO–TiO2 melt with "
    "x(TiO2) in [0.379, 0.693] on the CaO–TiO2 sub-basis at 2100–2315 K; "
    "Shornikov et al. (2020, Tables 3 and 5; KEMS, 2278 K) pure-liquid-"
    "standard activities (a(CaO), Eq. 23; a(TiO2), Eq. 22) give D066 v5 "
    "log10(predicted/measured) "
    "residuals across ten points of −0.790 to +0.499 dex for a(CaO) and "
    "−1.543 to −0.009 dex for a(TiO2). On x(TiO2)=0.3791–0.4666, a(CaO) "
    "is high by +0.235 to +0.499 dex and a(TiO2) is low by 1.348 to "
    "1.543 dex. A two-associate refit was tried and not adopted pending "
    "independent data."
)

_SILICATE_PRODUCT_ROWS = (
    ("diopside", {"CaO": 1, "MgO": 1, "SiO2": 2}, 1668.0, "−0.53"),
    ("akermanite", {"CaO": 2, "MgO": 1, "SiO2": 2}, 1727.0, "+0.11"),
    ("gehlenite", {"CaO": 2, "Al2O3": 1, "SiO2": 1}, 1823.0, "−0.51"),
    ("anorthite", {"CaO": 1, "Al2O3": 1, "SiO2": 2}, 1826.0, "+0.044"),
    ("wollastonite", {"CaO": 1, "SiO2": 1}, 1817.0, "+0.0028"),
)


def _silicate_vapour_product_notice(
    parent_oxides: Sequence[str],
    moles: np.ndarray,
    temperature_K: float,
    model_id: str,
    binding_digest: str,
) -> str | None:
    if not 1618.0 <= float(temperature_K) <= 1876.0:
        return None
    total = float(moles.sum())
    if total <= 0:
        return None
    for phase, formula, melting_K, miss in _SILICATE_PRODUCT_ROWS:
        if abs(float(temperature_K) - melting_K) > 50.0:
            continue
        indices = {
            name: parent_oxides.index(name)
            for name in formula
            if name in parent_oxides
        }
        if len(indices) != len(formula):
            continue
        formula_sum = sum(formula.values())
        basis_total = sum(float(moles[indices[name]]) for name in formula)
        if basis_total <= 0.0 or basis_total / total < 0.98:
            continue
        distance = sum(
            abs(float(moles[indices[name]]) / basis_total - amount / formula_sum)
            for name, amount in formula.items()
        )
        if distance > 0.02 + 1e-12 or any(
            float(moles[i]) / total >= 0.01
            for i, name in enumerate(parent_oxides)
            if name not in formula
        ):
            continue
        if _melt_notice_score(
            "silicate-vapour-product-low-near-liquidus",
            (model_id, binding_digest),
        ) == "unscored":
            return (
                "silicate-vapour-product-low-near-liquidus-unscored: crystal–melt "
                "closure evidence is unscored for this pack"
            )
        melting_description = (
            f"nominal {melting_K:g} K incongruent-melting onset, diagnostic "
            "rather than congruent coexistence"
            if phase == "diopside"
            else f"nominal melting point {melting_K:g} K"
        )
        signed_miss = float(miss.replace("−", "-"))
        direction = "low" if signed_miss < 0.0 else "high"
        return (
            f"silicate-vapour-product-low-near-liquidus: {phase} SI at its "
            f"{melting_description} is {miss} using crystal data extended to "
            f"that temperature; the combined vapour product over the melt is "
            f"{direction} by {abs(signed_miss):g} log10 units, with the split between "
            "melt activities and liquid standards unresolved"
        )
    return None


def _cao_sio2_unscored_notice(model_id: str) -> str:
    measured_model_id, measured_binding_digest = _SCORED_D066_V5_IDENTITY
    return (
        f"{_CAO_SIO2_UNSCORED_CODE}: the CaO–SiO2 silica-activity bias was "
        f"measured on {measured_model_id} "
        f"(binding digest {measured_binding_digest}) and has not "
        f"been re-scored for this {model_id} pack"
    )


def _cao_sio2_activity_bias_notice(
    parent_oxides: Sequence[str],
    moles: np.ndarray,
    temperature_K: float,
    model_id: str,
    binding_digest: str,
) -> str | None:
    """Return the binary CaO–SiO2 activity-bias notice, or None."""
    temperature_K = float(temperature_K)
    if temperature_K < _CAO_SIO2_T_MIN_K or temperature_K > _CAO_SIO2_T_MAX_K:
        return None
    pair = _effectively_binary_pair_moles(
        parent_oxides, moles, "CaO", "SiO2"
    )
    if pair is None:
        return None
    cao, silica, binary = pair
    x_cao = cao / binary
    if x_cao < _CAO_SIO2_XCAO_MODERATE_MIN or x_cao > _CAO_SIO2_XCAO_MAX:
        return None
    score = _melt_notice_score(
        "cao-sio2-activity-bias", (model_id, binding_digest)
    )
    if score == "unscored":
        return _coded_melt_notice(
            "cao-sio2-activity-bias", score, _cao_sio2_unscored_notice(model_id)
        )
    if x_cao < _CAO_SIO2_XCAO_STRONG_MIN:
        return _coded_melt_notice(
            "cao-sio2-activity-bias", score, _CAO_SIO2_MODERATE_NOTICE
        )
    return _coded_melt_notice(
        "cao-sio2-activity-bias", score, _CAO_SIO2_STRONG_NOTICE
    )


def _cao_tio2_unscored_notice(model_id: str) -> str:
    measured_model_id, measured_binding_digest = _SCORED_D066_V5_IDENTITY
    return (
        f"{_CAO_TIO2_UNSCORED_CODE}: the CaO–TiO2 activity-bias evidence was "
        f"measured on {measured_model_id} "
        f"(binding digest {measured_binding_digest}) and has not "
        f"been re-scored for this {model_id} pack"
    )


def _cao_tio2_activity_bias_notice(
    parent_oxides: Sequence[str],
    moles: np.ndarray,
    temperature_K: float,
    model_id: str,
    binding_digest: str,
) -> str | None:
    """Return the effectively binary CaO–TiO2 activity-bias notice, or None."""
    temperature_K = float(temperature_K)
    if temperature_K < _CAO_TIO2_T_MIN_K or temperature_K > _CAO_TIO2_T_MAX_K:
        return None
    pair = _effectively_binary_pair_moles(
        parent_oxides, moles, "CaO", "TiO2"
    )
    if pair is None:
        return None
    cao, tio2, binary = pair
    x_tio2 = tio2 / binary
    if x_tio2 < _CAO_TIO2_XTIO2_MIN or x_tio2 > _CAO_TIO2_XTIO2_MAX:
        return None
    score = _melt_notice_score(
        _CAO_TIO2_NOTICE_CODE, (model_id, binding_digest)
    )
    if score == "unscored":
        return _coded_melt_notice(
            _CAO_TIO2_NOTICE_CODE,
            score,
            _cao_tio2_unscored_notice(model_id),
        )
    return _coded_melt_notice(
        _CAO_TIO2_NOTICE_CODE, score, _CAO_TIO2_NOTICE
    )


# Multicomponent activity-pattern notice. Corrected Kume 2000 residuals vary
# with NBO/T in CMAS compositions; this distinct evidence does not extend the
# effectively binary CaO–SiO2 notice above. The measured wording is pinned to
# the scored D066 v5 identity, and other identities receive no inherited score.
_MULTICOMPONENT_ACTIVITY_PATTERN_MIN_MOLE_FRACTION = 0.01
_MULTICOMPONENT_ACTIVITY_PATTERN_T_MIN_K = 1700.0
_MULTICOMPONENT_ACTIVITY_PATTERN_T_MAX_K = 3000.0
_MULTICOMPONENT_ACTIVITY_PATTERN_NOTICE = (
    "multicomponent-activity-pattern: on D066 v5, Kume et al. (2000) "
    "synthetic CAS/CMS/CMAS slags, after solid-to-liquid standard conversion, "
    "were measured at 1823–1873 K. SiO2 residuals "
    "(log10(predicted/measured)) decrease with NBO/T in CAS (Table 2: slope "
    "−0.238 dex/NBO/T, n=47) and CMS (Table 3: slope −0.362 dex/NBO/T, "
    "n=27), not in the four-oxide CMAS family that triggers this notice "
    "(Table 4 has no SiO2 rows). Across CAS+CMS+CMAS, RMSEs are 0.47 dex "
    "(SiO2, n=72), 0.59 (CaO, n=87), and 0.50 (MgO, n=43); four-oxide CMAS "
    "RMSEs are 0.81 dex (CaO, n=15) and 0.57 (MgO, n=15). CaO and MgO "
    "residuals become more positive with NBO/T. Al-bearing association, "
    "temperature, and source method are confounded; no cause is established. "
    "Effectively binary CaO–SiO2 Kume slopes are near zero. A regression of "
    "binary CaO–SiO2 KEMS activities from Stolyarova et al. (1991, 1933 K) "
    "gives a CaO slope of about +0.2 to +0.3 dex/NBO/T; their silica table "
    "conflicts with the paper's own closure, and this binary result does not "
    "establish the multicomponent pattern."
)
_MULTICOMPONENT_ACTIVITY_PATTERN_UNSCORED_NOTICE = (
    "multicomponent-activity-pattern-unscored: Kume 2000 multicomponent "
    "activity-pattern evidence was measured on D066 v5; "
    "this pack has not been scored."
)


def _multicomponent_activity_pattern_notice(
    parent_oxides: Sequence[str],
    moles: np.ndarray,
    temperature_K: float,
    model_id: str,
    binding_digest: str,
) -> str | None:
    """Return the identity-scoped CMAS activity-pattern notice, if applicable."""
    temperature_K = float(temperature_K)
    if not (
        _MULTICOMPONENT_ACTIVITY_PATTERN_T_MIN_K
        <= temperature_K
        <= _MULTICOMPONENT_ACTIVITY_PATTERN_T_MAX_K
    ):
        return None
    try:
        indices = tuple(
            parent_oxides.index(name)
            for name in ("SiO2", "CaO", "MgO", "Al2O3")
        )
    except ValueError:
        return None
    total = float(moles.sum())
    if total <= 0.0:
        return None
    if any(
        float(moles[index]) / total
        <= _MULTICOMPONENT_ACTIVITY_PATTERN_MIN_MOLE_FRACTION
        for index in indices
    ):
        return None
    score = _melt_notice_score(
        "multicomponent-activity-pattern", (model_id, binding_digest)
    )
    message = (
        _MULTICOMPONENT_ACTIVITY_PATTERN_NOTICE
        if score == "scored"
        else _MULTICOMPONENT_ACTIVITY_PATTERN_UNSCORED_NOTICE
    )
    return _coded_melt_notice("multicomponent-activity-pattern", score, message)


# Family rules use normalized parent-oxide mole fractions; every parent above
# x=0.01 participates in family identity. Separate trace inputs are omitted,
# but MnO joined to the parent vector counts. At x(SiO2)<0.40, CMAS has 35
# direct-activity rows / RMSE 0.860 dex inside versus 62 / 0.545 outside;
# matched-peer values are 35 / 0.533 inside versus 52 / 0.578 outside. Binary
# MgO-SiO2 has 10 / 0.959 inside versus 62 / 0.295 outside; matched-peer
# values are 10 / 0.734 versus 62 / 0.851. In a pure binary,
# x(MgO)+x(SiO2)=1, hence x(SiO2)<0.40 iff MgO/SiO2>1.5. The gate allows
# other oxides at or below 0.01, so the ratio is descriptive, not a trigger,
# outside the pure binary.
# CMAS+TiO2 has no scored direct-activity rows and receives a coverage notice.
_MELT_COMPOSITION_ENVELOPE_MIN_MOLE_FRACTION = 0.01
_MELT_COMPOSITION_ENVELOPE_SILICA_MAX = 0.40
_MELT_COMPOSITION_ENVELOPE_CMAS_OXIDES = frozenset(
    {"CaO", "MgO", "Al2O3", "SiO2"}
)


def _melt_composition_envelope_notice(
    parent_oxides: Sequence[str],
    parent_mole_fractions: np.ndarray,
    temperature_K: float,
    model_id: str,
    binding_digest: str,
) -> str | None:
    """Return a family-scoped low-silica or unscored-coverage notice."""
    temperature_K = float(temperature_K)
    fractions = {
        name: float(parent_mole_fractions[index])
        for index, name in enumerate(parent_oxides)
    }
    active_oxides = frozenset(
        name
        for name, fraction in fractions.items()
        if fraction > _MELT_COMPOSITION_ENVELOPE_MIN_MOLE_FRACTION
    )
    silica = fractions.get("SiO2", 0.0)
    cmas_oxides = _MELT_COMPOSITION_ENVELOPE_CMAS_OXIDES

    if (
        active_oxides == cmas_oxides
        and silica < _MELT_COMPOSITION_ENVELOPE_SILICA_MAX
        and 1700.0 <= temperature_K <= 1873.0
    ):
        rule = "silica-poor-cmas"
    elif (
        active_oxides == frozenset({"MgO", "SiO2"})
        and silica < _MELT_COMPOSITION_ENVELOPE_SILICA_MAX
        and 1873.0 <= temperature_K <= 1973.0
    ):
        rule = "silica-poor-mgo-silicate"
    elif active_oxides == cmas_oxides | {"TiO2"}:
        rule = "unscored-cmas-tio2"
    else:
        return None

    score = (
        "unscored"
        if rule == "unscored-cmas-tio2"
        else _melt_notice_score(
            "melt-composition-envelope", (model_id, binding_digest)
        )
    )
    descriptors = {
        "rule": rule,
        "x_SiO2": silica,
        "x_CaO": fractions.get("CaO", 0.0),
        "x_MgO": fractions.get("MgO", 0.0),
        "x_Al2O3": fractions.get("Al2O3", 0.0),
        "x_TiO2": fractions.get("TiO2", 0.0),
        "temperature_K": temperature_K,
        "score": score,
    }
    descriptor_text = (
        f"x(SiO2)={silica:.6g}, x(CaO)={descriptors['x_CaO']:.6g}, "
        f"x(MgO)={descriptors['x_MgO']:.6g}, "
        f"x(Al2O3)={descriptors['x_Al2O3']:.6g}, "
        f"x(TiO2)={descriptors['x_TiO2']:.6g}, T={temperature_K:.6g} K"
    )
    if rule == "silica-poor-cmas" and score == "scored":
        rationale = (
            "Direct-activity RMSE was 0.860 dex over 35 rows inside and "
            "0.545 dex over 62 rows outside; matched-peer RMSE was 0.533 "
            "dex over 35 inside and 0.578 dex over 52 outside."
        )
    elif rule == "silica-poor-mgo-silicate" and score == "scored":
        ratio = descriptors["x_MgO"] / silica
        descriptors["MgO_to_SiO2"] = ratio
        descriptor_text += f", MgO/SiO2={ratio:.6g}"
        rationale = (
            "Lower-confidence candidate with few rows: direct-activity RMSE "
            "was 0.959 dex over 10 rows inside and 0.295 dex over 62 rows "
            "outside; matched-peer RMSE was 0.734 dex over 10 inside and "
            "0.851 dex over 62 outside, so peer errors remain substantial "
            "on both sides."
        )
    elif rule == "silica-poor-cmas":
        rationale = (
            "Low-silica CMAS activity evidence was measured on D066 v4; "
            "this pack has not been scored."
        )
    elif rule == "silica-poor-mgo-silicate":
        ratio = descriptors["x_MgO"] / silica
        descriptors["MgO_to_SiO2"] = ratio
        descriptor_text += f", MgO/SiO2={ratio:.6g}"
        rationale = (
            "Lower-confidence candidate: binary activity evidence was "
            "measured on D066 v4; this pack has not been scored."
        )
    else:
        rationale = (
            "Coverage only: this family has no scored direct-activity "
            "evidence."
        )
    if score == "scored":
        message = (
            f"melt-composition-envelope: {rule} (scored); "
            f"{descriptor_text}. {rationale}"
        )
    else:
        message = (
            f"melt-composition-envelope-unscored: {rule}; "
            f"{descriptor_text}. {rationale}"
        )
    return _coded_melt_notice(
        "melt-composition-envelope", score, message, metadata=descriptors
    )


class ImccMalformedDatapackError(ImccRefusal):
    """Raised when a datapack JSON file is malformed or schema-invalid."""

    code = "imcc_malformed_datapack"


def _validate_band_schema_rows(
    data: Mapping[str, Any], *, row_label: str = "published core row"
) -> None:
    allowed_basis = {
        "source_uncertainty", "measured_construction", "independent_measurement",
        "fit_only", "none",
    }
    required = {"fit_residual", "accuracy_band", "band_basis", "independent_check"}
    rows = data.get("rows")
    if not isinstance(rows, list):
        raise ImccMalformedDatapackError("datapack rows must be a list")
    labeled_rows = [(f"{row_label} {index}", row) for index, row in enumerate(rows)]
    for label, row in labeled_rows:
        if not isinstance(row, dict):
            raise ImccMalformedDatapackError(f"{label} must be an object")
        legacy = {
            "band_kj_mol", "band_method", "uncertainty_band",
            "max_residual_J_per_mol", "max_residual_J_per_mol_by_interval",
            "max_residual_log10_K", "additional_uncertainty_bands",
            "max_abs_heldout_log10K_residual",
        } & row.keys()
        if legacy:
            raise ImccMalformedDatapackError(f"{label} contains legacy fields {sorted(legacy)}")
        if required - row.keys():
            raise ImccMalformedDatapackError(f"{label} is missing fields {sorted(required - row.keys())}")
        if row["accuracy_band"] is not None:
            raise ImccMalformedDatapackError(f"{label} complex rows must have accuracy_band null")
        basis = row["band_basis"]
        if not isinstance(basis, dict) or basis.get("kind") not in allowed_basis or not basis.get("explanation"):
            raise ImccMalformedDatapackError(f"{label} has an invalid band_basis")
        if basis["kind"] != "none":
            raise ImccMalformedDatapackError(f"{label} complex rows require band_basis none")
        check = row["independent_check"]
        check_fields = {
            "status", "equilibrium", "primary_source", "conditions", "measured_value",
            "predicted_value", "miss", "miss_to_band_ratio", "reason",
        }
        if not isinstance(check, dict) or check_fields - check.keys():
            raise ImccMalformedDatapackError(f"{label} has an incomplete independent_check")
        if check.get("status") not in {"not_found", "not_applicable", "lead", "tested"}:
            raise ImccMalformedDatapackError(f"{label} has an invalid independent_check status")

    extension = data.get("sp_extension")
    extension_rows = extension.get("rows") if isinstance(extension, dict) else None
    if isinstance(extension_rows, list):
        for index, row in enumerate(extension_rows):
            if isinstance(row, dict):
                legacy = {
                    "band_kj_mol", "band_method", "uncertainty_band",
                    "max_residual_J_per_mol", "max_residual_J_per_mol_by_interval",
                    "max_residual_log10_K", "additional_uncertainty_bands",
                    "max_abs_heldout_log10K_residual",
                } & row.keys()
                if legacy:
                    raise ImccMalformedDatapackError(
                        f"sp_extension row {index} contains legacy fields {sorted(legacy)}"
                    )


class ImccUnprovenDatapackError(ImccRefusal):
    """Raised when adapter evaluation receives an unlabelled raw datapack."""

    code = "imcc_unproven_datapack"


class ImccCompositionOutsideValidatedEnvelopeError(ImccRefusal):
    """Raised when the melt lies outside the validated Tier-A envelope."""

    code = "imcc_composition_outside_validated_envelope"


class ImccSPComponentRequiresExtensionError(ImccComponentOutsideDomainError):
    """Raised when S/P input lacks the EXT model plus explicit enable flag."""

    code = "imcc_sp_extension_required"


class ImccTraceLimitExceededError(ImccComponentOutsideDomainError):
    """Compatibility-only exception; finite registered trace loads never raise it.

    The type, attributes, and refusal code remain available for callers that
    imported them before trace loads changed to flagged estimates.
    """

    code = "imcc_trace_limit_exceeded"

    def __init__(
        self,
        fractions: Mapping[str, float],
        full_component_exempt: Sequence[str],
    ) -> None:
        self._components = tuple(sorted(fractions))
        self._fractions = MappingProxyType({
            name: fractions[name] for name in self._components
        })
        self._per_component_limit = _TRACE_COMPONENT_MAX_MOLE_FRACTION
        self._total_limit = _TRACE_COMPONENT_MAX_TOTAL_MOLE_FRACTION
        self._full_component_exempt = tuple(sorted(full_component_exempt))
        message = (
            "component(s) outside IMCC-SF04 domain: "
            f"{list(self._components)}; fractions={dict(self._fractions)}; "
            f"limits={{per_component: {self._per_component_limit:g}, "
            f"total: {self._total_limit:g}}}; "
            f"full_component_exempt={list(self._full_component_exempt)}"
        )
        super().__init__(message)

    @property
    def components(self) -> tuple[str, ...]:
        return self._components

    @property
    def fractions(self) -> Mapping[str, float]:
        return self._fractions

    @property
    def per_component_limit(self) -> float:
        return self._per_component_limit

    @property
    def total_limit(self) -> float:
        return self._total_limit

    @property
    def full_component_exempt(self) -> tuple[str, ...]:
        return self._full_component_exempt


@dataclass(frozen=True)
class ExcessGibbsTerm:
    """One disclosed analytical-parent interaction from a candidate pack."""

    basis: str
    components: tuple[str, str]
    W_H_J_mol: float
    W_S_J_mol_K: float
    provenance: str | Mapping[str, Any]
    calibration_role: str
    valid_composition: Mapping[str, tuple[float, float]]
    T_range_K: tuple[float, float]
    fit_status: str

    def W_J_mol(self, temperature_K: float) -> float:
        return self.W_H_J_mol - temperature_K * self.W_S_J_mol_K

    @property
    def active(self) -> bool:
        return self.W_H_J_mol != 0.0 or self.W_S_J_mol_K != 0.0


_MQM_CANDIDATE_CITATION = (
    "Wu, P., Eriksson, G., Pelton, A.D. & Blander, M. (1993), "
    "ISIJ International 33, 26–35, DOI 10.2355/isijinternational.33.26; "
    "Eqs. (7)–(8), p. 30."
)


def _parse_mqm_candidate_v1(section: Any) -> MqmCandidateBlock:
    expected_keys = {
        "model", "free_pool", "coordination_numbers", "omega_J_mol",
        "eta_J_mol_K", "T_range_K", "replaced_reactions",
        "standard_state_conversion", "citation",
    }
    if not isinstance(section, dict) or set(section) != expected_keys:
        raise ImccMalformedDatapackError(
            "mqm_candidate must declare the fixed Wu 1993 parameter block"
        )
    expected = {
        "model": "wu-1993-pair-approximation",
        "free_pool": ["MgO", "SiO2"],
        "coordination_numbers": {"MgO": 1.37744375, "SiO2": 2.7548875},
        "omega_J_mol": {
            "constant": -86090.0, "Y_Si": -48974.0, "Y_Si^7": 328109.0,
        },
        "eta_J_mol_K": {"Y_Si": -37.656, "Y_Si^7": 125.52},
        "T_range_K": [1200.0, 3000.0],
        "replaced_reactions": ["Mg2SiO4", "MgSiO3"],
        "standard_state_conversion": (
            "none in the embedded Gibbs function; Wu-to-OpenIMCC conversion "
            "is applied only by evaluate_mgo_sio2_mqm"
        ),
        "citation": _MQM_CANDIDATE_CITATION,
    }
    if section != expected:
        raise ImccMalformedDatapackError(
            "mqm_candidate parameters or provenance do not match Wu 1993"
        )
    return MqmCandidateBlock(
        free_pool=("MgO", "SiO2"),
        coordination_numbers=(1.37744375, 2.7548875),
        omega_coefficients_J_mol=(-86090.0, -48974.0, 328109.0),
        eta_coefficients_J_mol_K=(-37.656, 125.52),
        T_range_K=(1200.0, 3000.0),
        source_citation=_MQM_CANDIDATE_CITATION,
        replaced_reactions=("Mg2SiO4", "MgSiO3"),
    )


def _pair_parameter_from_record(
    record: Mapping[str, Any],
) -> MqmCandidatePairParameter:
    return MqmCandidatePairParameter(
        first_oxide=record["pair"][0],
        second_oxide=record["pair"][1],
        expansion=record["expansion"],
        expansion_oxide=record["expansion_oxide"],
        omega_coefficients_J_mol=tuple(sorted(
            (int(power), float(value))
            for power, value in record["omega_J_mol"].items()
        )),
        eta_coefficients_J_mol_K=tuple(sorted(
            (int(power), float(value))
            for power, value in record["eta_J_mol_K"].items()
        )),
    )


_MQM_CANDIDATE_V2_CITATION = (
    "Wu, P., Eriksson, G., Pelton, A.D. & Blander, M. (1993), "
    "ISIJ International 33, 26–35, DOI 10.2355/isijinternational.33.26; "
    "Wu, P. (1992), Multicomponent Oxide Thermodynamics, PhD thesis."
)


def _parse_mqm_candidate_v2(section: Any) -> MqmCandidateBlock:
    expected_pairs = [
        {
            "pair": ["CaO", "SiO2"],
            "expansion": "Y_component",
            "expansion_oxide": "SiO2",
            "omega_J_mol": {
                "0": -158218.0, "1": -37932.0,
                "5": -90148.0, "7": 439893.0,
            },
            "eta_J_mol_K": {"0": -19.456, "7": 133.888},
        },
        {
            "pair": ["FeO", "SiO2"],
            "expansion": "Y_component",
            "expansion_oxide": "SiO2",
            "omega_J_mol": {
                "0": -17697.0, "1": -38528.0,
                "5": 842570.0, "6": -1549201.0, "7": 962015.0,
            },
            "eta_J_mol_K": {"0": -16.736, "7": 62.76},
        },
        {
            "pair": ["CaO", "MgO"],
            "expansion": "pair_fraction",
            "expansion_oxide": "CaO",
            "omega_J_mol": {"0": 45329.0, "1": -30583.0},
            "eta_J_mol_K": {},
        },
        {
            "pair": ["CaO", "FeO"],
            "expansion": "pair_fraction",
            "expansion_oxide": "FeO",
            "omega_J_mol": {"0": -82362.0, "7": -40052.0},
            "eta_J_mol_K": {"0": -20.92},
        },
        {
            "pair": ["FeO", "MgO"],
            "expansion": "constant",
            "expansion_oxide": None,
            "omega_J_mol": {"0": 3347.0},
            "eta_J_mol_K": {},
        },
    ]
    expected_provenance = [
        {
            "pair": "MgO–SiO2",
            "source": "Wu 1992 thesis",
            "locator": "printed p. 114, PDF p. 148, Eqs. 2-3-5/6",
            "expansion_variable": "Y_SiO2",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange",
            "cross_check": "byte-identical to the existing Wu 1993 ISIJ Eqs. 7–8 set",
        },
        {
            "pair": "CaO–SiO2",
            "source": "Wu 1992 thesis",
            "locator": "printed p. 118, PDF p. 152, Eqs. 2-3-7/8",
            "expansion_variable": "Y_SiO2",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange",
            "cross_check": "Hudon, Jung & Baker 2004 JGR 109 B03207, Eq. 14 at P=0",
        },
        {
            "pair": "FeO–SiO2",
            "source": "Wu 1992 thesis",
            "locator": "printed p. 122, PDF p. 156, Eqs. 2-3-9/10",
            "expansion_variable": "Y_SiO2; total Fe as FeO at Fe saturation",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange",
            "cross_check": "Wu et al. 1993 ISIJ 33, pp. 30–31, Eqs. 9–10",
        },
        {
            "pair": "CaO–MgO",
            "source": "Wu 1992 thesis",
            "locator": "printed p. 181, PDF p. 215, Eq. 2-3-48",
            "expansion_variable": "Y_CaO/(Y_CaO+Y_MgO)",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange; eta=0",
            "cross_check": "Wu 1993 JACerS set, also reprinted by Hudon 2004 and Konar 2018",
        },
        {
            "pair": "CaO–FeO",
            "source": "Wu 1992 thesis",
            "locator": "printed p. 173, PDF p. 207, Eqs. 2-3-40/41",
            "expansion_variable": "Y_FeO/(Y_CaO+Y_FeO)",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange",
            "cross_check": "direct page-image transcription",
        },
        {
            "pair": "FeO–MgO",
            "source": "Wu 1992 thesis",
            "locator": "printed p. 183, PDF p. 217, Eq. 2-3-50",
            "expansion_variable": "constant",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange; eta=0",
            "cross_check": "three Wu-group sources print 3347 J/mol and eta=0",
        },
    ]
    expected_keys = {
        "model", "free_pool", "coordination_numbers", "omega_J_mol",
        "eta_J_mol_K", "binary_parameters", "interpolation",
        "T_range_K", "replaced_reactions", "standard_state_conversion",
        "citation", "parameter_provenance", "model_basis_provenance",
        "model_basis", "ternary_limit",
    }
    expected_fixed = {
        "model": "wu-1993-pair-approximation-toop",
        "free_pool": ["CaO", "MgO", "FeO", "SiO2"],
        "coordination_numbers": {
            "CaO": 1.37744375, "MgO": 1.37744375,
            "FeO": 1.37744375, "SiO2": 2.7548875,
        },
        # Preserve the existing MgO–SiO2 coefficient record exactly.
        "omega_J_mol": {
            "constant": -86090.0, "Y_Si": -48974.0, "Y_Si^7": 328109.0,
        },
        "eta_J_mol_K": {"Y_Si": -37.656, "Y_Si^7": 125.52},
        "binary_parameters": expected_pairs,
        "interpolation": (
            "Wu 1992 thesis, printed p. 291, PDF p. 325, Eq. 4-1-8a: "
            "SiO2 is the asymmetric component; "
            "silica-basic pairs use full-pool Y_SiO2 and basic-basic pairs "
            "use the pair-normalized equivalent fraction of the named oxide."
        ),
        "T_range_K": [1200.0, 3000.0],
        "replaced_reactions": [
            "Mg2SiO4", "MgSiO3", "CaSiO3", "Ca2SiO4", "Fe2SiO4",
        ],
        "standard_state_conversion": (
            "none in the embedded Gibbs function; parent standards remain "
            "the loaded D066 v4 liquid references"
        ),
        "citation": _MQM_CANDIDATE_V2_CITATION,
        "parameter_provenance": expected_provenance,
        "model_basis_provenance": {
            "source": "Wu 1992 thesis",
            "locator": "printed p. 59, PDF p. 93, model-basis parameters",
            "expansion_variable": (
                "none; coordination numbers are dimensionless"
            ),
            "cross_check": "Pelton–Blander 1986 variant with z=2",
        },
        "model_basis": (
            "Pelton–Blander 1986 variant, z=2, b_SiO2=1.3774, "
            "b_MO=0.6887; stored z_SiO2=2.7548875 and z_MO=1.37744375; "
            "Wu 1992 thesis printed p. 59, PDF p. 93"
        ),
        "ternary_limit": (
            "No ternary coefficients are added. Wu 1992 Table 4-7 reports "
            "CaO-MgO-SiO2 ternary terms about zero and marks "
            "CaO–FeO–SiO2 as optimized, but its compatible ternary "
            "coefficients are not available in the published source set; "
            "those compositions are binary-derived Toop predictions, not "
            "the optimized CaO–FeO–SiO2 assessment."
        ),
    }
    if (
        not isinstance(section, dict)
        or set(section) != expected_keys
        or any(section.get(key) != value for key, value in expected_fixed.items())
    ):
        raise ImccMalformedDatapackError(
            "mqm_candidate parameters or provenance do not match the Wu 1993 Toop block"
        )

    pair_parameters = [
        MqmCandidatePairParameter(
            first_oxide="MgO",
            second_oxide="SiO2",
            expansion="Y_component",
            expansion_oxide="SiO2",
            omega_coefficients_J_mol=((0, -86090.0), (1, -48974.0), (7, 328109.0)),
            eta_coefficients_J_mol_K=((1, -37.656), (7, 125.52)),
        )
    ]
    for record in expected_pairs:
        pair_parameters.append(_pair_parameter_from_record(record))
    return MqmCandidateBlock(
        free_pool=("CaO", "MgO", "FeO", "SiO2"),
        coordination_numbers=(1.37744375, 1.37744375, 1.37744375, 2.7548875),
        omega_coefficients_J_mol=(-86090.0, -48974.0, 328109.0),
        eta_coefficients_J_mol_K=(-37.656, 125.52),
        T_range_K=(1200.0, 3000.0),
        source_citation=_MQM_CANDIDATE_V2_CITATION,
        replaced_reactions=(
            "Mg2SiO4", "MgSiO3", "CaSiO3", "Ca2SiO4", "Fe2SiO4",
        ),
        pair_parameters=tuple(pair_parameters),
    )


_MQM_CANDIDATE_V3_CITATION = (
    "Eriksson, G. & Pelton, A.D. (1993), Metallurgical Transactions B 24B, "
    "807–816, DOI 10.1007/BF02657849; Eriksson, G., Wu, P. & Pelton, A.D. "
    "(1993), CALPHAD 17(2), 189–205."
)


def _parse_mqm_candidate_v3(section: Any) -> MqmCandidateBlock:
    expected_new_pairs = [
        {
            "pair": ["CaO", "AlO1.5"],
            "expansion": "pair_fraction",
            "expansion_oxide": "AlO1.5",
            "omega_J_mol": {"0": -121164.0, "4": -353674.0},
            "eta_J_mol_K": {"0": -27.196, "4": -115.06},
        },
        {
            "pair": ["AlO1.5", "SiO2"],
            "expansion": "Y_component",
            "expansion_oxide": "SiO2",
            "omega_J_mol": {
                "0": 4800.0, "3": 100784.0, "5": -142068.0,
                "7": 78571.0,
            },
            "eta_J_mol_K": {},
        },
        {
            "pair": ["MgO", "AlO1.5"],
            "expansion": "pair_fraction",
            "expansion_oxide": "AlO1.5",
            "omega_J_mol": {
                "0": -79220.0, "6": 97424.0, "7": -122913.0,
            },
            "eta_J_mol_K": {"0": -19.665},
        },
        {
            "pair": ["FeO", "AlO1.5"],
            "expansion": "pair_fraction",
            "expansion_oxide": "AlO1.5",
            "omega_J_mol": {"0": -64651.0, "2": -28738.0},
            "eta_J_mol_K": {"0": -47.698},
        },
    ]
    expected_new_provenance = [
        {
            "pair": "CaO–AlO1.5",
            "source": "Eriksson & Pelton (1993)",
            "locator": "printed p. 810, Eqs. (14)–(15)",
            "expansion_variable": "Y_AlO1.5",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange",
        },
        {
            "pair": "AlO1.5–SiO2",
            "source": "Eriksson & Pelton (1993)",
            "locator": "printed p. 811, Eq. (16)",
            "expansion_variable": "Y_SiO2",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange; eta=0",
        },
        {
            "pair": "MgO–AlO1.5",
            "source": "Eriksson, Wu & Pelton (1993)",
            "locator": "printed p. 194, Eqs. (11)–(12)",
            "expansion_variable": "Y_AlO1.5",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange",
        },
        {
            "pair": "FeO–AlO1.5",
            "source": "Eriksson, Wu & Pelton (1993)",
            "locator": "printed p. 197, Eqs. (20)–(21)",
            "expansion_variable": "Y_AlO1.5",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange",
        },
    ]
    expected_ternaries = [
        {
            "pair": ["CaO", "SiO2"],
            "omega_correction_J_mol": -88144.0,
            "ratio_numerator_oxide": "AlO1.5",
            "ratio_denominator_oxides": ["CaO", "AlO1.5"],
            "power": 2,
        },
        {
            "pair": ["AlO1.5", "SiO2"],
            "omega_correction_J_mol": -48668.0,
            "ratio_numerator_oxide": "CaO",
            "ratio_denominator_oxides": ["CaO", "AlO1.5"],
            "power": 1,
        },
    ]
    expected_ternary_provenance = [
        {
            "pair": "CaO–AlO1.5–SiO2",
            "source": "Eriksson & Pelton (1993)",
            "locator": "printed p. 812",
            "quantity": "omega corrections to CaO–SiO2 and AlO1.5–SiO2",
            "units": "J/mol pair exchange",
        },
    ]
    expected_inactive = [
        "Mg2SiO4", "MgSiO3", "CaSiO3", "Ca2SiO4", "Fe2SiO4",
        "MgAl2O4", "Al6Si2O13", "CaAl2O4", "CaAl4O7",
        "Ca12Al14O33", "CaAl2Si2O8", "Ca2Al2SiO7", "FeAl2O4",
        "CaAl12O19", "Mg2Al4Si5O18",
    ]
    expected_basis_provenance = {
        "source": "Eriksson & Pelton (1993)",
        "locator": "printed p. 808, model-basis parameters",
        "expansion_variable": "none; coordination numbers are dimensionless",
        "cross_check": (
            "Pelton–Blander 1986 variant with z=2; P2 b_AlO1.5=1.0331 "
            "agrees with 0.75*b_SiO2"
        ),
    }
    expected_model_basis = (
        "Pelton–Blander 1986 variant, z=2, b_SiO2=1.37744375, "
        "b_MO=0.688721875, b_AlO1.5=1.0330828125; stored z_SiO2=2.7548875, "
        "z_MO=1.37744375, z_AlO1.5=2.066165625; P1 printed p. 808, with "
        "P2 b_AlO1.5=1.0331 rounded"
    )
    expected_interpolation = (
        "Eriksson & Pelton 1993, printed p. 808: SiO2 is the asymmetric "
        "component; silica-basic pairs use full-pool Y_SiO2 and basic-basic "
        "pairs use the pair-normalized equivalent fraction of the named oxide."
    )
    expected_ternary_limit = (
        "Only the two CaO–AlO1.5–SiO2 omega corrections printed by Eriksson "
        "& Pelton 1993, p. 812, are included. Other ternaries and quaternaries "
        "are binary-derived Toop predictions. Jung, Decterov & Pelton 2004 "
        "MAS parameters use a different formalism and are not used."
    )
    expected_keys = {
        "model", "free_pool", "parent_oxide_names",
        "component_moles_per_parent_mole", "coordination_numbers",
        "omega_J_mol", "eta_J_mol_K", "binary_parameters",
        "ternary_parameters", "interpolation", "T_range_K",
        "replaced_reactions", "standard_state_conversion", "citation",
        "parameter_provenance", "model_basis_provenance", "model_basis",
        "ternary_limit",
    }
    if not isinstance(section, dict) or set(section) != expected_keys:
        raise ImccMalformedDatapackError(
            "mqm_candidate v3 must declare the fixed AlO1.5 Toop block"
        )

    # Reuse the strict v2 parser for all six existing binary records and their
    # provenance. The v3 additions are checked independently below.
    v2_projection = {
        "model": "wu-1993-pair-approximation-toop",
        "free_pool": ["CaO", "MgO", "FeO", "SiO2"],
        "coordination_numbers": {
            "CaO": 1.37744375, "MgO": 1.37744375,
            "FeO": 1.37744375, "SiO2": 2.7548875,
        },
        "omega_J_mol": section["omega_J_mol"],
        "eta_J_mol_K": section["eta_J_mol_K"],
        "binary_parameters": section["binary_parameters"][:5],
        "interpolation": (
            "Wu 1992 thesis, printed p. 291, PDF p. 325, Eq. 4-1-8a: "
            "SiO2 is the asymmetric component; silica-basic pairs use "
            "full-pool Y_SiO2 and basic-basic pairs use the pair-normalized "
            "equivalent fraction of the named oxide."
        ),
        "T_range_K": [1200.0, 3000.0],
        "replaced_reactions": [
            "Mg2SiO4", "MgSiO3", "CaSiO3", "Ca2SiO4", "Fe2SiO4",
        ],
        "standard_state_conversion": (
            "none in the embedded Gibbs function; parent standards remain "
            "the loaded D066 v4 liquid references"
        ),
        "citation": _MQM_CANDIDATE_V2_CITATION,
        "parameter_provenance": section["parameter_provenance"][:6],
        "model_basis_provenance": {
            "source": "Wu 1992 thesis",
            "locator": "printed p. 59, PDF p. 93, model-basis parameters",
            "expansion_variable": "none; coordination numbers are dimensionless",
            "cross_check": "Pelton–Blander 1986 variant with z=2",
        },
        "model_basis": (
            "Pelton–Blander 1986 variant, z=2, b_SiO2=1.3774, "
            "b_MO=0.6887; stored z_SiO2=2.7548875 and z_MO=1.37744375; "
            "Wu 1992 thesis printed p. 59, PDF p. 93"
        ),
        "ternary_limit": (
            "No ternary coefficients are added. Wu 1992 Table 4-7 reports "
            "CaO-MgO-SiO2 ternary terms about zero and marks "
            "CaO–FeO–SiO2 as optimized, but its compatible ternary "
            "coefficients are not available in the published source set; "
            "those compositions are binary-derived Toop predictions, not "
            "the optimized CaO–FeO–SiO2 assessment."
        ),
    }
    base = _parse_mqm_candidate_v2(v2_projection)
    expected_fixed = {
        "model": "pelton-blander-1986-pair-approximation-toop",
        "free_pool": ["CaO", "MgO", "FeO", "AlO1.5", "SiO2"],
        "parent_oxide_names": ["CaO", "MgO", "FeO", "Al2O3", "SiO2"],
        "component_moles_per_parent_mole": [1.0, 1.0, 1.0, 2.0, 1.0],
        "coordination_numbers": {
            "CaO": 1.37744375, "MgO": 1.37744375,
            "FeO": 1.37744375, "AlO1.5": 2.066165625,
            "SiO2": 2.7548875,
        },
        "binary_parameters": (
            v2_projection["binary_parameters"] + expected_new_pairs
        ),
        "ternary_parameters": expected_ternaries,
        "interpolation": expected_interpolation,
        "T_range_K": [1200.0, 3000.0],
        "replaced_reactions": expected_inactive,
        "standard_state_conversion": (
            "none in the embedded Gibbs function; parent standards remain "
            "the loaded D066 v4 liquid references"
        ),
        "citation": _MQM_CANDIDATE_V3_CITATION,
        "model_basis_provenance": expected_basis_provenance,
        "model_basis": expected_model_basis,
        "ternary_limit": expected_ternary_limit,
    }
    if any(section.get(key) != value for key, value in expected_fixed.items()):
        raise ImccMalformedDatapackError(
            "mqm_candidate v3 parameters or provenance do not match the "
            "published AlO1.5 Toop block"
        )
    expected_provenance = (
        v2_projection["parameter_provenance"]
        + expected_new_provenance
        + expected_ternary_provenance
    )
    if section["parameter_provenance"] != expected_provenance:
        raise ImccMalformedDatapackError(
            "mqm_candidate v3 source locators do not match the published rows"
        )
    if len(section["binary_parameters"]) != 9:
        raise ImccMalformedDatapackError(
            "mqm_candidate v3 must carry the five v2 and four new binary pairs"
        )

    new_pair_parameters = tuple(
        _pair_parameter_from_record(record)
        for record in expected_new_pairs
    )
    ternary_parameters = tuple(
        MqmCandidateTernaryParameter(
            first_oxide=record["pair"][0],
            second_oxide=record["pair"][1],
            coefficient_J_mol=record["omega_correction_J_mol"],
            numerator_oxide=record["ratio_numerator_oxide"],
            denominator_oxides=tuple(record["ratio_denominator_oxides"]),
            power=record["power"],
        )
        for record in expected_ternaries
    )
    return MqmCandidateBlock(
        free_pool=("CaO", "MgO", "FeO", "AlO1.5", "SiO2"),
        coordination_numbers=(
            1.37744375, 1.37744375, 1.37744375, 2.066165625, 2.7548875,
        ),
        omega_coefficients_J_mol=base.omega_coefficients_J_mol,
        eta_coefficients_J_mol_K=base.eta_coefficients_J_mol_K,
        T_range_K=(1200.0, 3000.0),
        source_citation=_MQM_CANDIDATE_V3_CITATION,
        replaced_reactions=tuple(expected_inactive),
        pair_parameters=base.pair_parameters + new_pair_parameters,
        parent_oxide_names=("CaO", "MgO", "FeO", "Al2O3", "SiO2"),
        component_moles_per_parent_mole=(1.0, 1.0, 1.0, 2.0, 1.0),
        ternary_parameters=ternary_parameters,
    )


_MQM_CANDIDATE_V4_CITATION = (
    "Wu, P., Eriksson, G. & Pelton, A.D. (1993), Journal of the American "
    "Ceramic Society 76(8), 2059–2064; Eriksson, G. & Pelton, A.D. (1993), "
    "Metallurgical Transactions B 24B, 807–816; Eriksson, G., Wu, P. & "
    "Pelton, A.D. (1993), CALPHAD 17(2), 189–205."
)


def _parse_mqm_candidate_v4(section: Any) -> MqmCandidateBlock:
    expected_new_pairs = [
        {
            "pair": ["NaO0.5", "SiO2"],
            "expansion": "Y_component",
            "expansion_oxide": "SiO2",
            "omega_J_mol": {"0": -114345.0, "1": -381598.0, "7": 123010.0},
            "eta_J_mol_K": {"0": -43.932, "7": -20.920},
        },
        {
            "pair": ["KO0.5", "SiO2"],
            "expansion": "Y_component",
            "expansion_oxide": "SiO2",
            "omega_J_mol": {"0": -409986.0, "6": -1647688.0, "7": 1593677.0},
            "eta_J_mol_K": {"0": -58.576, "7": 33.472},
        },
        {
            "pair": ["NaO0.5", "AlO1.5"],
            "expansion": "pair_fraction",
            "expansion_oxide": "AlO1.5",
            "omega_J_mol": {"1": -483888.0, "7": -447772.0},
            "eta_J_mol_K": {"1": -167.360, "7": -221.752},
        },
        {
            "pair": ["KO0.5", "AlO1.5"],
            "expansion": "pair_fraction",
            "expansion_oxide": "AlO1.5",
            "omega_J_mol": {"1": -531460.0, "7": 160971.0},
            "eta_J_mol_K": {"1": -62.760},
        },
    ]
    expected_new_provenance = [
        {
            "pair": "NaO0.5–SiO2",
            "source": "Wu, Eriksson & Pelton (1993)",
            "locator": "printed p. 2062, Eqs. (15)–(16)",
            "expansion_variable": "Y_SiO2",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange",
        },
        {
            "pair": "KO0.5–SiO2",
            "source": "Wu, Eriksson & Pelton (1993)",
            "locator": "printed p. 2060, Eqs. (13)–(14)",
            "expansion_variable": "Y_SiO2",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange",
        },
        {
            "pair": "NaO0.5–AlO1.5",
            "source": "Eriksson, Wu & Pelton (1993)",
            "locator": "printed p. 200, Eqs. (24)–(25)",
            "expansion_variable": "Y_AlO1.5",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange",
        },
        {
            "pair": "KO0.5–AlO1.5",
            "source": "Eriksson, Wu & Pelton (1993)",
            "locator": "printed p. 202, Eqs. (26)–(27)",
            "expansion_variable": "Y_AlO1.5",
            "omega_units": "J/mol pair exchange",
            "eta_units": "J/(mol K) pair exchange",
        },
    ]
    expected_v3_inactive = [
        "Mg2SiO4", "MgSiO3", "CaSiO3", "Ca2SiO4", "Fe2SiO4",
        "MgAl2O4", "Al6Si2O13", "CaAl2O4", "CaAl4O7",
        "Ca12Al14O33", "CaAl2Si2O8", "Ca2Al2SiO7", "FeAl2O4",
        "CaAl12O19", "Mg2Al4Si5O18",
    ]
    expected_alkali_inactive = [
        "Na2SiO3", "Na2Si2O5", "NaAlSiO4", "NaAlSi3O8", "NaAlO2",
        "NaAlSi2O6", "K2SiO3", "K2Si2O5", "KAlSiO4", "KAlSi3O8",
        "KAlO2", "KAlSi2O6", "K2Si4O9",
    ]
    expected_basis_provenance = {
        "source": "Wu, Eriksson & Pelton (1993)",
        "locator": "printed p. 2059, after Eq. (4), model-basis parameters",
        "expansion_variable": "none; coordination numbers are dimensionless",
        "cross_check": (
            "b_NaO0.5=b_KO0.5=b_SiO2/4; stored z=0.688721875 equals "
            "2*0.25*1.37744375 and is half v3's stored z_MO"
        ),
    }
    expected_model_basis = (
        "Pelton–Blander 1986 variant, z=2; b_SiO2=1.37744375, "
        "b_MO=0.688721875, b_AlO1.5=1.0330828125, and "
        "b_NaO0.5=b_KO0.5=0.3443609375; stored z_SiO2=2.7548875, "
        "z_MO=1.37744375, z_AlO1.5=2.066165625, and "
        "z_NaO0.5=z_KO0.5=0.688721875. The alkali z equals "
        "2*0.25*1.37744375 and half v3's stored z_MO."
    )
    expected_interpolation = (
        "Wu, Eriksson & Pelton 1993, printed p. 2059: SiO2 is the asymmetric "
        "component; silica-basic pairs use full-pool Y_SiO2 and basic-basic "
        "pairs use the pair-normalized equivalent fraction of the named oxide."
    )
    expected_ternary_limit = (
        "Only the two CaO–AlO1.5–SiO2 omega corrections printed by Eriksson "
        "& Pelton 1993, p. 812, are included. All other ternaries and "
        "quaternaries, including alkali-Al-Si, are binary-derived Toop "
        "predictions; no alkali-Al-Si charge-compensation term is available."
    )
    expected_keys = {
        "model", "free_pool", "parent_oxide_names",
        "component_moles_per_parent_mole", "coordination_numbers",
        "omega_J_mol", "eta_J_mol_K", "binary_parameters",
        "ternary_parameters", "interpolation", "T_range_K",
        "replaced_reactions", "standard_state_conversion", "citation",
        "parameter_provenance", "model_basis_provenance", "model_basis",
        "ternary_limit",
    }
    if not isinstance(section, dict) or set(section) != expected_keys:
        raise ImccMalformedDatapackError(
            "mqm_candidate v4 must declare the fixed Na/K Toop block"
        )

    # Validate the inherited coefficients and two ternary terms with the v3
    # parser, then validate only the new alkali records below.
    v3_projection = dict(section)
    v3_projection.update({
        "free_pool": ["CaO", "MgO", "FeO", "AlO1.5", "SiO2"],
        "parent_oxide_names": ["CaO", "MgO", "FeO", "Al2O3", "SiO2"],
        "component_moles_per_parent_mole": [1.0, 1.0, 1.0, 2.0, 1.0],
        "coordination_numbers": {
            "CaO": 1.37744375, "MgO": 1.37744375,
            "FeO": 1.37744375, "AlO1.5": 2.066165625,
            "SiO2": 2.7548875,
        },
        "binary_parameters": section["binary_parameters"][:9],
        "interpolation": (
            "Eriksson & Pelton 1993, printed p. 808: SiO2 is the asymmetric "
            "component; silica-basic pairs use full-pool Y_SiO2 and "
            "basic-basic pairs use the pair-normalized equivalent fraction "
            "of the named oxide."
        ),
        "T_range_K": [1200.0, 3000.0],
        "replaced_reactions": expected_v3_inactive,
        "citation": _MQM_CANDIDATE_V3_CITATION,
        "parameter_provenance": (
            section["parameter_provenance"][:10]
            + section["parameter_provenance"][-1:]
        ),
        "model_basis_provenance": {
            "source": "Eriksson & Pelton (1993)",
            "locator": "printed p. 808, model-basis parameters",
            "expansion_variable": "none; coordination numbers are dimensionless",
            "cross_check": (
                "Pelton–Blander 1986 variant with z=2; P2 b_AlO1.5=1.0331 "
                "agrees with 0.75*b_SiO2"
            ),
        },
        "model_basis": (
            "Pelton–Blander 1986 variant, z=2, b_SiO2=1.37744375, "
            "b_MO=0.688721875, b_AlO1.5=1.0330828125; stored "
            "z_SiO2=2.7548875, z_MO=1.37744375, "
            "z_AlO1.5=2.066165625; P1 printed p. 808, with P2 "
            "b_AlO1.5=1.0331 rounded"
        ),
        "ternary_limit": (
            "Only the two CaO–AlO1.5–SiO2 omega corrections printed by "
            "Eriksson & Pelton 1993, p. 812, are included. Other ternaries "
            "and quaternaries are binary-derived Toop predictions. Jung, "
            "Decterov & Pelton 2004 MAS parameters use a different formalism "
            "and are not used."
        ),
    })
    base = _parse_mqm_candidate_v3(v3_projection)

    expected_fixed = {
        "model": "pelton-blander-1986-pair-approximation-toop",
        "free_pool": [
            "CaO", "MgO", "FeO", "AlO1.5", "NaO0.5", "KO0.5", "SiO2",
        ],
        "parent_oxide_names": [
            "CaO", "MgO", "FeO", "Al2O3", "Na2O", "K2O", "SiO2",
        ],
        "component_moles_per_parent_mole": [1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 1.0],
        "coordination_numbers": {
            "CaO": 1.37744375, "MgO": 1.37744375,
            "FeO": 1.37744375, "AlO1.5": 2.066165625,
            "NaO0.5": 0.688721875, "KO0.5": 0.688721875,
            "SiO2": 2.7548875,
        },
        "binary_parameters": section["binary_parameters"][:9] + expected_new_pairs,
        "ternary_parameters": v3_projection["ternary_parameters"],
        "interpolation": expected_interpolation,
        "T_range_K": [298.15, 3000.0],
        "replaced_reactions": expected_v3_inactive + expected_alkali_inactive,
        "standard_state_conversion": (
            "none in the embedded Gibbs function; parent standards remain "
            "the loaded D066 v4 liquid references"
        ),
        "citation": _MQM_CANDIDATE_V4_CITATION,
        "model_basis_provenance": expected_basis_provenance,
        "model_basis": expected_model_basis,
        "ternary_limit": expected_ternary_limit,
    }
    if any(section.get(key) != value for key, value in expected_fixed.items()):
        raise ImccMalformedDatapackError(
            "mqm_candidate v4 parameters or provenance do not match the "
            "published alkali Toop block"
        )
    expected_provenance = (
        v3_projection["parameter_provenance"][:10]
        + expected_new_provenance
        + v3_projection["parameter_provenance"][-1:]
    )
    if section["parameter_provenance"] != expected_provenance:
        raise ImccMalformedDatapackError(
            "mqm_candidate v4 source locators do not match the published rows"
        )
    if len(section["binary_parameters"]) != 13:
        raise ImccMalformedDatapackError(
            "mqm_candidate v4 must carry the v3 pairs and four alkali pairs"
        )

    new_pair_parameters = tuple(
        _pair_parameter_from_record(record)
        for record in expected_new_pairs
    )
    return MqmCandidateBlock(
        free_pool=(
            "CaO", "MgO", "FeO", "AlO1.5", "NaO0.5", "KO0.5", "SiO2",
        ),
        coordination_numbers=(
            1.37744375, 1.37744375, 1.37744375, 2.066165625,
            0.688721875, 0.688721875, 2.7548875,
        ),
        omega_coefficients_J_mol=base.omega_coefficients_J_mol,
        eta_coefficients_J_mol_K=base.eta_coefficients_J_mol_K,
        T_range_K=(298.15, 3000.0),
        source_citation=_MQM_CANDIDATE_V4_CITATION,
        replaced_reactions=tuple(expected_v3_inactive + expected_alkali_inactive),
        pair_parameters=base.pair_parameters + new_pair_parameters,
        parent_oxide_names=(
            "CaO", "MgO", "FeO", "Al2O3", "Na2O", "K2O", "SiO2",
        ),
        component_moles_per_parent_mole=(1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 1.0),
        ternary_parameters=base.ternary_parameters,
    )


def _parse_mqm_candidate(section: Any, version: str) -> MqmCandidateBlock:
    if version == _MQM_CANDIDATE_V1_VERSION:
        return _parse_mqm_candidate_v1(section)
    if version == _MQM_CANDIDATE_V2_VERSION:
        return _parse_mqm_candidate_v2(section)
    if version == _MQM_CANDIDATE_V3_VERSION:
        return _parse_mqm_candidate_v3(section)
    if version == _MQM_CANDIDATE_V4_VERSION:
        return _parse_mqm_candidate_v4(section)
    raise ImccMalformedDatapackError("unsupported mqm_candidate pack version")


@dataclass(frozen=True)
class ImccLoadedDatapack:
    """Adapter-level loaded datapack: kernel datapack plus provenance metadata."""

    kernel_datapack: ImccDatapack
    version: str
    parent_oxides: Sequence[str]
    domain_basis: Sequence[str]
    extension_parents: Sequence[str] = ()
    extension_species: Sequence[str] = ()
    inactive_rows: tuple[tuple[str, str], ...] = ()
    excess_gibbs_terms: tuple[ExcessGibbsTerm, ...] = ()
    _inactive_row_details: tuple[
        tuple[int, str, str, tuple[tuple[str, float], ...]], ...
    ] = field(default=(), repr=False, compare=False)
    _row_source_refs: Mapping[str, tuple[str, ...]] = field(
        default_factory=dict, repr=False, compare=False
    )
    _feo_liquid_candidate: Any = field(
        default=_NO_FEO_LIQUID_CANDIDATE, repr=False, compare=False
    )
    _d066_core_row_digest: str | None = field(
        default=None, repr=False, compare=False
    )
    _p2o5_channel_status: str | None = field(
        default=None, repr=False, compare=False
    )

    @property
    def model_id(self) -> str:
        return self.kernel_datapack.model_id

    @property
    def paper_domains(self) -> Sequence[tuple[float, float] | None]:
        return self.kernel_datapack.paper_domains

    @property
    def mqm_candidate(self) -> MqmCandidateBlock | None:
        """Return the separately declared Wu MQM block, when this is its pack."""
        return self.kernel_datapack.mqm_candidate

    @property
    def binding_digest(self) -> str | None:
        """Canonical identity of the complete manifest used to load this pack."""
        return self.kernel_datapack.binding_digest


def _pack_row_participation(
    kernel_datapack: ImccDatapack,
    parent_amounts: Mapping[str, float],
    complex_mole_fractions: Sequence[float],
    inactive_row_details: Sequence[
        tuple[int, str, str, tuple[tuple[str, float], ...]]
    ] = (),
) -> tuple[PackRowParticipation, ...]:
    inactive_by_index = {
        index: (name, reason, stoichiometry)
        for index, name, reason, stoichiometry in inactive_row_details
    }
    active_row_index = 0
    rows: list[tuple[int, str, bool, str | None, float]] = []
    pack_row_names: list[str] = []
    row_count = kernel_datapack.n_complexes + len(inactive_by_index)
    for pack_row_index in range(row_count):
        inactive = inactive_by_index.get(pack_row_index)
        if inactive is not None:
            name, reason, stoichiometry = inactive
            pack_row_names.append(name)
            present = all(
                parent_amounts.get(parent, 0.0) > 0.0
                for parent, coefficient in stoichiometry
                if coefficient > 0.0
            )
            if present:
                rows.append((pack_row_index, name, False, reason, 0.0))
            continue

        name = str(kernel_datapack.reactions[active_row_index])
        pack_row_names.append(name)
        column = kernel_datapack.nu[:, active_row_index]
        present = all(
            parent_amounts.get(str(parent), 0.0) > 0.0
            for parent, coefficient in zip(
                kernel_datapack.parent_oxides, column, strict=True
            )
            if coefficient > 0.0
        )
        if present:
            rows.append((
                pack_row_index,
                name,
                True,
                None,
                float(complex_mole_fractions[active_row_index]),
            ))
        active_row_index += 1

    formula_counts: dict[str, int] = {}
    for name in pack_row_names:
        formula_counts[name] = formula_counts.get(name, 0) + 1
    return tuple(
        PackRowParticipation(
            row_key=index if formula_counts[name] > 1 else name,
            active=active,
            gating_reason=reason,
            equilibrium_mole_fraction=fraction,
        )
        for index, name, active, reason, fraction in rows
    )


@dataclass(frozen=True)
class ImccAdapterLabels:
    """Caller-facing identity, coverage, edge metric, and flags."""

    identity: Mapping[str, str]
    coverage: Mapping[str, str]
    envelope_status: str
    flags: tuple[str, ...] = ()
    notices: tuple[str, ...] = ()
    acid_sink_ratio: float | None = None
    inactive_rows: tuple[tuple[str, str], ...] = ()


@dataclass(frozen=True)
class EngineBindingIdentity:
    """Content identity for the melt association constants and both gas tables."""

    digest: str
    melt_binding_digest: str
    condensate_table_digest: str
    gas_table_digest: str


def _datapack_float(value: Any, field: str) -> float:
    try:
        return float(value)
    except OverflowError as exc:
        raise ImccMalformedDatapackError(
            f"{field} is outside the finite float range"
        ) from exc


def _parse_excess_gibbs_terms(
    section: Any,
    parent_oxides: Sequence[str],
    species_names: Sequence[str],
) -> tuple[ExcessGibbsTerm, ...]:
    if not isinstance(section, dict):
        raise ImccMalformedDatapackError("excess_gibbs must be an object")
    raw_terms = section.get("terms")
    if not isinstance(raw_terms, list):
        raise ImccMalformedDatapackError("excess_gibbs.terms must be an array")

    terms: list[ExcessGibbsTerm] = []
    for index, raw in enumerate(raw_terms):
        label = f"excess_gibbs term {index}"
        if not isinstance(raw, dict):
            raise ImccMalformedDatapackError(f"{label} must be an object")
        basis = raw.get("basis")
        if basis not in {"analytical_parent", "species_pair"}:
            raise ImccMalformedDatapackError(
                f"{label} basis must be 'analytical_parent' or 'species_pair'"
            )
        allowed_components = (
            parent_oxides if basis == "analytical_parent" else species_names
        )
        components = raw.get("components")
        if (
            not isinstance(components, list)
            or len(components) != 2
            or not all(isinstance(name, str) for name in components)
            or components[0] == components[1]
            or any(name not in allowed_components for name in components)
        ):
            raise ImccMalformedDatapackError(
                f"{label} components must name two distinct "
                f"{'parent oxides' if basis == 'analytical_parent' else 'species'}"
            )

        coefficients: list[float] = []
        for field_name in ("W_H_J_mol", "W_S_J_mol_K"):
            value = raw.get(field_name)
            if not is_declared_real_scalar(value):
                raise ImccMalformedDatapackError(
                    f"{label} {field_name} must be a finite number"
                )
            number = _datapack_float(value, f"{label} {field_name}")
            if not math.isfinite(number):
                raise ImccMalformedDatapackError(
                    f"{label} {field_name} must be a finite number"
                )
            coefficients.append(number)

        provenance = raw.get("provenance")
        if isinstance(provenance, str) and provenance.strip():
            parsed_provenance: str | Mapping[str, Any] = provenance
        elif isinstance(provenance, dict) and provenance:
            parsed_provenance = MappingProxyType(dict(provenance))
        else:
            raise ImccMalformedDatapackError(
                f"{label} provenance must be a non-empty string or object"
            )

        calibration_role = raw.get("calibration_role")
        fit_status = raw.get("fit_status")
        if not isinstance(calibration_role, str) or not calibration_role.strip():
            raise ImccMalformedDatapackError(
                f"{label} calibration_role must be a non-empty string"
            )
        if not isinstance(fit_status, str) or not fit_status.strip():
            raise ImccMalformedDatapackError(
                f"{label} fit_status must be a non-empty string"
            )

        raw_composition = raw.get("valid_composition")
        if not isinstance(raw_composition, dict) or not raw_composition:
            raise ImccMalformedDatapackError(
                f"{label} valid_composition must map components to ranges"
            )
        composition_ranges: dict[str, tuple[float, float]] = {}
        for name, bounds in raw_composition.items():
            if name not in allowed_components or not isinstance(bounds, list) or len(bounds) != 2:
                raise ImccMalformedDatapackError(
                    f"{label} valid_composition ranges must name valid components"
                )
            if not all(is_declared_real_scalar(bound) for bound in bounds):
                raise ImccMalformedDatapackError(
                    f"{label} valid_composition bounds must be finite numbers"
                )
            low, high = (
                _datapack_float(bound, f"{label} valid_composition bound")
                for bound in bounds
            )
            if not (math.isfinite(low) and math.isfinite(high)) or not (
                0.0 <= low <= high <= 1.0
            ):
                raise ImccMalformedDatapackError(
                    f"{label} valid_composition bounds must lie in [0, 1]"
                )
            composition_ranges[name] = (low, high)

        raw_temperature_range = raw.get("T_range_K")
        if (
            not isinstance(raw_temperature_range, list)
            or len(raw_temperature_range) != 2
            or not all(is_declared_real_scalar(bound) for bound in raw_temperature_range)
        ):
            raise ImccMalformedDatapackError(
                f"{label} T_range_K must be a finite [low, high] pair"
            )
        t_low, t_high = (
            _datapack_float(bound, f"{label} T_range_K endpoint")
            for bound in raw_temperature_range
        )
        if not (math.isfinite(t_low) and math.isfinite(t_high)) or not (
            0.0 < t_low <= t_high
        ):
            raise ImccMalformedDatapackError(
                f"{label} T_range_K must be a positive finite [low, high] pair"
            )

        terms.append(
            ExcessGibbsTerm(
                basis=basis,
                components=(components[0], components[1]),
                W_H_J_mol=coefficients[0],
                W_S_J_mol_K=coefficients[1],
                provenance=parsed_provenance,
                calibration_role=calibration_role,
                valid_composition=MappingProxyType(composition_ranges),
                T_range_K=(t_low, t_high),
                fit_status=fit_status,
            )
        )
    return tuple(terms)


def _analytical_parent_excess_state(
    parent_oxides: Sequence[str],
    parent_mol: Sequence[float],
    temperature_K: float,
    terms: Sequence[ExcessGibbsTerm],
) -> tuple[float, float, np.ndarray]:
    """Return extensive Gex, Hex, and every analytical-parent μex."""
    amounts = np.asarray(parent_mol, dtype=float)
    total = float(np.sum(amounts))
    fractions = amounts / total
    parent_index = {name: index for index, name in enumerate(parent_oxides)}
    g_terms: list[float] = []
    h_terms: list[float] = []
    mu_excess = np.zeros(len(parent_oxides), dtype=float)
    for term in terms:
        first, second = (parent_index[name] for name in term.components)
        x_first = float(fractions[first])
        x_second = float(fractions[second])
        product = x_first * x_second
        interaction_w = term.W_J_mol(temperature_K)
        g_terms.append(interaction_w * product)
        h_terms.append(term.W_H_J_mol * product)
        # Differentiate N0*W*X_first*X_second with respect to every
        # analytical inventory. The -W*X_first*X_second normalization term
        # belongs to every parent, including spectators.
        mu_excess -= interaction_w * product
        mu_excess[first] += interaction_w * x_second
        mu_excess[second] += interaction_w * x_first

    return (
        total * math.fsum(g_terms),
        total * math.fsum(h_terms),
        mu_excess,
    )


def _species_pair_interaction_matrix(
    species_names: Sequence[str],
    temperature_K: float,
    terms: Sequence[ExcessGibbsTerm],
) -> np.ndarray | None:
    """Build the symmetric total-species W matrix in J/mol for the solver."""
    species_index = {name: index for index, name in enumerate(species_names)}
    interaction = np.zeros((len(species_names), len(species_names)), dtype=float)
    for term in terms:
        if term.basis != "species_pair" or not term.active:
            continue
        first, second = (species_index[name] for name in term.components)
        value = term.W_J_mol(temperature_K)
        interaction[first, second] += value
        interaction[second, first] += value
    return interaction if np.any(interaction != 0.0) else None


def _species_pair_excess_state(
    species_names: Sequence[str],
    species_x: Sequence[float],
    total_species_moles: float,
    temperature_K: float,
    terms: Sequence[ExcessGibbsTerm],
) -> tuple[float, float, np.ndarray]:
    """Return extensive Gex, Hex, and all total-species excess potentials.

    For each sparse pair, ``Gex/N = W*x_s*x_t`` and differentiating this
    homogeneous expression gives ``mu_ex,u = sum_v(W_uv*x_v) - gex``.
    The common ``-gex`` applies to every species, including spectators and
    associates. ``W_H - T*W_S`` and every potential are in J/mol, so the
    extensive results are joules. The enthalpy derivative holds composition
    fixed and is ``Hex/N = W_H*x_s*x_t``.
    """
    fractions = np.asarray(species_x, dtype=float)
    species_index = {name: index for index, name in enumerate(species_names)}
    g_terms: list[float] = []
    h_terms: list[float] = []
    mu_excess = np.zeros(len(species_names), dtype=float)
    for term in terms:
        if term.basis != "species_pair":
            continue
        first, second = (species_index[name] for name in term.components)
        product = float(fractions[first] * fractions[second])
        interaction_w = term.W_J_mol(temperature_K)
        g_terms.append(interaction_w * product)
        h_terms.append(term.W_H_J_mol * product)
        mu_excess -= interaction_w * product
        mu_excess[first] += interaction_w * float(fractions[second])
        mu_excess[second] += interaction_w * float(fractions[first])
    return (
        float(total_species_moles) * math.fsum(g_terms),
        float(total_species_moles) * math.fsum(h_terms),
        mu_excess,
    )


def _mqm_candidate_excess_result(
    result: ImccResult,
    basis: float,
    temperature_K: float,
    block: MqmCandidateBlock,
) -> ImccResult:
    """Install Wu free-pool activities and extensive Gibbs contributions."""
    parent_index = {name: index for index, name in enumerate(result.parent_oxides)}
    total_species_moles = float(basis) / float(result.D)
    activities = result.parent_x_star.copy()
    if block.pair_parameters:
        from openimcc.kernel import _mqm_multicomponent_pool_state

        if block.parent_oxide_names:
            pool_moles, mapping = _mqm_candidate_pool_moles_from_parents(
                result.parent_x_star, result.parent_oxides, block
            )
        else:
            pool_indices = [parent_index[name] for name in block.free_pool]
            pool_moles = result.parent_x_star[pool_indices]
            mapping = tuple(
                (pool_index, parent_index[name], 1.0)
                for pool_index, name in enumerate(block.free_pool)
            )
        g_ex, pool_mu, _hessian, _equivalent, h_ex = (
            _mqm_multicomponent_pool_state(
                pool_moles,
                temperature_K,
                block,
                with_hessian=False,
            )
        )
        pool_total = float(np.sum(pool_moles))
        if block.parent_oxide_names:
            basis_gibbs, basis_mu, _basis_hessian = (
                _mqm_candidate_component_basis_correction(
                    pool_moles, block, temperature_K
                )
            )
            gibbs_excess = total_species_moles * (
                pool_total * g_ex + basis_gibbs
            )
            for parent_pool_index, activity_factor in (
                _mqm_candidate_parent_activity_factors(
                    pool_mu, basis_mu, mapping, temperature_K
                )
            ):
                activities[parent_pool_index] *= activity_factor
        else:
            gibbs_excess = total_species_moles * pool_total * g_ex
            activities[pool_indices] *= np.exp(
                pool_mu / (_R_J_MOL_K * temperature_K)
            )
        enthalpy_excess = total_species_moles * pool_total * h_ex
    else:
        mg_index, si_index = (parent_index[name] for name in block.free_pool)
        n_mgo = float(result.parent_x_star[mg_index])
        n_sio2 = float(result.parent_x_star[si_index])
        if n_mgo <= 0.0 or n_sio2 <= 0.0:
            return result

        from openimcc.kernel import _mqm_free_pool_state
        from openimcc.mqm_mgo_sio2 import _mixing_enthalpy_j_mol

        g_ex, mu_mgo, mu_sio2, _gpp, y_sio2 = _mqm_free_pool_state(
            n_mgo, n_sio2, temperature_K
        )
        free_pool_moles = total_species_moles * (n_mgo + n_sio2)
        # Wu's minimized pair Gibbs includes an ideal entropy baseline; the
        # model already has it in D066. Subtracting it leaves the pair excess.
        gibbs_excess = free_pool_moles * g_ex
        enthalpy_excess = free_pool_moles * _mixing_enthalpy_j_mol(
            y_sio2, temperature_K
        )
        activities[mg_index] *= math.exp(
            mu_mgo / (_R_J_MOL_K * temperature_K)
        )
        activities[si_index] *= math.exp(
            mu_sio2 / (_R_J_MOL_K * temperature_K)
        )
    gamma = np.divide(
        activities,
        result.parent_x,
        out=np.zeros_like(activities),
        where=result.parent_x > 0.0,
    )
    return replace(
        result,
        parent_activity=activities,
        parent_gamma=gamma,
        excess_gibbs_J=gibbs_excess,
        excess_enthalpy_J=enthalpy_excess,
    )


def list_excess_gibbs_interactions(
    pack: ImccLoadedDatapack | None = None,
) -> tuple[ExcessGibbsTerm, ...]:
    """List the interaction terms disclosed by a loaded candidate pack."""
    loaded = load_datapack() if pack is None else pack
    if not isinstance(loaded, ImccLoadedDatapack):
        raise TypeError("pack must be an ImccLoadedDatapack")
    return loaded.excess_gibbs_terms


def engine_binding_identity(
    melt_pack: ImccLoadedDatapack | ImccDatapack,
    gas_pack: "ImccGasDatapack",
) -> EngineBindingIdentity:
    """Hash the three content digests that define one thermodynamic engine."""
    melt_digest = getattr(melt_pack, "binding_digest", None)
    condensate_digest = getattr(gas_pack, "condensate_table_digest", None)
    gas_digest = getattr(gas_pack, "gas_table_digest", None)
    if not all(
        isinstance(value, str) and value
        for value in (melt_digest, condensate_digest, gas_digest)
    ):
        raise ImccUnprovenDatapackError(
            "engine binding identity requires a labelled melt pack and both "
            "gas table content digests"
        )

    components = {
        "melt_binding_digest": melt_digest,
        "condensate_table_digest": condensate_digest,
        "gas_table_digest": gas_digest,
    }
    return EngineBindingIdentity(
        digest=_published_datapack_manifest_hash(components),
        **components,
    )


def _as_fraction(value: Any) -> Fraction:
    """Parse a JSON numeric value as an exact rational."""
    if is_declared_real_scalar(value, allow_numeric_str=True):
        return Fraction(str(value))
    raise TypeError(f"cannot parse {value!r} as a rational")


def _published_core_manifest_payload(
    data: Mapping[str, Any],
    *,
    model_id: str,
    version: str,
) -> dict[str, Any]:
    payload = {
        key: value
        for key, value in data.items()
        if key not in {"model_id", "sp_extension"}
    }
    if model_id == _SP_EXTENSION_MODEL_ID:
        version = version.partition("-ext-sp-")[0]
    payload["model_id"] = _PUBLISHED_MODEL_ID
    payload["imcc_sf04_datapack_version"] = version
    return payload


def _validate_published_core(
    data: Mapping[str, Any],
    *,
    model_id: str,
    version: str,
) -> tuple[list[dict[str, Any]], str]:
    rows = data.get("rows")
    if not isinstance(rows, list) or len(rows) != _PUBLISHED_CORE_ROWS:
        raise ImccMalformedDatapackError(
            "datapack must contain exactly 38 published-core rows, got "
            f"{len(rows) if isinstance(rows, list) else None}"
        )
    for idx, row in enumerate(rows):
        if not isinstance(row, dict):
            raise ImccMalformedDatapackError(
                f"published core row {idx} is not an object"
            )
    _validate_active_row_metadata(rows, label="published core")
    try:
        content_hash = _published_datapack_manifest_hash(
            _published_core_manifest_payload(
                data,
                model_id=model_id,
                version=version,
            )
        )
    except (TypeError, ValueError) as exc:
        raise ImccMalformedDatapackError(
            "published IMCC datapack cannot be canonically serialized"
        ) from exc
    if content_hash != _PUBLISHED_DATAPACK_SHA256:
        raise ImccMalformedDatapackError(
            "published IMCC datapack canonical hash mismatch: "
            f"expected {_PUBLISHED_DATAPACK_SHA256}, got {content_hash}"
        )
    return rows, content_hash


def _validate_active_row_metadata(
    rows: Sequence[Mapping[str, Any]], *, label: str
) -> None:
    for idx, row in enumerate(rows):
        active = row.get("active", True)
        if "active" in row and not isinstance(active, bool):
            raise ImccMalformedDatapackError(
                f"{label} row {idx} active must be a boolean"
            )
        inactive_reason = row.get("inactive_reason")
        if active is False:
            if not isinstance(inactive_reason, str) or not inactive_reason.strip():
                raise ImccMalformedDatapackError(
                    f"{label} row {idx} inactive_reason must be a non-empty string when active is false"
                )
        elif "inactive_reason" in row:
            raise ImccMalformedDatapackError(
                f"{label} row {idx} inactive_reason is only allowed when active is false"
            )


def _validate_d066_core(
    data: Mapping[str, Any],
    *,
    allow_additional_inactive_rows: bool = False,
    allow_reference_unknown_deactivation: bool = False,
) -> tuple[list[dict[str, Any]], str]:
    rows = data.get("rows")
    if not isinstance(rows, list) or len(rows) != len(_D066_CORE_ROWS):
        raise ImccMalformedDatapackError(
            f"D066 core must contain exactly {len(_D066_CORE_ROWS)} rows"
        )
    if any(not isinstance(row, dict) for row in rows):
        raise ImccMalformedDatapackError("D066 core rows must be objects")
    _validate_active_row_metadata(rows, label="D066 core")

    names = tuple(row.get("complex") for row in rows)
    if names != _D066_CORE_ROWS:
        raise ImccMalformedDatapackError(
            "D066 core row set or order does not match the frozen SF04 row set"
        )
    for idx, row in enumerate(rows, start=1):
        name = row["complex"]
        source_row = row.get("row")
        if type(source_row) is not int or source_row != idx:
            raise ImccMalformedDatapackError(
                f"D066 row {name!r} must retain source row number {idx}"
            )
        if row.get("coverage") != _D066_ROW_COVERAGE[name]:
            raise ImccMalformedDatapackError(
                f"D066 row {name!r} has invalid coverage label"
            )
        lineage = row.get("d066_source_row")
        if (
            not isinstance(lineage, dict)
            or set(lineage) != {"pack", "row"}
            or lineage.get("pack") != "imcc-sf04-v1.0.2.json"
            or type(lineage.get("row")) is not int
            or lineage["row"] != idx
        ):
            raise ImccMalformedDatapackError(
                f"D066 row {name!r} must identify its v1.0.2 source row"
            )
        flags = row.get("flags", [])
        if not isinstance(flags, list) or not all(
            isinstance(flag, str) for flag in flags
        ):
            raise ImccMalformedDatapackError(
                f"D066 row {name!r} flags must be a list of strings"
            )
        if name in _D066_REFERENCE_UNKNOWN_ROWS:
            if (
                "reference_unknown" not in flags
                or (
                    row.get("active", True) is not True
                    and not allow_reference_unknown_deactivation
                )
            ):
                raise ImccMalformedDatapackError(
                    f"D066 row {name!r} must remain active or be deactivated "
                    "by the alkali MQM candidate, and carry reference_unknown"
                )
        elif name not in _D066_E25_ROWS and row.get("active", True) is not True:
            if not allow_additional_inactive_rows:
                raise ImccMalformedDatapackError(
                    f"D066 row {name!r} cannot be inactive"
                )

    e25 = next(row for row in rows if row["complex"] in _D066_E25_ROWS)
    if e25.get("active", True) is False:
        if e25.get("inactive_reason") != _D066_E25_INACTIVE_REASON:
            raise ImccMalformedDatapackError(
                "D066 inactive KCaAlSi2O7 must identify the E25 ruling"
            )
        if "kcaalsi2o7_out_of_liquid_domain" in e25.get("flags", []):
            raise ImccMalformedDatapackError(
                "inactive D066 KCaAlSi2O7 cannot carry the sensitivity flag"
            )
    elif "kcaalsi2o7_out_of_liquid_domain" not in e25.get("flags", []):
        raise ImccMalformedDatapackError(
            "active D066 KCaAlSi2O7 must carry the sensitivity flag"
        )

    try:
        content_hash = _published_datapack_manifest_hash(data)
    except (TypeError, ValueError) as exc:
        raise ImccMalformedDatapackError(
            "D066 datapack cannot be canonically serialized"
        ) from exc
    return rows, content_hash


def _validate_candidate(
    data: Mapping[str, Any],
    *,
    label: str,
    expected_candidate_rows: tuple[str, ...],
    candidate_parent_oxides: tuple[str, ...],
    validate_flags: bool = False,
    validate_core_compatibility: bool = False,
) -> tuple[list[dict[str, Any]], str]:
    """Validate a frozen D066 prefix and its candidate-only rows."""
    rows = data.get("rows")
    expected_count = len(_D066_CORE_ROWS) + len(expected_candidate_rows)
    if not isinstance(rows, list) or len(rows) != expected_count:
        raise ImccMalformedDatapackError(
            f"{label} must contain exactly {expected_count} rows"
        )
    core_data = dict(data)
    core_data["rows"] = rows[: len(_D066_CORE_ROWS)]
    _validate_d066_core(core_data)
    added = rows[len(_D066_CORE_ROWS):]
    if any(not isinstance(row, dict) for row in added):
        raise ImccMalformedDatapackError(f"{label} rows must be objects")
    _validate_active_row_metadata(added, label=label)
    if tuple(row.get("complex") for row in added) != expected_candidate_rows:
        raise ImccMalformedDatapackError(
            f"{label} row set or order does not match the frozen candidate rows"
        )
    for index, row in enumerate(added, start=len(_D066_CORE_ROWS) + 1):
        if type(row.get("row")) is not int or row["row"] != index:
            raise ImccMalformedDatapackError(
                f"{label} row {row['complex']!r} must retain row number {index}"
            )
        if row.get("coverage") != "C-independent-thermochemistry":
            raise ImccMalformedDatapackError(
                f"{label} row {row['complex']!r} has invalid coverage"
            )
        nu = row.get("nu")
        if (
            not isinstance(nu, dict)
            or set(nu) - set(candidate_parent_oxides)
        ):
            raise ImccMalformedDatapackError(
                f"{label} row {row['complex']!r} has invalid parent stoichiometry"
            )
        if validate_flags:
            flags = row.get("flags", [])
            if not isinstance(flags, list) or not all(
                isinstance(flag, str) for flag in flags
            ):
                raise ImccMalformedDatapackError(
                    f"{label} row {row['complex']!r} flags must be strings"
                )

    if validate_core_compatibility:
        compatibility = (
            data.get("candidate_provenance", {}).get("d066_core_compatibility")
            if isinstance(data.get("candidate_provenance"), dict)
            else None
        )
        if (
            not isinstance(compatibility, dict)
            or compatibility.get("declared") is not True
        ):
            raise ImccMalformedDatapackError(
                f"{label} must declare its D066 core content compatibility"
            )
        row_digest, standards_digest = _d066_core_content_digests(data)
        if (
            compatibility.get("row_count") != _PUBLISHED_CORE_ROWS
            or compatibility.get("rows_1_38_sha256") != row_digest
            or compatibility.get("existing_parent_liquid_standards_sha256")
            != standards_digest
        ):
            raise ImccMalformedDatapackError(
                f"{label} D066 compatibility digests do not match its content"
            )
    try:
        digest = _published_datapack_manifest_hash(data)
    except (TypeError, ValueError) as exc:
        raise ImccMalformedDatapackError(
            f"{label} datapack cannot be canonically serialized"
        ) from exc
    return rows, digest


def _d066_core_content_digests(data: Mapping[str, Any]) -> tuple[str, str]:
    """Digest the copied D066 rows and the common-parent liquid standards."""
    rows = data.get("rows")
    parents = data.get("parents")
    if not isinstance(rows, list) or len(rows) < _PUBLISHED_CORE_ROWS:
        raise ImccMalformedDatapackError("candidate is missing its D066 core rows")
    if not isinstance(parents, list) or parents[:8] != list(_EXPECTED_PARENT_OXIDES):
        raise ImccMalformedDatapackError("candidate does not preserve the D066 parent prefix")
    standards = data.get("parent_standard_candidates", {})
    if not isinstance(standards, dict):
        raise ImccMalformedDatapackError("parent_standard_candidates must be an object")
    standard_material = {
        "parents": parents[:8],
        "parent_standard_candidates": {
            key: value
            for key, value in standards.items()
            if key == "construction" or key in _EXPECTED_PARENT_OXIDES
        },
        "feo_liquid_candidate": data.get("feo_liquid_candidate"),
        "row_standard_state_refits": [
            row.get("standard_state_refit")
            for row in rows[:_PUBLISHED_CORE_ROWS]
            if isinstance(row, dict)
        ],
    }

    def digest(value: Any) -> str:
        serialized = json.dumps(
            value, sort_keys=True, ensure_ascii=False, separators=(",", ":")
        ).encode("utf-8")
        return hashlib.sha256(serialized).hexdigest()

    return digest(rows[:_PUBLISHED_CORE_ROWS]), digest(standard_material)


def _d066_core_liquid_standards_digest(pack: ImccLoadedDatapack) -> str | None:
    """Digest runtime common-parent liquid standards by their declared content."""
    from openimcc.standards import pack_liquid_standards

    declared = pack_liquid_standards(pack)
    if any(parent not in declared.standards for parent in _EXPECTED_PARENT_OXIDES):
        return None
    row_standards: dict[str, dict[str, str]] = {}
    row_bases: dict[str, dict[str, str | None]] = {}
    for row_name in _D066_CORE_ROWS:
        merged = dict(declared.standards)
        merged.update(declared.row_overrides.get(row_name, {}))
        row_standards[row_name] = {
            parent: merged[parent] for parent in _EXPECTED_PARENT_OXIDES
        }
        row_bases[row_name] = {
            parent: declared.row_override_basis.get(row_name, {}).get(parent)
            for parent in _EXPECTED_PARENT_OXIDES
            if parent in declared.row_overrides.get(row_name, {})
        }
    # Standard ids and bases suffice because they resolve through shared packaged tables.
    material = {
        "parent_standards": {
            parent: declared.standards[parent] for parent in _EXPECTED_PARENT_OXIDES
        },
        "parent_standard_basis": {
            parent: declared.standard_basis.get(parent)
            for parent in _EXPECTED_PARENT_OXIDES
        },
        "row_standards": row_standards,
        "row_override_basis": row_bases,
    }
    serialized = json.dumps(
        material, sort_keys=True, ensure_ascii=False, separators=(",", ":")
    ).encode("utf-8")
    return hashlib.sha256(serialized).hexdigest()


def _build_nu_vector(
    parent_oxides: Sequence[str],
    nu: Mapping[str, Any],
    *,
    row_label: str,
) -> list[float]:
    """Return a nu column aligned to parent_oxides, preserving exact rationals."""
    unknown_nu = sorted(set(nu) - set(parent_oxides))
    if unknown_nu:
        raise ImccMalformedDatapackError(
            f"{row_label} nu has unknown key {unknown_nu[0]!r}"
        )
    return [
        _datapack_float(_as_fraction(nu.get(name, 0)), f"{row_label} nu[{name}]")
        for name in parent_oxides
    ]


def _wt_to_mol(vector: np.ndarray, parent_oxides: Sequence[str]) -> np.ndarray:
    """Convert a mass-fraction vector (g) to a mole vector (mol)."""
    def molar_mass(oxide: str) -> float:
        molar_mass = _OXIDE_MOLAR_MASS_G_MOL.get(oxide)
        if molar_mass is not None:
            return molar_mass
        trace_rule = trace_component_rule(oxide)
        if trace_rule is not None:
            return trace_rule.molar_mass_g_mol
        return _OXIDE_MOLAR_MASS_G_MOL[oxide]

    molar_masses = np.array(
        [molar_mass(name) for name in parent_oxides],
        dtype=float,
    )
    mol = vector / molar_masses
    underflowed = (vector > 0.0) & (mol == 0.0)
    if np.any(underflowed):
        index = int(np.flatnonzero(underflowed)[0])
        raise ImccCompositionIncompleteError(
            f"positive {parent_oxides[index]} weight underflows during conversion to moles"
        )
    return mol


def load_datapack(path: str | Path | None = None) -> ImccLoadedDatapack:
    """Load an IMCC-SF04 datapack JSON into the kernel datapack object.

    Published packs validate against the frozen published-core hash. D066 packs
    validate their own frozen row set and carry a non-published identity.
    ``sp_extension`` may accompany either identity. With no path, the packaged
    D066 primary resource is loaded.
    """
    source = (
        resources.files("openimcc")
        / "data"
        / "packs"
        / DEFAULT_MELT_PACK_NAME
        if path is None
        else Path(path)
    )
    try:
        with source.open("r", encoding="utf-8") as fh:
            data = json.load(fh, object_pairs_hook=reject_duplicate_json_keys)
    except DuplicateJsonKeyError as exc:
        raise ImccMalformedDatapackError(
            f"datapack JSON at {source}: {exc}"
        ) from exc
    except json.JSONDecodeError as exc:
        raise ImccMalformedDatapackError(
            f"datapack JSON at {source} is not valid JSON"
        ) from exc
    except FileNotFoundError as exc:
        raise ImccMalformedDatapackError(
            f"datapack file not found: {source}"
        ) from exc
    except OSError as exc:
        raise ImccMalformedDatapackError(
            f"cannot read datapack at {source}: {exc}"
        ) from exc

    # Restrict digest reuse to packaged JSON. Explicit paths retain the
    # uncached validation path, including calls through the kernel.
    token = _cache_pack_digests.set(path is None)
    try:
        return _build_datapack(data)
    finally:
        _cache_pack_digests.reset(token)


def _build_datapack(data: Any) -> ImccLoadedDatapack:
    if not isinstance(data, dict):
        raise ImccMalformedDatapackError("datapack JSON root must be an object")

    version = data.get("imcc_sf04_datapack_version")
    if not isinstance(version, str) or not version:
        raise ImccMalformedDatapackError(
            "datapack missing 'imcc_sf04_datapack_version' string"
        )

    model_id = data.get("model_id", "IMCC-SF04")
    expected_parents = (
        _SR_CANDIDATE_PARENT_OXIDES
        if model_id == _SR_CANDIDATE_MODEL_ID
        else (
            _P2O5_CANDIDATE_PARENT_OXIDES
            if model_id == _P2O5_CANDIDATE_MODEL_ID
            else _EXPECTED_PARENT_OXIDES
        )
    )
    base_parents = data.get("parents")
    if not isinstance(base_parents, list) or base_parents != list(expected_parents):
        raise ImccMalformedDatapackError(
            f"datapack parents {base_parents!r} do not match expected "
            f"{expected_parents!r}"
        )
    base_parents = tuple(base_parents)

    has_excess_gibbs = "excess_gibbs" in data
    has_mqm_candidate = "mqm_candidate" in data
    if has_mqm_candidate and (
        model_id != _D066_MODEL_ID or version not in _MQM_CANDIDATE_VERSIONS
    ):
        raise ImccMalformedDatapackError(
            "mqm_candidate is permitted only on the mqm-candidate pack identity"
        )
    if version in _MQM_CANDIDATE_VERSIONS and not has_mqm_candidate:
        raise ImccMalformedDatapackError(
            "the mqm-candidate pack identity requires an mqm_candidate section"
        )
    if has_mqm_candidate and (has_excess_gibbs or data.get("sp_extension") is not None):
        raise ImccMalformedDatapackError(
            "mqm_candidate cannot be combined with excess_gibbs or sp_extension"
        )
    mqm_candidate = (
        _parse_mqm_candidate(data["mqm_candidate"], version)
        if has_mqm_candidate else None
    )
    if has_excess_gibbs and model_id != _EXCESS_GIBBS_MODEL_ID:
        raise ImccMalformedDatapackError(
            "excess_gibbs requires the new candidate identity "
            f"{_EXCESS_GIBBS_MODEL_ID!r}"
        )
    if model_id == _EXCESS_GIBBS_MODEL_ID and not has_excess_gibbs:
        raise ImccMalformedDatapackError(
            "the excess-Gibbs candidate identity requires an excess_gibbs section"
        )
    sp_extension = data.get("sp_extension")
    extension_parents: tuple[str, ...] = ()
    extension_rows: list[dict[str, Any]] = []
    if sp_extension is None:
        if model_id not in {
            "IMCC-SF04", _D066_MODEL_ID, _EXCESS_GIBBS_MODEL_ID,
            _SR_CANDIDATE_MODEL_ID, _P2O5_CANDIDATE_MODEL_ID,
        }:
            raise ImccMalformedDatapackError(
                f"model_id {model_id!r} requires a recognized extension section"
            )
    else:
        if model_id not in {
            _SP_EXTENSION_MODEL_ID,
            _D066_MODEL_ID,
            _EXCESS_GIBBS_MODEL_ID,
        }:
            raise ImccMalformedDatapackError(
                "sp_extension requires model_id='IMCC-SF04-EXT' or "
                "model_id='IMCC-SF04-D066'"
            )

    if model_id == _SR_CANDIDATE_MODEL_ID:
        if sp_extension is not None or has_excess_gibbs:
            raise ImccMalformedDatapackError(
                "the Sr candidate cannot be combined with another extension section"
            )
        rows, _candidate_digest = _validate_candidate(
            data,
            label="Sr candidate",
            expected_candidate_rows=_SR_CANDIDATE_ROWS,
            candidate_parent_oxides=_SR_CANDIDATE_PARENT_OXIDES,
        )
        published_manifest_sha256 = None
    elif model_id == _P2O5_CANDIDATE_MODEL_ID:
        if sp_extension is not None or has_excess_gibbs:
            raise ImccMalformedDatapackError(
                "the P2O5 candidate cannot be combined with another extension section"
            )
        rows, _candidate_digest = _validate_candidate(
            data,
            label="P2O5 candidate",
            expected_candidate_rows=_P2O5_CANDIDATE_ROWS,
            candidate_parent_oxides=_P2O5_CANDIDATE_PARENT_OXIDES,
            validate_flags=True,
            validate_core_compatibility=True,
        )
        published_manifest_sha256 = None
    elif model_id in {_D066_MODEL_ID, _EXCESS_GIBBS_MODEL_ID}:
        rows, _d066_manifest_sha256 = _validate_d066_core(
            data,
            allow_additional_inactive_rows=(
                model_id == _D066_MODEL_ID
                and version != DEFAULT_D066_VERSION
                and isinstance(data.get("candidate_provenance"), dict)
                and bool(data["candidate_provenance"])
            ),
            allow_reference_unknown_deactivation=(
                version == _MQM_CANDIDATE_V4_VERSION
            ),
        )
        if has_mqm_candidate:
            inactive = {
                str(row["complex"]): row.get("inactive_reason")
                for row in rows
                if row.get("active", True) is False
            }
            required_inactive = {"Mg2SiO4", "MgSiO3"}
            if version == _MQM_CANDIDATE_V2_VERSION:
                required_inactive.update({"CaSiO3", "Ca2SiO4", "Fe2SiO4"})
            elif version in {
                _MQM_CANDIDATE_V3_VERSION,
                _MQM_CANDIDATE_V4_VERSION,
            }:
                required_inactive.update({
                    "CaSiO3", "Ca2SiO4", "Fe2SiO4", "MgAl2O4",
                    "Al6Si2O13", "CaAl2O4", "CaAl4O7", "Ca12Al14O33",
                    "CaAl2Si2O8", "Ca2Al2SiO7", "FeAl2O4", "CaAl12O19",
                    "Mg2Al4Si5O18",
                })
                if version == _MQM_CANDIDATE_V4_VERSION:
                    required_inactive.update({
                        "Na2SiO3", "Na2Si2O5", "NaAlSiO4", "NaAlSi3O8",
                        "NaAlO2", "NaAlSi2O6", "K2SiO3", "K2Si2O5",
                        "KAlSiO4", "KAlSi3O8", "KAlO2", "KAlSi2O6",
                        "K2Si4O9",
                    })
            if (
                not isinstance(data.get("candidate_provenance"), dict)
                or not data["candidate_provenance"]
                or not required_inactive <= set(inactive)
            ):
                raise ImccMalformedDatapackError(
                    "mqm-candidate requires provenance and inactive Mg2SiO4/MgSiO3 rows"
                )
        published_manifest_sha256 = None
    else:
        rows, published_manifest_sha256 = _validate_published_core(
            data,
            model_id=model_id,
            version=version,
        )
    # The canonical-hash gate above protects published identities before the
    # field-level band checks.
    _validate_band_schema_rows(data)

    if sp_extension is not None:
        if not isinstance(sp_extension, dict):
            raise ImccMalformedDatapackError("sp_extension must be an object")
        if sp_extension.get("enable_flag") != _SP_EXTENSION_FLAG:
            raise ImccMalformedDatapackError(
                "sp_extension enable_flag must be 'enable_sp_extension'"
            )
        if sp_extension.get("tier") != _SP_EXTENSION_TIER:
            raise ImccMalformedDatapackError("sp_extension tier must be 'EXT-SP'")
        if sp_extension.get("certification") != "denied":
            raise ImccMalformedDatapackError(
                "sp_extension certification must be explicitly denied"
            )
        raw_extension_parents = sp_extension.get("parents")
        if raw_extension_parents != list(_SP_EXTENSION_PARENTS):
            raise ImccMalformedDatapackError(
                f"sp_extension parents must be {list(_SP_EXTENSION_PARENTS)!r}"
            )
        raw_extension_rows = sp_extension.get("rows")
        if not isinstance(raw_extension_rows, list) or not raw_extension_rows:
            raise ImccMalformedDatapackError(
                "sp_extension rows must be a non-empty list"
            )
        for idx, row in enumerate(raw_extension_rows):
            if not isinstance(row, dict):
                raise ImccMalformedDatapackError(
                    f"sp_extension row {idx} is not an object"
                )
            if row.get("provenance_class") != _SP_EXTENSION_PROVENANCE_CLASS:
                raise ImccMalformedDatapackError(
                    f"sp_extension row {idx} provenance_class must be "
                    f"{_SP_EXTENSION_PROVENANCE_CLASS!r}"
                )
            if row.get("tier") != _SP_EXTENSION_TIER:
                raise ImccMalformedDatapackError(
                    f"sp_extension row {idx} tier must be 'EXT-SP'"
                )
            if row.get("certification") != "denied":
                raise ImccMalformedDatapackError(
                    f"sp_extension row {idx} certification must be denied"
                )
            provenance = row.get("provenance")
            if not isinstance(provenance, dict):
                raise ImccMalformedDatapackError(
                    f"sp_extension row {idx} missing provenance object"
                )
            if not all(
                isinstance(provenance.get(field), str) and provenance[field]
                for field in ("source", "table_id")
            ):
                raise ImccMalformedDatapackError(
                    f"sp_extension row {idx} provenance requires source and table_id"
                )
            extension_nu = row.get("nu")
            if isinstance(extension_nu, dict):
                unknown_nu = set(extension_nu) - set(
                    base_parents + _SP_EXTENSION_PARENTS
                )
                if unknown_nu:
                    raise ImccMalformedDatapackError(
                        f"sp_extension row {idx} nu has unknown parents "
                        f"{sorted(unknown_nu)}"
                    )
                if not any(
                    _as_fraction(extension_nu.get(parent, 0)) > 0
                    for parent in _SP_EXTENSION_PARENTS
                ):
                    raise ImccMalformedDatapackError(
                        f"sp_extension row {idx} must consume S or P2O5"
                    )
            extension_rows.append(row)
        extension_parents = _SP_EXTENSION_PARENTS
        _validate_band_schema_rows(
            {"rows": extension_rows}, row_label="sp_extension row"
        )

    parents = base_parents + extension_parents
    all_rows = rows + extension_rows

    reactions: list[str] = []
    nu_cols: list[list[float]] = []
    A: list[float] = []
    B: list[float] = []
    domains: list[tuple[float, float]] = []
    paper_domains: list[tuple[float, float] | None] = []
    domain_basis: list[str] = []

    for idx, row in enumerate(all_rows):
        if not isinstance(row, dict):
            raise ImccMalformedDatapackError(f"row {idx} is not an object")

        complex_name = row.get("complex")
        if not isinstance(complex_name, str):
            raise ImccMalformedDatapackError(
                f"row {idx} missing 'complex' string"
            )
        reactions.append(complex_name)

        nu = row.get("nu")
        if not isinstance(nu, dict):
            raise ImccMalformedDatapackError(
                f"row {idx} missing 'nu' object"
            )
        row_label = (
            f"published core row {idx}"
            if idx < len(rows)
            else f"sp_extension row {idx - len(rows)}"
        )
        nu_cols.append(_build_nu_vector(parents, nu, row_label=row_label))

        A_val = row.get("A")
        B_val = row.get("B")
        if (
            not is_declared_real_scalar(A_val)
            or not isinstance(A_val, (int, float))
            or not is_declared_real_scalar(B_val)
            or not isinstance(B_val, (int, float))
        ):
            raise ImccMalformedDatapackError(
                f"row {idx} A/B must be numeric"
            )
        A_float = _datapack_float(A_val, f"{row_label} A")
        B_float = _datapack_float(B_val, f"{row_label} B")
        if idx >= len(rows) and (
            not np.isfinite(A_float) or not np.isfinite(B_float)
        ):
            raise ImccMalformedDatapackError(
                f"{row_label} A and B must be finite"
            )
        A.append(A_float)
        B.append(B_float)

        t_domain = row.get("T_domain_K")
        if not isinstance(t_domain, list) or len(t_domain) != 2:
            raise ImccMalformedDatapackError(
                f"row {idx} missing valid T_domain_K [low, high]"
            )
        if not all(
            is_declared_real_scalar(value, allow_numeric_str=True)
            for value in t_domain
        ):
            raise ImccMalformedDatapackError(
                f"row {idx} T_domain_K values must be numeric"
            )
        domain_values = (
            _datapack_float(t_domain[0], f"{row_label} T_domain_K endpoint"),
            _datapack_float(t_domain[1], f"{row_label} T_domain_K endpoint"),
        )
        if idx >= len(rows) and not all(
            np.isfinite(value) for value in domain_values
        ):
            raise ImccMalformedDatapackError(
                f"{row_label} endpoints must be finite Kelvin values, "
                f"got ({t_domain[0]!r}, {t_domain[1]!r})"
            )
        domains.append(domain_values)

        paper_domain = row.get("T_domain_paper_demonstrated_K")
        if paper_domain is None:
            paper_domains.append(None)
        else:
            if not isinstance(paper_domain, list) or len(paper_domain) != 2:
                raise ImccMalformedDatapackError(
                    f"row {idx} T_domain_paper_demonstrated_K must be a pair"
                )
            if not all(
                is_declared_real_scalar(value, allow_numeric_str=True)
                for value in paper_domain
            ):
                raise ImccMalformedDatapackError(
                    f"row {idx} T_domain_paper_demonstrated_K values must be numeric"
                )
            paper_domain_values = (
                _datapack_float(
                    paper_domain[0],
                    f"{row_label} T_domain_paper_demonstrated_K endpoint",
                ),
                _datapack_float(
                    paper_domain[1],
                    f"{row_label} T_domain_paper_demonstrated_K endpoint",
                ),
            )
            if not all(np.isfinite(value) for value in paper_domain_values):
                raise ImccMalformedDatapackError(
                    f"row {idx} T_domain_paper_demonstrated_K values must be finite"
                )
            paper_domains.append(paper_domain_values)

        basis = row.get("T_domain_basis")
        if not isinstance(basis, str):
            raise ImccMalformedDatapackError(
                f"row {idx} missing T_domain_basis string"
            )
        domain_basis.append(basis)

    if len(set(reactions)) != len(reactions):
        raise ImccMalformedDatapackError("datapack complex names must be unique")

    inactive_rows = tuple(
        (str(row["complex"]), row["inactive_reason"])
        for row in rows
        if row.get("active", True) is False
    )
    inactive_row_details = tuple(
        (
            idx,
            str(row["complex"]),
            str(row["inactive_reason"]),
            tuple(
                (parents[parent_index], float(coefficient))
                for parent_index, coefficient in enumerate(nu_cols[idx])
                if coefficient > 0.0
            ),
        )
        for idx, row in enumerate(all_rows)
        if row.get("active", True) is False
    )

    binding_manifest = dict(data)
    binding_manifest["model_id"] = model_id
    binding_manifest["imcc_sf04_datapack_version"] = version
    try:
        binding_digest = _published_datapack_manifest_hash(binding_manifest)
    except (TypeError, ValueError) as exc:
        raise ImccMalformedDatapackError(
            "datapack cannot be canonically serialized for binding identity"
        ) from exc

    # nu_cols is (n_complexes, n_parents); transpose to kernel shape.
    nu_array = np.array(nu_cols, dtype=float).T

    kernel_datapack = ImccDatapack(
        reactions=reactions,
        nu=nu_array,
        A=np.array(A, dtype=float),
        B=np.array(B, dtype=float),
        domains=domains,
        paper_domains=paper_domains,
        version=version,
        parent_oxides=parents,
        mqm_candidate=mqm_candidate,
    )
    extension_species = tuple(str(row["complex"]) for row in extension_rows)
    extension_names = set(extension_parents) | set(extension_species)
    if model_id in {
        _D066_MODEL_ID, _EXCESS_GIBBS_MODEL_ID,
        _SR_CANDIDATE_MODEL_ID, _P2O5_CANDIDATE_MODEL_ID,
    }:
        coverage = {
            name: (
                _SP_EXTENSION_TIER if name in extension_names else
                (
                    "C-independent-thermochemistry"
                    if (
                        (model_id == _SR_CANDIDATE_MODEL_ID and name == "SrO")
                        or (model_id == _P2O5_CANDIDATE_MODEL_ID and name == "P2O5")
                    )
                    else "D-carried-published"
                )
            )
            for name in parents
        }
        coverage.update(
            {
                str(row["complex"]): str(row["coverage"])
                for row in rows
            }
        )
        coverage.update(
            {
                name: _SP_EXTENSION_TIER
                for name in extension_species
            }
        )
    else:
        coverage = {
            name: (_SP_EXTENSION_TIER if name in extension_names else "A-published-imcc")
            for name in (*parents, *reactions)
        }
    binding_manifest = _KernelBindingManifest(
        binding_manifest,
        content_digest=_published_datapack_manifest_hash(
            _kernel_datapack_binding_payload(
                kernel_datapack,
                model_id=model_id,
                coverage=coverage,
            )
        ),
    )
    kernel_datapack = _label_loaded_datapack(
        kernel_datapack,
        model_id=model_id,
        coverage=coverage,
        published_manifest_sha256=published_manifest_sha256,
        binding_digest=binding_digest,
        binding_manifest=binding_manifest,
    )

    active_indices = list(range(len(all_rows)))
    if inactive_rows:
        active_indices = [
            idx
            for idx, row in enumerate(all_rows)
            if row.get("active", True) is True
        ]
        labelled_identity = kernel_datapack._identity
        kernel_datapack = replace(
            kernel_datapack,
            reactions=tuple(kernel_datapack.reactions[idx] for idx in active_indices),
            nu=kernel_datapack.nu[:, active_indices],
            A=kernel_datapack.A[active_indices],
            B=kernel_datapack.B[active_indices],
            domains=tuple(kernel_datapack.domains[idx] for idx in active_indices),
            paper_domains=tuple(
                kernel_datapack.paper_domains[idx] for idx in active_indices
            ),
        )
        for array_name in ("nu", "A", "B"):
            getattr(kernel_datapack, array_name).setflags(write=False)
        # The digest identifies the complete source manifest; the loaded
        # coverage map must describe the same active species as the arrays.
        active_species = set(kernel_datapack.parent_oxides) | set(
            kernel_datapack.reactions
        )
        active_coverage = {
            name: label
            for name, label in labelled_identity.coverage.items()
            if name in active_species
        }
        binding_manifest = _KernelBindingManifest(
            binding_manifest,
            content_digest=_published_datapack_manifest_hash(
                _kernel_datapack_binding_payload(
                    kernel_datapack,
                    model_id=model_id,
                    coverage=active_coverage,
                )
            ),
        )
        kernel_datapack = _label_loaded_datapack(
            kernel_datapack,
            model_id=model_id,
            coverage=active_coverage,
            published_manifest_sha256=published_manifest_sha256,
            binding_digest=binding_digest,
            binding_manifest=binding_manifest,
        )

    species_names = parents + tuple(kernel_datapack.reactions)
    excess_gibbs_terms = (
        _parse_excess_gibbs_terms(data["excess_gibbs"], parents, species_names)
        if has_excess_gibbs
        else ()
    )

    return ImccLoadedDatapack(
        kernel_datapack=kernel_datapack,
        version=version,
        parent_oxides=parents,
        domain_basis=tuple(domain_basis[idx] for idx in active_indices),
        extension_parents=extension_parents,
        extension_species=extension_species,
        inactive_rows=inactive_rows,
        excess_gibbs_terms=excess_gibbs_terms,
        _inactive_row_details=inactive_row_details,
        _row_source_refs={
            str(row["complex"]): tuple(
                ref for ref in (row.get("source_refs") or ())
                if isinstance(ref, str)
            )
            for row in all_rows
        },
        _feo_liquid_candidate=(
            MappingProxyType(dict(data["feo_liquid_candidate"]))
            if isinstance(data.get("feo_liquid_candidate"), dict)
            else data.get("feo_liquid_candidate", _FEO_LIQUID_CANDIDATE_ABSENT)
        ),
        _d066_core_row_digest=(
            _d066_core_content_digests(data)[0]
            if model_id in {
                _D066_MODEL_ID, _SR_CANDIDATE_MODEL_ID,
                _P2O5_CANDIDATE_MODEL_ID,
            }
            else None
        ),
        _p2o5_channel_status=(
            data.get("candidate_provenance", {}).get("p_channel_status")
            if isinstance(data.get("candidate_provenance"), dict)
            else None
        ),
    )


def _amount_as_float(value: Any, label: str) -> float:
    """Convert one supplied amount, refusing a non-numeric value as invalid input.

    A bare float() here would raise an untyped ValueError or TypeError for
    "abc" or None, so a caller would get a crash instead of a refusal that
    names the bad entry.
    """
    if not is_declared_real_scalar(value, allow_numeric_str=True):
        raise ImccCompositionIncompleteError(
            f"{label} is not a number: {value!r}"
        )
    try:
        return float(value)
    except (TypeError, ValueError):
        raise ImccCompositionIncompleteError(
            f"{label} is not a number: {value!r}"
        ) from None
    except OverflowError:
        # An int beyond float range (e.g. 10**400). The value is not echoed:
        # its repr can run to hundreds of digits.
        raise ImccCompositionIncompleteError(
            f"{label} is too large to represent as a float"
        ) from None


def _sp_extension_refusal(component_names: Sequence[str]) -> ImccSPComponentRequiresExtensionError:
    names = ", ".join(sorted(component_names)) or "S/P EXT component(s)"
    return ImccSPComponentRequiresExtensionError(
        f"{names} belong to the S/P EXT component class; unlock only with "
        "an extension pack with model_id='IMCC-SF04-EXT' or "
        "model_id='IMCC-SF04-D066' and enable_sp_extension=True. Plain core "
        "packs intentionally exclude S/P speciation."
    )


def _with_mno_associations(
    melt_pack: ImccLoadedDatapack,
    redox_pack: Any,
    temperature_K: float,
) -> ImccDatapack:
    """Build a solve-local D066 input with the selected pack's Mn rows."""
    from openimcc.redox_pack import RedoxInputError, reaction_gibbs_j_mol

    if (
        melt_pack.model_id != "IMCC-SF04-D066"
        or melt_pack.version != DEFAULT_D066_VERSION
    ):
        d066_v4 = load_datapack()
        candidate_compatible = (
            tuple(melt_pack.parent_oxides[:8]) == tuple(d066_v4.parent_oxides)
            and _d066_core_liquid_standards_digest(melt_pack)
            == _d066_core_liquid_standards_digest(d066_v4)
        )
        if not candidate_compatible:
            raise RedoxInputError(
                "Mn associations require a D066 v4 parent-oxide prefix and "
                "matching existing-parent liquid standards"
            )

    registry = {
        str(parent["parent_oxide"]): parent
        for parent in redox_pack.parents
    }
    rows = tuple(
        row for row in redox_pack.rows
        if row.get("role") == "complex" and "MnO(l)" in row.get("nu", {})
    )
    if not rows:
        raise RedoxInputError(
            f"redox pack {redox_pack.version} has no Mn association rows"
        )

    base = melt_pack.kernel_datapack
    base_parents = tuple(base.parent_oxides)
    parent_names = (*base_parents, "MnO")
    if len(set(parent_names)) != len(parent_names):
        raise RedoxInputError("D066 already contains an MnO parent")

    parent_standards: dict[str, str] = {}
    for name in parent_names:
        redox_name = f"{name}(l)"
        record = registry.get(redox_name)
        if record is None:
            if name == "MnO":
                raise RedoxInputError(
                    f"redox pack {redox_pack.version} has no MnO(l) parent standard"
                )
            continue
        standard = str(record.get("parent_standard_state", ""))
        expected = (
            "liquid oxide"
            if name in _EXPECTED_PARENT_OXIDES
            else f"pure liquid {name} at 1 bar"
        )
        if standard != expected:
            raise RedoxInputError(
                f"redox parent {redox_name} uses unsupported standard "
                f"{standard!r}; expected {expected!r}"
            )
        parent_standards[name] = standard

    # D066 v4's SiO2 parent uses the measured Richet liquid reference on its
    # retained JANAF fusion anchor. The redox rows use that same piecewise
    # SiO2(l) function; Al2O3(l) is the liquid-oxide reference in both models,
    # and MnO(l) is introduced with its declared pure-liquid standard.
    # Therefore each reaction Gibbs value is already on the D066 parent
    # standards; log10(K) = -ΔG°/(R T ln 10) is exact at this evaluation T.
    # ΔG° is J/mol, R is J/(mol K), and T is K, so log10(K) is dimensionless.
    # Sanity: a stable associated product has negative ΔG° and therefore K > 1.
    row_vectors: list[np.ndarray] = []
    log10_k: list[float] = []
    domains: list[tuple[float, float]] = []
    names: list[str] = []
    coverage = dict(base.coverage)
    species = redox_pack.content["thermo_species"]
    for row in rows:
        name = str(row["complex"])
        if name in base.reactions or name in names or name in parent_names:
            raise RedoxInputError(f"duplicate Mn association species {name!r}")
        if row.get("composition_coefficients") is not None or row.get(
            "composition_term"
        ) is not None:
            raise RedoxInputError(
                f"Mn association {name} has no fixed standard Gibbs reaction"
            )
        vector = np.zeros(len(parent_names), dtype=float)
        for raw_parent, amount in row["nu"].items():
            parent = str(raw_parent).removesuffix("(l)")
            if parent not in parent_names:
                raise RedoxInputError(
                    f"Mn association {name} references unsupported parent "
                    f"{raw_parent!r}"
                )
            if parent != "MnO" and parent not in parent_standards:
                raise RedoxInputError(
                    f"redox pack does not declare the liquid standard for "
                    f"{raw_parent}"
                )
            vector[parent_names.index(parent)] = float(amount)
        row_vectors.append(vector)
        delta_g = reaction_gibbs_j_mol(
            redox_pack,
            row,
            temperature_K,
            allow_extrapolation=True,
        )
        log10_k.append(
            -delta_g / (_R_J_MOL_K * temperature_K * math.log(10.0))
        )
        # This in-memory A + B/T row is exact only at the temperature being
        # evaluated, so its solver domain is that single point. The source
        # row's evidence interval is retained in the selected redox pack and
        # used to mark the returned result as extrapolated below.
        # At 1800 K this is a point domain (1800, 1800); evaluate() sets
        # extrapolated=True from the source row's redox evidence interval.
        domains.append((temperature_K, temperature_K))
        names.append(name)
        record = species.get(name, {})
        provenance = record.get("provenance", {})
        coverage[name] = str(
            provenance.get("source") or row.get("provenance", {}).get("source")
            or f"openimcc redox pack {redox_pack.version}"
        )

    mno_record = species.get("MnO(l)", {})
    mno_source = mno_record.get("provenance", {}).get("source")
    coverage["MnO"] = str(mno_source or f"openimcc redox pack {redox_pack.version}")
    base_nu = np.vstack((base.nu, np.zeros((1, base.n_complexes))))
    augmented_nu = np.column_stack((base_nu, np.column_stack(row_vectors)))
    runtime = ImccDatapack(
        reactions=(*base.reactions, *names),
        nu=augmented_nu,
        A=np.concatenate((base.A, np.asarray(log10_k, dtype=float))),
        B=np.concatenate((base.B, np.zeros(len(rows), dtype=float))),
        domains=(*base.domains, *domains),
        paper_domains=(*base.paper_domains, *((None,) * len(rows))),
        version=base.version,
        parent_oxides=parent_names,
        mqm_candidate=base.mqm_candidate,
    )
    return label_research_datapack(
        runtime,
        model_id=base.model_id,
        coverage=coverage,
    )


def evaluate(
    composition: Mapping[str, float] | Sequence[float],
    T_K: float,
    pack: ImccLoadedDatapack | ImccDatapack | None = None,
    *,
    profile: str | Profile | None = None,
    basis: float | None = None,
    basis_type: str = "mol",
    extra_mol: Mapping[str, float] | None = None,
    enable_sp_extension: bool = False,
    allow_extrapolation: bool = True,
    allow_out_of_envelope: bool = True,
    tol: float = 1.0e-12,
    max_iter: int = 100,
    y_init: Sequence[float] | None = None,
) -> ImccResult:
    """Caller-facing IMCC-SF04 evaluation.

    Accepts a composition on either a mol or wt basis with a declared basis.
    Converts wt-to-mol before any cache boundary, validates the FeO-equivalent
    contract, and delegates to the kernel.

    Parameters
    ----------
    composition:
        Dict keyed by parent-oxide name, or a numeric vector aligned with the
        pack's parent oxides.
    T_K:
        Temperature in Kelvin.
    pack:
        Loaded datapack, or a raw kernel datapack labelled by
        ``label_research_datapack()``. If omitted, the packaged
        D066 primary datapack is used. Unlabelled raw packs are refused.
    basis:
        Declared normalization basis in the same units as ``basis_type``. If
        ``None``, the composition sum is used.
    basis_type:
        ``"mol"`` or ``"wt"``.
    extra_mol:
        Additional components in mol (e.g. Tier-B/C screens). Positive Fe2O3
        raises ``ImccFerricInputUnsupportedError``; other positives outside the
        parent basis raise ``ImccComponentOutsideDomainError``.
    enable_sp_extension:
        Explicitly enable S and P2O5 parents in an extension pack.
        The flag alone never widens a plain ``IMCC-SF04`` pack.
    allow_extrapolation:
        If ``True`` (default), evaluate outside declared T domains and mark
        the result as extrapolated. If ``False``, refuse when an active
        complex is outside its declared range.
    allow_out_of_envelope:
        If ``True`` (default), evaluate a finite full-basis composition
        outside the validated Tier-A composition envelope, marking it
        ``outside_validated`` and recording unquantified envelope uncertainty.
        If ``False``, refuse that composition. Sparse inputs using only a
        subset of the canonical eight oxides remain evaluated by default.
    tol:
        Positive, dimensionless maximum relative parent-inventory error
        accepted at the kernel's final certificate. For each positive parent,
        the checked error is ``(a_i + sum_j(nu_ij*g_j)) / (D*X_i) - 1`` and
        its absolute value must be at most ``tol``. The established cold-start
        least-squares path still uses an absolute balance-residual stopping
        norm; parent-scaled recovery paths use ``||f/X||_inf``. Those internal
        stopping norms are distinct from the final certificate.
    max_iter:
        Newton iteration ceiling passed to the kernel.
    y_init:
        Optional finite vector of natural-log free-parent fractions in the
        order of positive-mole parents in the input and datapack. This is the
        kernel's `y` vector; pass the previous result's active entries after
        taking their natural logs to continue a time-stepped solve.
    profile:
        Optional named profile (``"openimcc"``, ``"published"``,
        ``"sr-candidate"``, ``"sr-candidate-v1"``, ``"p2o5-candidate"``,
        ``"cao-aluminate-candidate"``, ``"casio3-hess-candidate"``,
        ``"silicate-candidate"``,
        ``"mgsio-candidate"``, ``"mqm-candidate"``,
        ``"mqm-candidate-v2"``, ``"mqm-candidate-v3"``, or
        ``"mqm-candidate-v4"``), or a loaded
        :class:`openimcc.profiles.Profile`.
        It cannot be combined with ``pack``.

    Returns
    -------
    ImccResult
        Kernel result with the adapter's label block installed.
    """
    default_packs = pack is None and profile is None
    requested_basis = basis
    profile_name = None
    selected_profile = None
    if profile is not None:
        from openimcc.profiles import (
            ProfileConflictError,
            ProfileRedoxUnavailableError,
            _resolve_profile,
        )

        if pack is not None:
            raise ProfileConflictError(
                "profile cannot be combined with an explicit melt pack"
            )
        selected_profile = _resolve_profile(profile)
        pack = selected_profile.melt_pack
        profile_name = selected_profile.name
    elif pack is None:
        pack = load_datapack()

    if (
        isinstance(pack, ImccDatapack)
        and pack.model_id == _EXCESS_GIBBS_MODEL_ID
    ):
        raise ImccUnprovenDatapackError(
            "a bare excess-Gibbs candidate kernel omits interaction metadata; "
            "pass the loaded wrapper returned by load_datapack()"
        )
    if isinstance(pack, ImccDatapack) and pack.mqm_candidate is not None:
        raise ImccMQMCandidateKernelRequiresAdapterError(
            "a bare MQM candidate kernel omits loaded-pack provenance; pass the "
            "loaded wrapper returned by load_datapack()"
        )

    # Resolve the kernel datapack and metadata.
    if isinstance(pack, ImccLoadedDatapack):
        kernel_pack = pack.kernel_datapack
        parent_oxides = pack.parent_oxides
        extension_parents = tuple(pack.extension_parents)
        inactive_rows = pack.inactive_rows
        inactive_row_details = pack._inactive_row_details
        excess_gibbs_terms = pack.excess_gibbs_terms
    else:
        kernel_pack = pack
        parent_oxides = pack.parent_oxides
        extension_parents = tuple(
            name for name in _SP_EXTENSION_PARENTS if name in parent_oxides
        )
        inactive_rows = ()
        inactive_row_details = ()
        excess_gibbs_terms = ()

    binding_digest = kernel_pack.binding_digest
    if binding_digest is None:
        raise ImccUnprovenDatapackError(
            "raw ImccDatapack has no proven identity; load a frozen JSON pack "
            "with load_datapack() or apply explicit non-published provenance "
            "with label_research_datapack()"
        )

    pack_version = kernel_pack.version
    model_id = kernel_pack.model_id

    if isinstance(composition, Mapping):
        for name, raw in composition.items():
            if not np.isfinite(_amount_as_float(raw, f"composition value for {name}")):
                raise ImccCompositionIncompleteError(
                    "composition contains non-finite values"
                )
    if extra_mol:
        for species, mol in extra_mol.items():
            value = _amount_as_float(mol, f"extra component {species}")
            if not np.isfinite(value):
                raise ImccCompositionIncompleteError(
                    f"extra component {species} has non-finite moles {value}"
                )
    supplied_sp_names: set[str] = set()
    if isinstance(composition, Mapping):
        supplied_sp_names.update(
            name for name in _SP_EXTENSION_PARENTS
            if float(composition.get(name, 0.0)) != 0.0
            and trace_component_rule(name) is None
        )
    elif (
        model_id not in {_SR_CANDIDATE_MODEL_ID, _P2O5_CANDIDATE_MODEL_ID}
        and len(composition) > len(_EXPECTED_PARENT_OXIDES)
    ):
        supplied_sp_names.update(_SP_EXTENSION_PARENTS)
    if extra_mol:
        supplied_sp_names.update(
            name for name in _SP_EXTENSION_PARENTS
            if float(extra_mol.get(name, 0.0)) != 0.0
        )

    if extension_parents:
        if not enable_sp_extension:
            raise _sp_extension_refusal(extension_parents)
    elif enable_sp_extension or supplied_sp_names:
        raise _sp_extension_refusal(supplied_sp_names)

    if basis_type not in ("mol", "wt"):
        raise ImccCompositionIncompleteError(
            f"basis_type must be 'mol' or 'wt', got {basis_type!r}"
        )

    # Normalize composition to a numeric vector aligned with parent_oxides.
    if isinstance(composition, Mapping):
        # Ferric refusal at the adapter boundary (FeO-equivalent contract).
        if "Fe2O3" in composition and composition["Fe2O3"] != 0:
            raise ImccFerricInputUnsupportedError(
                "Fe2O3 input is unsupported; convert to FeO under the "
                "caller's redox model before calling IMCC-SF04"
            )
        unknown = set(composition.keys()) - set(parent_oxides)
        unsupported = {
            name for name in unknown if trace_component_rule(name) is None
        }
        if unsupported:
            raise ImccComponentOutsideDomainError(
                f"component(s) outside IMCC-SF04 domain: {sorted(unknown)}"
            )
        trace_amounts_raw = {
            name: _amount_as_float(composition[name], f"composition value for {name}")
            for name in sorted(unknown)
            if trace_component_rule(name) is not None
        }
        if any(amount < 0.0 for amount in trace_amounts_raw.values()):
            raise ImccCompositionIncompleteError(
                "composition contains negative values"
            )
        vector = np.array(
            [float(composition.get(name, 0.0)) for name in parent_oxides],
            dtype=float,
        )
    else:
        raw_vector = np.asarray(composition, dtype=object)
        if raw_vector.ndim != 1:
            raise ImccCompositionIncompleteError(
                "composition vector must be 1-D"
            )
        if raw_vector.shape[0] != len(parent_oxides):
            if raw_vector.shape[0] > len(parent_oxides):
                raise ImccComponentOutsideDomainError(
                    f"composition vector length {raw_vector.shape[0]} exceeds "
                    f"the {len(parent_oxides)}-oxide basis"
                )
            raise ImccCompositionIncompleteError(
                f"composition vector length {raw_vector.shape[0]} does not match "
                f"the {len(parent_oxides)}-oxide basis"
            )
        vector = np.asarray(
            [
                _amount_as_float(value, f"composition value at index {index}")
                for index, value in enumerate(raw_vector)
            ],
            dtype=float,
        )
        trace_amounts_raw = {}

    if not np.all(np.isfinite(vector)):
        raise ImccCompositionIncompleteError(
            "composition contains non-finite values"
        )
    if np.any(vector < 0.0):
        raise ImccCompositionIncompleteError(
            "composition contains negative values"
        )

    # Finite entries can overflow this preliminary sum; <= 0 below does not
    # reject +inf. Mole-basis overflow is rejected later by
    # kernel.solve_imcc_sf04's finite parent-mole-total check; wt input replaces
    # this total with the converted mole sum below.
    with np.errstate(over="ignore"):
        total = float(vector.sum())
        if trace_amounts_raw:
            total = float(
                np.asarray(
                    (*vector.tolist(), *trace_amounts_raw.values()), dtype=float
                ).sum()
            )
    if total <= 0.0:
        raise ImccCompositionIncompleteError("composition total is zero")

    if basis is None:
        basis = total
    else:
        basis = _amount_as_float(basis, "declared basis")
        # nan and inf both pass a bare `<= 0.0` (IEEE 754); see the matching
        # guard in kernel.solve_imcc_sf04.
        if not np.isfinite(basis) or basis <= 0.0:
            raise ImccCompositionIncompleteError(
                f"declared basis must be a positive finite number, got {basis}"
            )
        if abs(total - basis) > 1.0e-6 * basis:
            raise ImccCompositionIncompleteError(
                f"composition sum {total:.12g} does not match declared basis "
                f"{basis:.12g} within 1e-6 relative"
            )

    # Convert wt to mol before the cache boundary (E8).
    trace_moles: dict[str, float] = {}
    if basis_type == "wt":
        if trace_amounts_raw:
            trace_moles = {
                name: amount / trace_component_rule(name).molar_mass_g_mol
                for name, amount in trace_amounts_raw.items()
            }
        vector = _wt_to_mol(vector, parent_oxides)
        basis = float(vector.sum())
    elif trace_amounts_raw:
        trace_moles = dict(trace_amounts_raw)
        basis = float(vector.sum())

    trace_fractions: dict[str, float] = {}
    unmodelled_trace_fractions: dict[str, float] = {}
    trace_fraction_outside_dilute_calibration = False
    if trace_moles:
        # Threshold fractions use the complete supplied mixture. Formula-unit
        # moles divided by total formula-unit moles are dimensionless and tend
        # to zero with the trace loading.
        total_component_moles = math.fsum((float(vector.sum()), *trace_moles.values()))
        if not math.isfinite(total_component_moles) or total_component_moles <= 0.0:
            raise ImccCompositionIncompleteError("composition total is zero")
        trace_fractions = {
            name: amount / total_component_moles
            for name, amount in trace_moles.items()
            if amount > 0.0
        }
        unmodelled_trace_fractions = {
            name: amount
            for name, amount in trace_fractions.items()
            if not trace_component_rule(name).full_component
        }
        # These cutoffs delimit the calibrated dilute envelope; they no longer
        # prevent solving compositions whose registered trace laws stay finite.
        trace_fraction_outside_dilute_calibration = any(
            amount > _TRACE_COMPONENT_MAX_MOLE_FRACTION * (1.0 + 1.0e-12)
            for amount in unmodelled_trace_fractions.values()
        ) or math.fsum(unmodelled_trace_fractions.values()) > (
            _TRACE_COMPONENT_MAX_TOTAL_MOLE_FRACTION
        ) * (
            1.0 + 1.0e-12
        )

    # X_Me2O = (n_Na2O + n_K2O) / sum(n_oxide) over the selected pack's
    # non-extension parent vector. Treat the boundary as inclusive within a
    # 1e-5 relative comparison slack; decimal
    # wt% input for a printed X=0.5 can
    # arrive a few ppm above the ideal ratio after conversion. The 1e-5
    # cutoff accepts the measured 3.947e-6 rounding residual while still
    # marking a composition at X=0.50001 outside the validated envelope.
    alkali_mol = sum(
        float(vector[parent_oxides.index(name)])
        for name in ("Na2O", "K2O")
        if name in parent_oxides
    )
    envelope_parent_oxides = tuple(
        name for name in parent_oxides if name not in extension_parents
    )
    canonical_oxide_mol = sum(
        float(vector[parent_oxides.index(name)])
        for name in envelope_parent_oxides
    )
    if canonical_oxide_mol <= 0.0:
        raise ImccCompositionIncompleteError(
            "candidate parent-oxide composition total is zero"
            if model_id in {_SR_CANDIDATE_MODEL_ID, _P2O5_CANDIDATE_MODEL_ID}
            else "canonical 8-oxide composition total is zero"
        )
    x_me2o = alkali_mol / canonical_oxide_mol
    outside_validated_envelope = x_me2o > 0.5 * (1.0 + _ENVELOPE_RELATIVE_SLACK)
    present_default_basis_oxides = sum(
        name in parent_oxides
        and float(vector[parent_oxides.index(name)]) > 0.0
        for name in _EXPECTED_PARENT_OXIDES
    )
    has_active_nondefault_parent = any(
        name not in _EXPECTED_PARENT_OXIDES
        and float(vector[parent_oxides.index(name)]) > 0.0
        for name in parent_oxides
    )
    # Preserve the opt-out refusal for full-basis analyses, extension parents,
    # other nondefault parents, trace components, and the nonconvex MQM
    # candidate. A sparse subset of the ordinary eight-oxide basis can be
    # solved under either setting.
    sparse_in_basis = (
        present_default_basis_oxides < len(_EXPECTED_PARENT_OXIDES)
        and not has_active_nondefault_parent
        and not trace_moles
        and kernel_pack.mqm_candidate is None
    )
    if (
        outside_validated_envelope
        and not sparse_in_basis
        and not allow_out_of_envelope
    ):
        raise ImccCompositionOutsideValidatedEnvelopeError(
            f"X_Me2O={x_me2o:.12g} exceeds validated bound 0.5"
        )

    mno_joint_model = False
    mno_redox_pack = None
    if trace_moles.get("MnO", 0.0) > 0.0:
        if any(term.active for term in excess_gibbs_terms):
            from openimcc.redox import RedoxExcessGibbsUnsupportedError

            raise RedoxExcessGibbsUnsupportedError(
                "redox evaluation does not support melt packs with active "
                "excess-Gibbs terms"
            )

        from openimcc.redox_pack import RedoxInputError, load_redox_pack

        if not isinstance(pack, ImccLoadedDatapack):
            raise RedoxInputError(
                "Mn associates require a loaded D066 v4 melt datapack"
            )
        if selected_profile is None:
            mno_redox_pack = load_redox_pack()
        elif selected_profile.redox_pack_path is None:
            from openimcc.profiles import ProfileRedoxUnavailableError

            raise ProfileRedoxUnavailableError(
                "the SF04 publication has no redox model; use "
                "profile='openimcc' or pass explicit packs"
            )
        else:
            mno_redox_pack = selected_profile.redox_pack

        try:
            mno_temperature = float(T_K)
        except (OverflowError, TypeError, ValueError):
            mno_temperature = float("nan")
        if not math.isfinite(mno_temperature) or mno_temperature <= 0.0:
            # Let the kernel return its established typed temperature refusal.
            # This placeholder is never solved or returned.
            mno_temperature = 1800.0
        kernel_pack = _with_mno_associations(
            pack, mno_redox_pack, mno_temperature
        )
        parent_oxides = tuple(kernel_pack.parent_oxides)
        vector = np.append(vector, float(trace_moles["MnO"]))
        basis = float(vector.sum())
        mno_joint_model = True

    _require_mqm_candidate_scope(
        parent_oxides, vector, kernel_pack.mqm_candidate
    )

    species_pair_W = None
    try:
        species_temperature = float(T_K)
    except (OverflowError, TypeError, ValueError):
        species_temperature = float("nan")
    if math.isfinite(species_temperature):
        species_pair_W = _species_pair_interaction_matrix(
            tuple(parent_oxides) + tuple(kernel_pack.reactions),
            species_temperature,
            excess_gibbs_terms,
        )

    try:
        result, _continuation_y = _solve_imcc_sf04_with_seed(
            vector,
            T_K,
            kernel_pack,
            basis=basis,
            extra_mol=extra_mol,
            allow_extrapolation=allow_extrapolation,
            tol=tol,
            max_iter=max_iter,
            y_init=y_init,
            species_pair_W=species_pair_W,
        )
    except ImccNonconvergenceError as cold_error:
        positive = np.flatnonzero(vector > 0.0)
        if positive.size == 0:
            raise
        trace_index = int(positive[np.argmin(vector[positive])])
        total_moles = float(vector.sum())
        trace_fraction = float(vector[trace_index] / total_moles)
        floor_fraction = 1.0e-3
        recovered = False
        trace_stages = 0
        recovery_attempts: list[dict[str, Any]] = []

        def record_recovery_failure(
            route: str, stage: int | str, error: ImccNonconvergenceError
        ) -> None:
            recovery_attempts.append(
                {
                    "route": route,
                    "stage": stage,
                    "message": str(error),
                    "diagnostics": {
                        key: value
                        for key, value in error.diagnostics.items()
                        if key != "final_y"
                    },
                }
            )

        if trace_fraction < floor_fraction:
            # The depletion sweep found failures down to 1e-12 of total; a
            # 1e-3 floor clears the observed ill-conditioned 1e-4 boundary.
            # Seven log-spaced stages span at most 1.5 decades per step.
            floor_moles = floor_fraction * total_moles
            stage_moles = np.geomspace(floor_moles, vector[trace_index], 7)
            y_stage = None
            last_success_y = None
            # The loop variable must not reuse the name trace_moles: that
            # mapping holds the trace-oxide moles and is read again after
            # the solve, when trace activities are resolved.
            for stage_number, stage_amount in enumerate(stage_moles, start=1):
                trace_stages = stage_number
                staged_vector = vector.copy()
                final_stage = stage_number == len(stage_moles)
                staged_vector[trace_index] = (
                    vector[trace_index] if final_stage else float(stage_amount)
                )
                stage_basis = basis if final_stage else float(staged_vector.sum())
                try:
                    result, continuation_y = _solve_imcc_sf04_with_seed(
                        staged_vector,
                        T_K,
                        kernel_pack,
                        basis=stage_basis,
                        extra_mol=extra_mol,
                        allow_extrapolation=allow_extrapolation,
                        tol=tol,
                        max_iter=max_iter,
                        y_init=y_stage,
                        species_pair_W=species_pair_W,
                        confirm_full_liquid_tpd=final_stage,
                    )
                except ImccNonconvergenceError as stage_error:
                    record_recovery_failure("trace", stage_number, stage_error)
                    candidate = np.asarray(
                        stage_error.diagnostics.get("final_y", ()), dtype=float
                    )
                    active_count = int(np.count_nonzero(vector > 0.0))
                    if (
                        candidate.ndim == 1
                        and candidate.size == active_count
                        and np.all(np.isfinite(candidate))
                    ):
                        y_stage = candidate
                        continue
                    break
                # Keep the pre-certification solver iterate as the walk seed:
                # using the refined root made one low-temperature trace refuse
                # and changed another case's solver path.
                y_stage = np.log(np.exp(continuation_y))
                last_success_y = y_stage.copy()
                if final_stage:
                    result = replace(
                        result,
                        convergence=replace(
                            result.convergence,
                            solver_path="composition-continuation",
                            continuation_stages=stage_number,
                        ),
                    )
                    recovered = True
                    break

            if not recovered and last_success_y is not None:
                # A failed later stage can leave a poor `final_y` even though
                # an earlier stage converged on the connected branch. Insert
                # a trace anchor at 1e-11 before returning to the true vector;
                # the fraction is dimensionless and sits one decade above the
                # sweep's 1e-12 lower end. At or below the anchor, retry the
                # true vector directly from the last continuation start.
                bridge_fraction = min(trace_fraction, 1.0e-11)
                bridge_vector = vector.copy()
                bridge_vector[trace_index] = bridge_fraction * total_moles
                bridge_is_input = bridge_fraction == trace_fraction
                try:
                    bridge_result, bridge_y = _solve_imcc_sf04_with_seed(
                        bridge_vector,
                        T_K,
                        kernel_pack,
                        basis=(
                            basis if bridge_is_input
                            else float(bridge_vector.sum())
                        ),
                        extra_mol=extra_mol,
                        allow_extrapolation=allow_extrapolation,
                        tol=tol,
                        max_iter=max_iter,
                        y_init=last_success_y,
                        species_pair_W=species_pair_W,
                        confirm_full_liquid_tpd=bridge_is_input,
                    )
                except ImccNonconvergenceError as bridge_error:
                    record_recovery_failure("trace_bridge", "anchor", bridge_error)
                else:
                    result = bridge_result
                    if not bridge_is_input:
                        # Preserve the pre-certification bridge seed for the
                        # same established continuation basin.
                        bridge_y = np.log(np.exp(bridge_y))
                        try:
                            result, _continuation_y = _solve_imcc_sf04_with_seed(
                                vector,
                                T_K,
                                kernel_pack,
                                basis=basis,
                                extra_mol=extra_mol,
                                allow_extrapolation=allow_extrapolation,
                                tol=tol,
                                max_iter=max_iter,
                                y_init=bridge_y,
                                species_pair_W=species_pair_W,
                            )
                        except ImccNonconvergenceError as retry_error:
                            record_recovery_failure(
                                "trace_bridge", "input_retry", retry_error
                            )
                            result = None
                    if result is not None:
                        retry_stages = 1 if bridge_is_input else 2
                        result = replace(
                            result,
                            convergence=replace(
                                result.convergence,
                                solver_path="composition-continuation",
                                continuation_stages=trace_stages + retry_stages,
                            ),
                        )
                        recovered = True

        if not recovered:
            # A failed trace walk can still start outside the selected basin.
            # Raising SiO2 moves the analytical composition toward a nearby
            # well-conditioned silicate root; geometric factors interpolate
            # that root back to the requested vector. The factors are
            # dimensionless, the basis is recomputed at each intermediate
            # composition, and the final factor 1 restores the exact input.
            silica_index = (
                parent_oxides.index("SiO2") if "SiO2" in parent_oxides else None
            )
            if silica_index is not None and vector[silica_index] > 0.0:
                y_stage = None
                silica_factors = (10.0, 8.0, 6.0, 4.0, 2.0, 1.0)
                for silica_stage, factor in enumerate(silica_factors, start=1):
                    silica_vector = vector.copy()
                    silica_vector[silica_index] *= factor
                    final_stage = silica_stage == len(silica_factors)
                    stage_basis = basis if final_stage else float(silica_vector.sum())
                    try:
                        result, continuation_y = _solve_imcc_sf04_with_seed(
                            silica_vector,
                            T_K,
                            kernel_pack,
                            basis=stage_basis,
                            extra_mol=extra_mol,
                            allow_extrapolation=allow_extrapolation,
                            tol=tol,
                            max_iter=max_iter,
                            y_init=y_stage,
                            species_pair_W=species_pair_W,
                            confirm_full_liquid_tpd=final_stage,
                        )
                    except ImccMQMCandidateNonconvexError:
                        if final_stage:
                            raise
                        # This diagnostic belongs to a silica-enriched
                        # intermediate feed, so continue instead of reporting
                        # it as the requested composition's stability result.
                        continue
                    except ImccNonconvergenceError as silica_error:
                        record_recovery_failure(
                            "silica", silica_stage, silica_error
                        )
                        candidate = np.asarray(
                            silica_error.diagnostics.get("final_y", ()), dtype=float
                        )
                        active_count = int(np.count_nonzero(vector > 0.0))
                        if (
                            candidate.ndim == 1
                            and candidate.size == active_count
                            and np.all(np.isfinite(candidate))
                        ):
                            y_stage = candidate
                            continue
                        break
                    # Intermediate roots only seed the walk; the exact-feed
                    # stage performs the stability check.
                    y_stage = np.log(np.exp(continuation_y))
                    if final_stage:
                        result = replace(
                            result,
                            convergence=replace(
                                result.convergence,
                                solver_path="composition-continuation",
                                continuation_stages=trace_stages + silica_stage,
                            ),
                        )
                        recovered = True
                        break

        if not recovered:
            active_parent = vector > 0.0
            inactive_complex = np.any(
                (kernel_pack.nu > 0.0) & (~active_parent[:, None]), axis=0
            )
            active_domains = [
                domain
                for domain, inactive in zip(
                    kernel_pack.domains, inactive_complex, strict=True
                )
                if not inactive
            ]
            if active_domains:
                shared_lower = max(domain[0] for domain in active_domains)
                shared_upper = min(domain[1] for domain in active_domains)
                # Start 10 K above the highest active-row lower edge. This
                # margin keeps the start strictly inside the common domain;
                # the one linear interval to T_K avoids extra failed solves.
                start_temperature = shared_lower + 10.0
                if (
                    shared_lower < start_temperature <= shared_upper
                    and T_K < start_temperature
                ):
                    try:
                        warm_composition = (
                            dict(zip(parent_oxides, vector, strict=True))
                            if mno_joint_model
                            else vector
                        )
                        warm_result = evaluate(
                            warm_composition,
                            start_temperature,
                            pack=None if selected_profile is not None else pack,
                            profile=selected_profile,
                            basis=basis,
                            basis_type="mol",
                            extra_mol=extra_mol,
                            enable_sp_extension=enable_sp_extension,
                            allow_extrapolation=allow_extrapolation,
                            allow_out_of_envelope=allow_out_of_envelope,
                            tol=tol,
                            max_iter=max_iter,
                            y_init=y_init,
                        )
                        warm_y = np.log(
                            warm_result.parent_x_star[active_parent]
                        )
                        result, _continuation_y = _solve_imcc_sf04_with_seed(
                            vector,
                            T_K,
                            kernel_pack,
                            basis=basis,
                            extra_mol=extra_mol,
                            allow_extrapolation=allow_extrapolation,
                            tol=tol,
                            max_iter=max_iter,
                            y_init=warm_y,
                            relative_recovery=True,
                            species_pair_W=species_pair_W,
                        )
                    except ImccRefusal as temperature_error:
                        if isinstance(temperature_error, ImccNonconvergenceError):
                            record_recovery_failure(
                                "temperature", "warm_start", temperature_error
                            )
                    else:
                        result = replace(
                            result,
                            convergence=replace(
                                result.convergence,
                                solver_path="temperature-continuation",
                                continuation_stages=(
                                    warm_result.convergence.continuation_stages
                                    + 1
                                ),
                            ),
                        )
                        recovered = True

        if not recovered:
            # Earlier composition and temperature continuation stages preserve
            # their warm-started roots. If those all stall on a trace balance,
            # solve from log(x) with parent-scaled residuals; the kernel's
            # certificate still decides whether the candidate is returned.
            try:
                result, _continuation_y = _solve_imcc_sf04_with_seed(
                    vector,
                    T_K,
                    kernel_pack,
                    allow_extrapolation=allow_extrapolation,
                    basis=basis,
                    extra_mol=extra_mol,
                    tol=tol,
                    max_iter=max_iter,
                    relative_log_x_recovery=True,
                    species_pair_W=species_pair_W,
                )
            except ImccRefusal as relative_error:
                if isinstance(relative_error, ImccNonconvergenceError):
                    record_recovery_failure(
                        "relative_log_x", "requested_composition", relative_error
                    )
            else:
                recovered = True

        if not recovered:
            if recovery_attempts:
                cold_error.diagnostics["recovery_attempts"] = recovery_attempts
            raise cold_error from None

    complex_temperature_extrapolated = bool(result.extrapolated)
    mn_evidence_extrapolated = False
    if mno_joint_model:
        temperature = float(T_K)
        outside_mno_evidence = any(
            not float(row["T_domain_K"][0]) <= temperature
            <= float(row["T_domain_K"][1])
            for row in mno_redox_pack.rows
            if row.get("role") == "complex"
            and "MnO(l)" in row.get("nu", {})
            and all(
                float(vector[parent_oxides.index(
                    str(parent).removesuffix("(l)")
                )]) > 0.0
                for parent, amount in row["nu"].items()
                if float(amount) > 0.0
            )
        )
        if outside_mno_evidence:
            mn_evidence_extrapolated = True
            result = replace(result, extrapolated=True)

    active_excess_terms = tuple(term for term in excess_gibbs_terms if term.active)
    if excess_gibbs_terms:
        analytical_parent_terms = tuple(
            term for term in excess_gibbs_terms
            if term.basis == "analytical_parent"
        )
        species_pair_terms = tuple(
            term for term in excess_gibbs_terms if term.basis == "species_pair"
        )
        excess_gibbs_J, excess_enthalpy_J, parent_mu_excess = (
            _analytical_parent_excess_state(
                parent_oxides,
                vector,
                T_K,
                analytical_parent_terms,
            )
        )
        if species_pair_terms:
            species_total_moles = float(vector.sum()) / float(result.D)
            pair_gibbs, pair_enthalpy, species_mu_excess = (
                _species_pair_excess_state(
                    result.species_names,
                    result.species_x,
                    species_total_moles,
                    T_K,
                    species_pair_terms,
                )
            )
            excess_gibbs_J += pair_gibbs
            excess_enthalpy_J += pair_enthalpy
            parent_mu_excess = parent_mu_excess + species_mu_excess[
                :len(parent_oxides)
            ]

        # The analytical_parent correction depends only on conserved parent
        # inventories, so its reaction potential cancels. The species_pair
        # correction was already included in mass action and contributes its
        # parent partial potentials here, with activity kept distinct from x*.
        if np.any(parent_mu_excess[vector > 0.0] != 0.0):
            with np.errstate(over="ignore", under="ignore", invalid="ignore"):
                parent_activity = result.parent_x_star * np.exp(
                    parent_mu_excess / (_R_J_MOL_K * T_K)
                )
            parent_gamma = np.divide(
                parent_activity,
                result.parent_x,
                out=np.zeros_like(parent_activity),
                where=result.parent_x > 0.0,
            )
        else:
            parent_activity = result.parent_activity
            parent_gamma = result.parent_gamma
        result = replace(
            result,
            parent_activity=parent_activity,
            parent_gamma=parent_gamma,
            excess_gibbs_J=excess_gibbs_J,
            excess_enthalpy_J=excess_enthalpy_J,
        )

    if kernel_pack.mqm_candidate is not None:
        result = _mqm_candidate_excess_result(
            result,
            basis,
            float(result.temperature_K),
            kernel_pack.mqm_candidate,
        )

    # Build the caller-facing label block. The paper-window flag is computed
    # by the kernel from row metadata; the edge flag is computed from the
    # solved free-parent fraction, so neither condition is a hardcoded Na bound.
    identity: Mapping[str, str] = {
        "model_id": model_id,
        "datapack_version": pack_version,
        "binding_digest": binding_digest,
    }
    coverage: Mapping[str, str] = result.labels.coverage
    flags = list(result.labels.flags)
    if outside_validated_envelope and not sparse_in_basis:
        flags.append(
            f"composition-envelope-extrapolation: X_Me2O={x_me2o:.12g} "
            "exceeds the validated bound 0.5"
        )
    trace_notice: TraceComponentsOutsideMeltModelNotice | None = None
    trace_activity_flags: list[TraceActivityFlag] = []
    trace_major_flags: list[TraceMajorBiasFlag] = []
    trace_bias_estimate_dex = 0.0
    trace_bias_extrapolated = False
    trace_bias_has_uncalibrated_class = False
    if trace_fractions:
        redox_trace_oxides = tuple(
            oxide
            for oxide in trace_fractions
            if (rule := trace_component_rule(oxide)) is not None
            and rule.activity_model == "redox_associates"
            and not (mno_joint_model and oxide == "MnO")
        )
        trace_redox_pack = mno_redox_pack
        if redox_trace_oxides:
            if trace_redox_pack is None:
                if selected_profile is None:
                    from openimcc.redox_pack import load_redox_pack

                    trace_redox_pack = load_redox_pack()
                elif selected_profile.redox_pack_path is None:
                    raise ProfileRedoxUnavailableError(
                        "the SF04 publication has no redox model; use "
                        "profile='openimcc' or pass explicit packs"
                    )
                else:
                    trace_redox_pack = selected_profile.redox_pack
        composition_moles = {
            name: float(amount)
            for name, amount in zip(parent_oxides, vector, strict=True)
            if amount > 0.0
        }
        composition_moles.update({
            name: amount
            for name, amount in trace_moles.items()
            if not (mno_joint_model and name == "MnO")
        })
        trace_activity_estimates = {}
        memo = _TraceRedoxMemo(default_packs)
        for oxide, x_trace in trace_fractions.items():
            if mno_joint_model and oxide == "MnO":
                continue
            estimate, _redox_result, _redox_state = _resolve_trace_activity(
                oxide,
                x_trace,
                composition_moles,
                float(T_K),
                melt_pack=pack,
                loaded_redox_pack=trace_redox_pack,
                memo=memo,
            )
            trace_activity_estimates[oxide] = estimate
        if trace_fraction_outside_dilute_calibration:
            trace_activity_estimates = {
                oxide: replace(
                    estimate,
                    violated_axes=tuple(dict.fromkeys((
                        *estimate.violated_axes,
                        "trace_fraction_outside_dilute_calibration",
                    ))),
                    uncertainty=None,
                )
                for oxide, estimate in trace_activity_estimates.items()
            }
        trace_activity_flags.extend(
            TraceActivityFlag(estimate)
            for estimate in trace_activity_estimates.values()
        )

        if trace_fraction_outside_dilute_calibration:
            flags.append(
                "trace-bias class envelope extrapolated beyond its calibrated x "
                "(per-component 0.01 or total 0.02 mole fraction)"
            )

        # evaluate() has no fO2 input or runtime identity for the calibrated
        # melt, so its measured class envelopes cannot be verified against
        # this declared input. Use the mass-balance bound for every unmodelled
        # trace: the worst relative perturbation is
        # r = Σ(1+ν)x/x_free, hence b = log10(1+r) dex. The expression remains
        # finite for finite trace fractions and positive x_free beyond the
        # dilute calibration limits.
        weighted_trace = math.fsum(
            (1.0 + trace_component_rule(oxide).nu) * x_trace
            for oxide, x_trace in unmodelled_trace_fractions.items()
        )
        basic_monoxide_weighted = 0.0
        amphoteric_weighted = 0.0
        for oxide, x_trace in unmodelled_trace_fractions.items():
            rule = trace_component_rule(oxide)
            contribution = (1.0 + rule.nu) * x_trace
            if rule.trace_class == "basic_monoxide":
                basic_monoxide_weighted += contribution
            elif rule.trace_class == "amphoteric":
                amphoteric_weighted += contribution
        strict_weighted = weighted_trace
        envelope_in_temperature_domain = (
            ENVELOPE_T_RANGE_K[0] <= float(T_K) <= ENVELOPE_T_RANGE_K[1]
        )
        # Premise: dropping an unmodelled trace perturbs each major's log10
        # activity by at most its class calibrant coefficient times the
        # stoichiometrically weighted trace exposure W_c = Σ(1+ν_t)x_t.
        # Algebra: b_est = Σ_c k_c W_c, with the supplied acidic coefficient
        # and twice the largest calibrated k for uncalibrated trace classes.
        # Units: W_c is dimensionless and k_c is dex per unit W_c, so b_est
        # is a dex interval half-width. Sanity: the lunar S=0 exposures
        # 0.000690038603/0.002866577261/0.001753973865/0.000166380512 give
        # 0.031666 dex.
        trace_bias_estimate_dex = trace_activity_bias_estimate(
            unmodelled_trace_fractions
        )
        trace_bias_extrapolated = not envelope_in_temperature_domain
        trace_bias_has_uncalibrated_class = any(
            trace_component_rule(oxide).trace_class
            not in {"basic_monoxide", "amphoteric", "acidic"}
            for oxide in unmodelled_trace_fractions
        )
        envelope_fallback_flags: list[str] = []
        if basic_monoxide_weighted > 0.0:
            temperature_check = (
                ""
                if envelope_in_temperature_domain
                else f"out of domain: temperature outside "
                     f"{ENVELOPE_T_RANGE_K[0]:g}–{ENVELOPE_T_RANGE_K[1]:g} K; "
            )
            envelope_fallback_flags.append(
                f"{temperature_check}DEPENDS: {MN_CALIBRATED_ENVELOPE_ID} "
                "calibration melt and oxygen conditions are not evidenced; "
                "using strict per-major bound"
            )
        if amphoteric_weighted > 0.0:
            temperature_check = (
                ""
                if envelope_in_temperature_domain
                else f"out of domain: temperature outside "
                     f"{ENVELOPE_T_RANGE_K[0]:g}–{ENVELOPE_T_RANGE_K[1]:g} K; "
            )
            envelope_fallback_flags.append(
                f"{temperature_check}DEPENDS: {CR_CALIBRATED_ENVELOPE_ID} "
                "calibration melt and oxygen conditions are not evidenced; "
                "using strict per-major bound"
            )
        major_bias_bounds: dict[str, float] = {}
        if weighted_trace > 0.0:
            for index, major in enumerate(parent_oxides):
                if vector[index] <= 0.0:
                    continue
                x_free = float(result.parent_x_star[index])
                strict_bound = (
                    math.inf
                    if x_free <= 0.0 and strict_weighted > 0.0
                    else (
                        math.log10(1.0 + strict_weighted / x_free)
                        if strict_weighted > 0.0
                        else 0.0
                    )
                )
                bound = strict_bound
                major_bias_bounds[major] = bound
                scoreable = bound <= _TRACE_STRICT_BOUND_CAP_DEX
                major_flag = TraceMajorBiasFlag(
                    major,
                    x_free,
                    bound,
                    scoreable,
                    limiting_bound_dex=bound,
                    limiting_cap_dex=_TRACE_STRICT_BOUND_CAP_DEX,
                    prior_flags=tuple(envelope_fallback_flags),
                )
                trace_major_flags.append(major_flag)
                flags.append(str(major_flag))
        if unmodelled_trace_fractions:
            trace_notice = TraceComponentsOutsideMeltModelNotice(
                unmodelled_trace_fractions,
                math.fsum(unmodelled_trace_fractions.values()),
                major_bias_bounds,
                trace_activity_estimates,
            )
    # Infer network-forming parent oxides from the loaded pack: their declared
    # formula implies a formal cation charge of at least +3, and their nu row
    # participates in a complex with another parent. This selects acid sinks
    # from pack stoichiometry rather than from a species-name list.
    acid_sink_indices: list[int] = []
    for parent_index, parent_name in enumerate(parent_oxides):
        oxide_counts = _single_cation_oxide_counts(parent_name)
        if oxide_counts is None:
            continue
        cation_count, oxygen_count = oxide_counts
        if 2 * oxygen_count < 3 * cation_count:
            continue
        if any(
            kernel_pack.nu[parent_index, complex_index] > 0.0
            and np.count_nonzero(kernel_pack.nu[:, complex_index] > 0.0) > 1
            for complex_index in range(kernel_pack.n_complexes)
        ):
            acid_sink_indices.append(parent_index)

    si_index = parent_oxides.index("SiO2") if "SiO2" in parent_oxides else None
    acid_sink_ratio = (
        float(result.parent_x_star[si_index] / result.parent_x[si_index])
        if si_index is not None and result.parent_x[si_index] > 0.0
        else None
    )
    for sink_index in acid_sink_indices:
        sink_name = parent_oxides[sink_index]
        nominal_sink = float(result.parent_x[sink_index])
        if nominal_sink <= 0.0:
            continue
        sink_ratio = float(result.parent_x_star[sink_index] / nominal_sink)
        if sink_ratio >= _SPECIES_COVERAGE_EDGE_RATIO:
            continue

        # Partition each sink over solved complexes, not input parents. A
        # complex contributes nu(sink) * x(complex); only families holding at
        # least 20% of that solved amount are named. The silica branch keeps
        # its original cation grouping and wording byte-for-byte.
        family_amounts: dict[tuple[str, ...], float] = {}
        bound_sink = 0.0
        complex_fractions = _complex_fractions_by_name(result)
        for complex_index, complex_name in enumerate(kernel_pack.reactions):
            sink_amount = float(
                kernel_pack.nu[sink_index, complex_index]
                * complex_fractions.get(complex_name, 0.0)
            )
            if sink_amount <= 0.0:
                continue
            cations = tuple(
                sorted(
                    (
                        _PARENT_CATION_SYMBOL.get(name, name)
                        for name in parent_oxides
                        if (sink_name != "SiO2" or name != "SiO2")
                        and kernel_pack.nu[
                            parent_oxides.index(name), complex_index
                        ]
                        > 0.0
                    ),
                    key=complex_name.find,
                )
            )
            family_amounts[cations] = (
                family_amounts.get(cations, 0.0) + sink_amount
            )
            bound_sink += sink_amount
        dominant_families = [
            "–".join(cations)
            for cations, family_amount in sorted(
                family_amounts.items(),
                key=lambda item: item[1],
                reverse=True,
            )
            if bound_sink > 0.0
            and family_amount / bound_sink >= _ACID_SINK_FAMILY_SHARE
        ]
        if sink_name == "SiO2":
            if dominant_families:
                family = f"{' / '.join(dominant_families)} silicate"
            else:
                family = "solution silicate"
        else:
            family = (
                f"{' / '.join(dominant_families)} complex"
                if dominant_families
                else "solution complex"
            )
        flags.append(
            f"species-coverage-edge: free x*({sink_name}) is below "
            f"{_SPECIES_COVERAGE_EDGE_RATIO:g} of nominal x({sink_name}); "
            f"the {family} ladder has exhausted its acidic sink"
        )

    notices = []
    if trace_notice is not None:
        notices.append(trace_notice)
    notices.extend(trace_activity_flags)
    notices.extend(trace_major_flags)

    active_parent_indices = np.flatnonzero(vector > 0.0)
    if len(active_parent_indices) == 1 and not trace_fractions:
        oxide = parent_oxides[int(active_parent_indices[0])]
        if oxide in _EXPECTED_PARENT_OXIDES:
            from openimcc.janaf_crystals import _JANAF_OXIDE_PAIRS

            oxide_pair = _JANAF_OXIDE_PAIRS.get(oxide)
            if oxide_pair is not None:
                try:
                    from openimcc.gas import species_thermo

                    temperature = float(T_K)
                    crystal_thermo = species_thermo(oxide, "cr", temperature)
                    liquid_thermo = species_thermo(oxide, "l", temperature)
                    crystal_activity = math.exp(
                        (crystal_thermo.G_J_mol - liquid_thermo.G_J_mol)
                        / (_R_J_MOL_K * temperature)
                    )
                except (ImportError, ImccRefusal, OverflowError):
                    # Optional gas thermochemistry may not cover every melt T;
                    # a notice must not make a successful melt evaluation refuse.
                    pass
                else:
                    if crystal_activity < 1.0:
                        crystal_source = (
                            crystal_thermo.source_table_id
                            or crystal_thermo.source_row_id
                        )
                        liquid_source = (
                            liquid_thermo.source_table_id
                            or liquid_thermo.source_row_id
                        )
                        notices.append(
                            "pure-oxide-crystal-stable: "
                            f"{oxide} crystal is the stable phase against the served "
                            f"{liquid_source} liquid standard; "
                            "the liquid-standard activity remains 1, and crystal "
                            "activity on the liquid standard is "
                            "exp((G_crystal−G_liquid)/RT)="
                            f"{crystal_activity:.12g}; "
                            f"crystal source={crystal_source}, "
                            f"liquid source={liquid_source}"
                        )
    if _melt_notice_score(
        "feo-hess-candidate", (model_id, binding_digest)
    ) == "scored":
        notices.append(
            "feo-hess-candidate: opt-in Fe2SiO4 and FeTiO3 A-only Hess refits; "
            "open validation items are listed in docs/candidates/feo-liquid-candidate.md"
        )
    if active_excess_terms:
        interactions = ", ".join(
            f"{'–'.join(term.components)} ({term.basis}; {term.fit_status})"
            for term in active_excess_terms
        )
        notices.append(
            _coded_melt_notice(
                "excess-gibbs-candidate",
                "scored",
                "excess-gibbs-candidate: empirical interaction terms are active: "
                f"{interactions}",
            )
        )
        analytical_total = float(vector.sum())
        for term in active_excess_terms:
            exceeded_bounds = []
            for component, (lower, upper) in term.valid_composition.items():
                if term.basis == "analytical_parent":
                    fraction = float(
                        vector[parent_oxides.index(component)] / analytical_total
                    )
                else:
                    fraction = float(
                        result.species_x[result.species_names.index(component)]
                    )
                if fraction < lower:
                    exceeded_bounds.append(
                        f"X({component})={fraction:.12g} below lower bound {lower:.12g}"
                    )
                elif fraction > upper:
                    exceeded_bounds.append(
                        f"X({component})={fraction:.12g} above upper bound {upper:.12g}"
                    )
            lower_temperature, upper_temperature = term.T_range_K
            if T_K < lower_temperature:
                exceeded_bounds.append(
                    f"T={T_K:.12g} K below lower bound {lower_temperature:.12g} K"
                )
            elif T_K > upper_temperature:
                exceeded_bounds.append(
                    f"T={T_K:.12g} K above upper bound {upper_temperature:.12g} K"
                )
            if exceeded_bounds:
                notices.append(
                    _coded_melt_notice(
                        "excess-gibbs-calibration-range",
                        "scored",
                        "excess-gibbs-calibration-range: "
                        f"{'–'.join(term.components)} ({term.basis}) evaluated outside "
                        "its declared calibration range: "
                        + "; ".join(exceeded_bounds),
                    )
                )
    if any(
        vector[parent_oxides.index(name)] > 0.0
        for name in ("Na2O", "K2O")
        if name in parent_oxides
    ):
        notices.append(_alkali_bias_notice(model_id, binding_digest))

    na2o_activity_bias_notice = _na2o_activity_bias_notice(
        parent_oxides, vector, model_id, binding_digest
    )
    if na2o_activity_bias_notice is not None:
        notices.append(na2o_activity_bias_notice)

    k_al_oversequestration_notice = _k_al_oversequestration_notice(
        result, kernel_pack, model_id, binding_digest
    )
    if k_al_oversequestration_notice is not None:
        notices.append(k_al_oversequestration_notice)

    anorthite_row_sensitivity_notice = _anorthite_row_sensitivity_notice(
        result, kernel_pack, model_id, binding_digest
    )
    if anorthite_row_sensitivity_notice is not None:
        notices.append(anorthite_row_sensitivity_notice)

    cao_sio2_notice = _cao_sio2_activity_bias_notice(
        parent_oxides, vector, T_K, model_id, binding_digest
    )
    if cao_sio2_notice is not None:
        notices.append(cao_sio2_notice)

    cao_tio2_notice = _cao_tio2_activity_bias_notice(
        parent_oxides, vector, T_K, model_id, binding_digest
    )
    if cao_tio2_notice is not None:
        notices.append(cao_tio2_notice)

    multicomponent_activity_pattern_notice = (
        _multicomponent_activity_pattern_notice(
            parent_oxides, vector, T_K, model_id, binding_digest
        )
    )
    if multicomponent_activity_pattern_notice is not None:
        notices.append(multicomponent_activity_pattern_notice)

    melt_composition_envelope_notice = _melt_composition_envelope_notice(
        parent_oxides,
        result.parent_x,
        T_K,
        model_id,
        binding_digest,
    )
    if melt_composition_envelope_notice is not None:
        notices.append(melt_composition_envelope_notice)

    silicate_product_notice = _silicate_vapour_product_notice(
        parent_oxides, vector, T_K, model_id, binding_digest
    )
    if silicate_product_notice is not None:
        notices.append(silicate_product_notice)

    if result.extrapolated:
        active_parent = vector > 0.0
        active_complex = ~np.any(
            (kernel_pack.nu > 0.0) & (~active_parent[:, None]), axis=0
        )
        below_domain_rows = np.flatnonzero(
            active_complex
            & (T_K < np.asarray(kernel_pack.domains, dtype=float)[:, 0])
        )
        if below_domain_rows.size:
            active_domains = sorted(
                {
                    tuple(float(bound) for bound in kernel_pack.domains[index])
                    for index in below_domain_rows
                }
            )
            domain_text = " and ".join(
                f"{low:g}–{high:g} K" for low, high in active_domains
            )
            notices.append(
                "temperature-domain-extension: active SF04 association rows "
                "are evaluated below their declared low-temperature domain "
                f"using ΔrCp = 0; the active rows have declared domains "
                f"{domain_text}; uncertainty band unavailable"
            )
            # Held-out check (no coefficient change): Zaitsev et al. Table 4
            # (2000, p. 535) compares measured Na2O and SiO2 activities over
            # x(Na2O)=0.195-0.618 and 1173-1673 K. Against the default SF04
            # pack, 55 of 56 tabulated oxide activities differ by more than
            # 3%; the paper reports 1-3% experimental error for these KEMS
            # determinations (p. 531). Thus the activity residual exceeds even
            # the stated upper error in 55/56 cases through 1673 K. The tested
            # subset does not locate a higher-temperature recovery, so retain
            # the conservative 1700 K row-domain floor. Independently, below
            # 1700 K the Na2Si2O5 row misses Kracek's Na2O-SiO2 liquidus at
            # 1079-1147 K by about 17 kJ/mol in crystal-minus-melt Gibbs energy
            # (~0.6-0.7 dex), several times the Na2SiO3 miss (~4 kJ/mol).
            reaction_names = list(kernel_pack.reactions)
            if any(
                reaction_names[index] == "Na2Si2O5" for index in below_domain_rows
            ):
                if _melt_notice_score(
                    "low-temperature-uncertain", (model_id, binding_digest)
                ) == "scored":
                    notices.append(
                        "low-temperature-uncertain: the Na2Si2O5 association is "
                        "evaluated below its declared domain; Piacente and Matoušek "
                        "(1973) MgO-cell p(Na) is about 0.54 dex low at 1278–1530 K, "
                        "and Richet, Bottinga and Téqui (1984) sodium-silicate "
                        "calorimetric curvature misses its envelope by 1.5–3x at "
                        "1323–1700 K; treat Na-silicate activities below 1700 K "
                        "as uncertain"
                    )
                else:
                    notices.append(
                        "low-temperature-uncertain-unscored: Na-silicate low-temperature "
                        "evidence is unscored for this pack"
                    )

    adapter_labels = ImccAdapterLabels(
        identity=identity,
        coverage=coverage,
        envelope_status=(
            "outside_validated"
            if outside_validated_envelope
            else "inside"
        ),
        acid_sink_ratio=acid_sink_ratio,
        flags=tuple(flags),
        notices=tuple(notices),
        inactive_rows=inactive_rows,
    )

    if profile_name is not None:
        adapter_labels = replace(
            adapter_labels,
            identity={**adapter_labels.identity, "profile": profile_name},
        )
    activity_uncertainty = dict(result.uncertainty or {})
    activity_uncertainty_reasons = dict(result.uncertainty_reasons)
    if trace_bias_estimate_dex > 0.0:
        source_id = "trace_bias_estimate"
        if trace_bias_has_uncalibrated_class:
            source_id = "trace_bias_estimate_uncalibrated_class"
        if trace_bias_extrapolated:
            source_id += "_extrapolated"
        if trace_fraction_outside_dilute_calibration:
            source_id += "_outside_dilute_calibration"
        for oxide, uncertainty in activity_uncertainty.items():
            if uncertainty is None:
                continue
            unquantified = list(uncertainty.unquantified)
            if trace_bias_has_uncalibrated_class:
                unquantified.append("uncalibrated_trace_class_estimate")
            if trace_bias_extrapolated:
                unquantified.append("trace_bias_temperature_extrapolation")
            if trace_fraction_outside_dilute_calibration:
                unquantified.append("trace_bias_class_envelope_extrapolation")
            activity_uncertainty[oxide] = uncertainty_record(
                uncertainty.terms,
                systematic=(
                    *uncertainty.systematic,
                    (-trace_bias_estimate_dex, trace_bias_estimate_dex, source_id),
                ),
                unquantified=tuple(unquantified),
            )
    if complex_temperature_extrapolated:
        for oxide, uncertainty in activity_uncertainty.items():
            if uncertainty is None:
                continue
            activity_uncertainty[oxide] = uncertainty_record(
                uncertainty.terms,
                systematic=uncertainty.systematic,
                unquantified=(
                    *uncertainty.unquantified,
                    "temperature_extrapolation",
                ),
            )
    if mn_evidence_extrapolated:
        # The Mn rows share this mass-action solve, so their evidence window
        # affects every returned parent activity in the coupled result.
        for oxide, uncertainty in activity_uncertainty.items():
            if uncertainty is None:
                continue
            activity_uncertainty[oxide] = uncertainty_record(
                uncertainty.terms,
                systematic=uncertainty.systematic,
                unquantified=(
                    *uncertainty.unquantified,
                    "mn_evidence_window_extrapolation",
                ),
            )
    if outside_validated_envelope and not sparse_in_basis:
        for oxide, uncertainty in activity_uncertainty.items():
            if uncertainty is None:
                continue
            activity_uncertainty[oxide] = uncertainty_record(
                uncertainty.terms,
                systematic=uncertainty.systematic,
                unquantified=(
                    *uncertainty.unquantified,
                    "composition_envelope_extrapolation",
                ),
            )
    data_digests = {"melt": binding_digest}
    if mno_joint_model:
        data_digests["redox"] = mno_redox_pack.canonical_digest
    receipt = build_calculation_receipt(
        request={
            "composition": composition,
            "T_K": T_K,
            "basis_type": basis_type,
            "profile": getattr(profile, "name", profile),
            "options": {
                "basis": requested_basis,
                "extra_mol": extra_mol,
                "enable_sp_extension": enable_sp_extension,
                "allow_extrapolation": allow_extrapolation,
                "allow_out_of_envelope": allow_out_of_envelope,
                "tol": tol,
                "max_iter": max_iter,
                "y_init": y_init,
            },
        },
        data_digests=data_digests,
        solver={"tol": tol, "max_iter": max_iter},
    )
    return replace(
        result,
        labels=adapter_labels,
        receipt=receipt,
        uncertainty=activity_uncertainty,
        uncertainty_reasons=activity_uncertainty_reasons,
        pack_row_participation=(
            _pack_row_participation(
                kernel_pack,
                dict(zip(parent_oxides, vector, strict=True)),
                result.complex_x,
                inactive_row_details,
            )
        ),
    )
