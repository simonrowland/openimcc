"""IMCC-SF04 kernel: 8-parent ideal associated-solution melt-activity solver.

This is the independent diagnostic shadow engine described in
``docs/model/spec.md``. It solves the 8 coupled nonlinear parent-oxide
balances for 46 species (8 unbound parents + 38 complexes) using mass-action
complexing in an ideal associated-solution framework.

Derivation comments (premise -> algebra -> unit check -> sanity case) are
required around the residual construction and the mole-fraction bookkeeping.
The gamma_i = x_i*/x_i subtlety (different denominators) is explicitly noted.
"""

from __future__ import annotations

from contextvars import ContextVar
from dataclasses import dataclass, field, replace
from decimal import Decimal
from functools import lru_cache
import hashlib
import importlib
import json
import math
from numbers import Integral
import warnings
from types import MappingProxyType
from typing import TYPE_CHECKING, Any, Callable, Mapping, NoReturn, Sequence

import numpy as np
from scipy.optimize import least_squares, minimize

from openimcc._constants import R_J_MOL_K as _R_J_MOL_K
from openimcc.receipt import CalculationReceipt
from openimcc.scalar_boundary import is_declared_real_scalar
from openimcc.uncertainty import UncertaintyRecord, uncertainty_record

if TYPE_CHECKING:
    from openimcc.trace_components import TraceActivityEstimate


LOG10 = math.log(10.0)
# Preserve the accepted basis roundoff without renormalizing parent fractions.
_BASIS_NORMALIZATION_RELATIVE_SLACK = 1.0e-6
_CONTINUATION_LOGK_STEP = 2.0 * LOG10
_CONTINUATION_INITIAL_COMPLEX_X = 1.0e-4
_UNTRUSTED_IDENTITY_TOKEN = "internal-analytical"
_PUBLISHED_MODEL_ID = "IMCC-SF04"
_PUBLISHED_EXTENSION_MODEL_ID = "IMCC-SF04-EXT"
_EXCESS_GIBBS_MODEL_ID = "IMCC-SF04-D066-EXCESS-CANDIDATE"
_PUBLISHED_COVERAGE = "A-published-imcc"
_PUBLISHED_PARENT_OXIDES = (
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
# Integrity proof for the normalized published core, not a per-pack identity.
# Complete canonical v1.0.2 published FC87/SF04 datapack, including every
# field of every row and the top-level identity/version. Changing this digest
# is deliberate published-datapack re-versioning, never a silent row edit.
_PUBLISHED_DATAPACK_SHA256 = (
    "ae979b68295f6e653fb1c37d6b381f06cb0be8d4c5b421e673420a6e4596357c"
)
# Canonical digests of the complete published solver content. Version remains
# part of each binding digest, but is not solver input and does not affect this
# content check. Every array and species name remains included.
_PUBLISHED_KERNEL_DATAPACK_SHA256 = (
    "f32d937f90033a5b14fad66abdc354e8138c33487f24cb6e23954cc3e9fe082c"
)
_PUBLISHED_EXTENSION_KERNEL_DATAPACK_SHA256 = (
    "4d0e1ee624a4310028ad4905a27c23841a0b2d1388cb4bfb8e4bb0fb9f653c26"
)
_PUBLISHED_KERNEL_BINDING_SHA256 = (
    "ce83af309c9361f90ac69d0fa182b5d837017dbbb5271b299bce879acc0e3946"
)
_PUBLISHED_EXTENSION_KERNEL_BINDING_SHA256 = (
    "5b991eadad437717931eb253d7cf9020a9540deb567a27d8f41a1c819a37e0e9"
)
_PUBLISHED_EXTENSION_BINDING_SHA256 = (
    "de51a9bcf52724fd4b06e9cb639779f31189d86ecf304073fd72fc3019f29770"
)


class _KernelBindingManifest(dict[str, Any]):
    """Manifest fields plus the loader's digest of their parsed kernel content."""

    content_digest: str

    def __init__(self, values: Mapping[str, Any], *, content_digest: str) -> None:
        super().__init__(values)
        self.content_digest = content_digest


# --------------------------------------------------------------------------- #
# Typed refusals
# --------------------------------------------------------------------------- #


class ImccRefusal(Exception):
    """Base for IMCC-SF04 domain/refusal errors."""


class ImccTOutsideDatapackDomainError(ImccRefusal):
    code = "imcc_T_outside_datapack_domain"


class ImccCompositionIncompleteError(ImccRefusal):
    code = "imcc_composition_incomplete"


class ImccFerricInputUnsupportedError(ImccRefusal):
    code = "imcc_ferric_input_unsupported"


class ImccComponentOutsideDomainError(ImccRefusal):
    code = "imcc_component_outside_domain"


class ImccTraceMajorBiasError(ImccComponentOutsideDomainError):
    """Legacy trace-bias refusal type retained for API compatibility."""

    code = "trace_major_activity_bound"

    def __init__(self, message: str, major_oxide: str) -> None:
        self._major_oxide = major_oxide
        super().__init__(message)

    @property
    def major_oxide(self) -> str:
        return self._major_oxide


class ImccSpeciesNotFoundError(ImccComponentOutsideDomainError):
    """Raised when a result lookup names no parent oxide."""

    code = "imcc_species_not_found"


class ImccDataframeUnavailableError(ImccRefusal):
    """Raised when the optional pandas dependency is not installed."""

    code = "imcc_dataframe_unavailable"


class ImccInvalidWarmStartError(ImccRefusal):
    """Raised when a caller-provided solver seed is malformed or out of bounds."""

    code = "imcc_invalid_warm_start"


class _ImccExcessGibbsKernelRequiresAdapterError(ImccRefusal):
    """Raised when the ideal kernel entry point receives a corrected candidate."""

    code = "imcc_excess_gibbs_requires_loaded_adapter"


class ImccSpeciesPairUnstableError(ImccRefusal):
    """Raised when a species-pair candidate root is locally unstable."""

    code = "imcc_species_pair_unstable"


class ImccSpeciesPairMultipleRootsError(ImccRefusal):
    """Raised when deterministic starts find distinct species-pair roots."""

    code = "imcc_species_pair_multiple_roots"


class ImccMQMCandidateNonconvexError(ImccRefusal):
    """Raised when the Wu MQM full-liquid stability gate refuses a root."""

    code = "imcc_mqm_candidate_nonconvex"


class ImccMQMCandidateOutOfScopeError(ImccRefusal):
    """Raised when an MQM candidate is used outside its declared scope."""

    code = "imcc_mqm_candidate_binary_only"

    def __init__(self, free_pool: Sequence[str] = ("MgO", "SiO2")) -> None:
        if tuple(free_pool) == ("MgO", "SiO2"):
            message = (
                "mqm-candidate MgO-SiO2 block applies only to effectively "
                "binary melts: MgO and SiO2 must both be positive, together "
                "make up at least 0.98 of total parent moles, and every "
                "other parent must be below 0.01 of total parent moles; "
                "multicomponent melts need a multicomponent extension"
            )
        else:
            names = ", ".join(str(name) for name in free_pool)
            message = (
                f"mqm-candidate {names} block applies only to feeds whose "
                "listed parents make up at least 0.98 of total parent moles "
                "and every other parent is below 0.01 of total parent moles"
            )
            if "NaO0.5" in free_pool or "KO0.5" in free_pool:
                message += (
                    "; alkali-bearing feeds also require X_SiO2 >= 0.20 on "
                    "the NaO0.5/KO0.5 alkali-silica component basis"
                )
        super().__init__(message)


class ImccMQMCandidateKernelRequiresAdapterError(ImccRefusal):
    """Raised when the raw kernel entry point would drop MQM metadata."""

    code = "imcc_mqm_candidate_requires_loaded_adapter"


def _warm_start_vector(y_init: Any) -> np.ndarray:
    try:
        return np.array(y_init, dtype=np.float64)
    except (TypeError, ValueError):
        raise ImccInvalidWarmStartError(
            "y_init must be a finite vector matching active parents"
        ) from None


class ImccNonconvergenceError(ImccRefusal):
    code = "imcc_nonconvergence"

    def __init__(self, message: str, diagnostics: Mapping[str, Any]) -> None:
        super().__init__(message)
        self.diagnostics = dict(diagnostics)


# --------------------------------------------------------------------------- #
# Data pack
# --------------------------------------------------------------------------- #


@dataclass(frozen=True)
class _ImccDatapackIdentity:
    model_id: str
    evidence_class: str
    coverage: Mapping[str, str]
    binding_digest: str | None
    proven: bool


@dataclass(frozen=True)
class MqmCandidatePairParameter:
    """One published Wu binary pair used by the multicomponent Toop rule."""

    first_oxide: str
    second_oxide: str
    expansion: str
    expansion_oxide: str | None
    omega_coefficients_J_mol: tuple[tuple[int, float], ...]
    eta_coefficients_J_mol_K: tuple[tuple[int, float], ...]


@dataclass(frozen=True)
class MqmCandidateTernaryParameter:
    """One published ternary correction to a binary pair's omega."""

    first_oxide: str
    second_oxide: str
    coefficient_J_mol: float
    numerator_oxide: str
    denominator_oxides: tuple[str, ...]
    power: int


@dataclass(frozen=True)
class MqmCandidateBlock:
    """Fixed published free-pool subsystem declared by an opt-in melt pack."""

    free_pool: tuple[str, ...]
    coordination_numbers: tuple[float, ...]
    omega_coefficients_J_mol: tuple[float, float, float]
    eta_coefficients_J_mol_K: tuple[float, float]
    T_range_K: tuple[float, float]
    source_citation: str
    replaced_reactions: tuple[str, ...]
    pair_parameters: tuple[MqmCandidatePairParameter, ...] = ()
    parent_oxide_names: tuple[str, ...] = ()
    component_moles_per_parent_mole: tuple[float, ...] = ()
    ternary_parameters: tuple[MqmCandidateTernaryParameter, ...] = ()


def _mqm_candidate_pool_parent_map(
    parent_names: Sequence[str], block: MqmCandidateBlock
) -> tuple[tuple[int, int, float], ...]:
    """Map each MQM component to its D066 parent index and formula multiplier."""
    parent_oxides = block.parent_oxide_names or block.free_pool
    multipliers = block.component_moles_per_parent_mole or (1.0,) * len(
        block.free_pool
    )
    return tuple(
        (pool_index, parent_names.index(parent_oxide), float(multipliers[pool_index]))
        for pool_index, parent_oxide in enumerate(parent_oxides)
        if parent_oxide in parent_names
    )


def _mqm_candidate_v3_or_later_pair_model_active(
    block: MqmCandidateBlock | None,
    active_parent_names: Sequence[str],
) -> bool:
    """Whether a v3-or-later block has two positive free-pool components."""
    if (
        block is None
        or not block.pair_parameters
        or "AlO1.5" not in block.free_pool
    ):
        return False
    active = set(active_parent_names)
    pool_parent_names = block.parent_oxide_names or block.free_pool
    return sum(name in active for name in pool_parent_names) >= 2


def _mqm_candidate_pool_moles_from_parents(
    parent_moles: np.ndarray,
    parent_names: Sequence[str],
    block: MqmCandidateBlock,
) -> tuple[np.ndarray, tuple[tuple[int, int, float], ...]]:
    """Convert D066 parent formula amounts to MQM model-component amounts."""
    mapping = _mqm_candidate_pool_parent_map(parent_names, block)
    pool_moles = np.zeros(len(block.free_pool), dtype=float)
    for pool_index, parent_index, multiplier in mapping:
        pool_moles[pool_index] = parent_moles[parent_index] * multiplier
    return pool_moles, mapping


def _mqm_candidate_component_basis_correction(
    pool_moles: np.ndarray,
    block: MqmCandidateBlock,
    temperature_K: float,
) -> tuple[float, np.ndarray, np.ndarray]:
    """Return the ideal-entropy basis correction, parent μ, and Hessian.

    D066 uses Al2O3, Na2O, and K2O parent moles, whereas the published MQM
    components are AlO1.5, NaO0.5, and KO0.5. The v3/v4 packs record two
    model-component moles per parent mole for those oxides. Replace the
    free-parent ideal entropy by the equivalent-fraction model-component
    ideal entropy, then add the separately evaluated pair excess. The
    extensive correction is RT[Σmᵢln(mᵢ/M)−Σnⱼln(nⱼ/N)]; its derivative and
    Hessian below are in J/mol parent and J/mol² parent. Packs without a
    formula-basis conversion keep an exact zero correction.
    """
    count = len(block.free_pool)
    mu = np.zeros(count, dtype=float)
    hessian = np.zeros((count, count), dtype=float)
    multipliers = np.asarray(
        block.component_moles_per_parent_mole or (1.0,) * count,
        dtype=float,
    )
    if np.all(multipliers == 1.0):
        return 0.0, mu, hessian

    components = np.asarray(pool_moles, dtype=float)
    parents = components / multipliers
    component_total = float(np.sum(components))
    parent_total = float(np.sum(parents))
    if component_total <= 0.0 or parent_total <= 0.0:
        return 0.0, mu, hessian

    component_entropy = math.fsum(
        float(amount) * math.log(float(amount) / component_total)
        for amount in components if amount > 0.0
    )
    parent_entropy = math.fsum(
        float(amount) * math.log(float(amount) / parent_total)
        for amount in parents if amount > 0.0
    )
    rt = _R_J_MOL_K * temperature_K
    gibbs = rt * (component_entropy - parent_entropy)
    active = np.flatnonzero(parents > 0.0)
    component_fraction = components / component_total
    parent_fraction = parents / parent_total
    for i in active:
        mu[i] = rt * (
            multipliers[i] * math.log(component_fraction[i])
            - math.log(parent_fraction[i])
        )
        for j in active:
            hessian[i, j] = rt * (
                ((multipliers[i] - 1.0) / parents[i] if i == j else 0.0)
                - multipliers[i] * multipliers[j] / component_total
                + 1.0 / parent_total
            )
    return gibbs, mu, hessian


def _mqm_candidate_parent_activity_factors(
    pool_mu: np.ndarray,
    basis_mu: np.ndarray,
    mapping: Sequence[tuple[int, int, float]],
    temperature_K: float,
) -> tuple[tuple[int, float], ...]:
    """Project free-pool and component-basis potentials onto parent activities."""
    rt = _R_J_MOL_K * temperature_K
    return tuple(
        (
            parent_index,
            math.exp(
                (
                    multiplier * pool_mu[pool_index]
                    + basis_mu[pool_index]
                ) / rt
            ),
        )
        for pool_index, parent_index, multiplier in mapping
    )


def _untrusted_datapack_identity() -> _ImccDatapackIdentity:
    return _ImccDatapackIdentity(
        model_id=_UNTRUSTED_IDENTITY_TOKEN,
        evidence_class=_UNTRUSTED_IDENTITY_TOKEN,
        coverage=MappingProxyType({}),
        binding_digest=None,
        proven=False,
    )


def _immutable_array_copy(values: np.ndarray) -> np.ndarray:
    contiguous = np.ascontiguousarray(values)
    return np.frombuffer(
        contiguous.tobytes(),
        dtype=contiguous.dtype,
    ).reshape(contiguous.shape)


@dataclass(frozen=True)
class ImccDatapack:
    """
    Synthetic/real data pack for the IMCC-SF04 mass-action complexing model.

    Fields
    ------
    reactions:
        Complex names, length = n_complexes.
    nu:
        Stoichiometric matrix, shape (n_parents, n_complexes).
        ``nu[i, j]`` = moles of unbound parent ``i`` in one mole of complex ``j``.
    A, B:
        log10 equilibrium constants, ``log10 K_j(T) = A_j + B_j / T_K``.
    domains:
        Per-complex demonstrated temperature domain as ``[(T_low, T_high), ...]``.
    paper_domains:
        Optional per-complex paper-demonstrated temperature windows. ``None``
        means the row carries no paper window and cannot receive that flag.
    version:
        Review-gated data pack version string.
    parent_oxides:
        Ordered parent oxide names, length = n_parents.
    """

    reactions: Sequence[str]
    nu: np.ndarray
    A: np.ndarray
    B: np.ndarray
    domains: Sequence[tuple[float, float]]
    version: str
    parent_oxides: Sequence[str] = _PUBLISHED_PARENT_OXIDES
    paper_domains: Sequence[tuple[float, float] | None] | None = None
    mqm_candidate: MqmCandidateBlock | None = None
    _identity: _ImccDatapackIdentity = field(
        init=False,
        repr=False,
        compare=False,
    )

    def __init__(
        self,
        reactions: Sequence[str],
        nu: np.ndarray,
        A: np.ndarray,
        B: np.ndarray,
        domains: Sequence[tuple[float, float]],
        version: str,
        parent_oxides: Sequence[str] = _PUBLISHED_PARENT_OXIDES,
        paper_domains: Sequence[tuple[float, float] | None] | None = None,
        mqm_candidate: MqmCandidateBlock | None = None,
    ) -> None:
        if hasattr(self, "_identity"):
            raise TypeError("ImccDatapack cannot be initialized more than once")
        object.__setattr__(self, "reactions", reactions)
        object.__setattr__(self, "nu", nu)
        object.__setattr__(self, "A", A)
        object.__setattr__(self, "B", B)
        object.__setattr__(self, "domains", domains)
        object.__setattr__(self, "version", version)
        object.__setattr__(self, "parent_oxides", parent_oxides)
        object.__setattr__(self, "paper_domains", paper_domains)
        object.__setattr__(self, "mqm_candidate", mqm_candidate)
        object.__setattr__(self, "_identity", _untrusted_datapack_identity())
        self.__post_init__()

    def __post_init__(self) -> None:
        # Convert to arrays for shape validation and arithmetic.
        nu = np.asarray(self.nu, dtype=float)
        A = np.asarray(self.A, dtype=float)
        B = np.asarray(self.B, dtype=float)
        if nu.ndim != 2:
            raise ValueError("nu must be a 2-D matrix")
        n_parents, n_complexes = nu.shape
        if A.shape != (n_complexes,):
            raise ValueError(
                f"A shape {A.shape} does not match n_complexes={n_complexes}"
            )
        if B.shape != (n_complexes,):
            raise ValueError(
                f"B shape {B.shape} does not match n_complexes={n_complexes}"
            )
        if len(self.domains) != n_complexes:
            raise ValueError("domains length must match n_complexes")
        if len(self.reactions) != n_complexes:
            raise ValueError("reactions length must match n_complexes")
        if len(self.parent_oxides) != n_parents:
            raise ValueError("parent_oxides length must match nu rows")
        if not np.all(np.isfinite(nu)):
            raise ValueError("nu must be finite")
        # Fractional stoichiometries are allowed; negative coefficients are not.
        if np.any(nu < 0.0):
            raise ValueError("nu must be non-negative")
        # An all-zero column has no required parents, so the later
        # ``np.any((nu > 0) & inactive_parent)`` test would mark it active
        # vacuously and mass action would emit x_j = K_j (empty product = 1).
        # That is a composition-independent mole fraction, not a complex.
        # Sanity: one-parent nu=[[0]], log10(K)=-1 previously returned
        # complex_x=[0.1], D=0.9 with status="converged".
        if np.any(np.all(nu == 0.0, axis=0)):
            raise ValueError(
                "each complex column of nu must contain at least one "
                "positive coefficient"
            )
        if not np.all(np.isfinite(A)) or not np.all(np.isfinite(B)):
            raise ValueError("A and B must be finite")
        domains_out = []
        for idx, window in enumerate(self.domains):
            try:
                low_raw, high_raw = window
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"domains[{idx}] must be a (T_low, T_high) pair"
                ) from exc
            low = float(low_raw)
            high = float(high_raw)
            # T < nan and T > nan are both False, so a NaN/NaN window was
            # treated as in-domain and extrapolated stayed False. Same silent
            # pass for (-inf, inf). Refuse non-finite endpoints here; inverted
            # finite windows still fail-loud later at the T gate.
            if not (math.isfinite(low) and math.isfinite(high)):
                raise ValueError(
                    f"domains[{idx}] endpoints must be finite Kelvin values, "
                    f"got ({low_raw!r}, {high_raw!r})"
                )
            domains_out.append((low, high))
        object.__setattr__(self, "reactions", tuple(self.reactions))
        object.__setattr__(self, "domains", tuple(domains_out))
        object.__setattr__(self, "parent_oxides", tuple(self.parent_oxides))
        if self.paper_domains is None:
            paper_domains_out = [None] * n_complexes
        else:
            if len(self.paper_domains) != n_complexes:
                raise ValueError("paper_domains length must match n_complexes")
            paper_domains_out = []
            for idx, window in enumerate(self.paper_domains):
                if window is None:
                    paper_domains_out.append(None)
                    continue
                try:
                    low_raw, high_raw = window
                except (TypeError, ValueError) as exc:
                    raise ValueError(
                        f"paper_domains[{idx}] must be a (T_low, T_high) pair"
                    ) from exc
                low = float(low_raw)
                high = float(high_raw)
                if not (math.isfinite(low) and math.isfinite(high)):
                    raise ValueError(
                        f"paper_domains[{idx}] endpoints must be finite Kelvin values"
                    )
                paper_domains_out.append((low, high))
        object.__setattr__(self, "paper_domains", tuple(paper_domains_out))
        object.__setattr__(self, "nu", nu)
        object.__setattr__(self, "A", A)
        object.__setattr__(self, "B", B)

    @property
    def n_parents(self) -> int:
        return self.nu.shape[0]

    @property
    def n_complexes(self) -> int:
        return self.nu.shape[1]

    @property
    def n_species(self) -> int:
        return self.n_parents + self.n_complexes

    @property
    def model_id(self) -> str:
        return self._identity.model_id

    @property
    def evidence_class(self) -> str:
        return self._identity.evidence_class

    @property
    def coverage(self) -> Mapping[str, str]:
        return self._identity.coverage

    @property
    def identity_is_proven(self) -> bool:
        return self._identity.proven

    @property
    def binding_digest(self) -> str | None:
        """Canonical identity of this explicitly labelled datapack, if any."""
        return self._identity.binding_digest


def _canonical_published_serialization(value: Any) -> bytes:
    """Serialize JSON data with sorted keys and value-normalized numbers."""

    def encode(item: Any) -> str:
        if item is None:
            return "null"
        if item is True:
            return "true"
        if item is False:
            return "false"
        if isinstance(item, (int, float)):
            number = Decimal(str(item))
            if not number.is_finite():
                raise ValueError("canonical manifest numbers must be finite")
            if number == 0:
                return "0"
            token = format(number, "f")
            if "." in token:
                token = token.rstrip("0").rstrip(".")
            return token
        if isinstance(item, str):
            return json.dumps(item, ensure_ascii=True, separators=(",", ":"))
        if isinstance(item, (list, tuple)):
            return "[" + ",".join(encode(member) for member in item) + "]"
        if isinstance(item, Mapping):
            if not all(isinstance(key, str) for key in item):
                raise TypeError("canonical manifest object keys must be strings")
            members = (
                json.dumps(key, ensure_ascii=True, separators=(",", ":"))
                + ":"
                + encode(item[key])
                for key in sorted(item)
            )
            return "{" + ",".join(members) + "}"
        raise TypeError(f"unsupported canonical manifest value {type(item).__name__}")

    return encode(value).encode("utf-8")


_ORIGINAL_ENCODER = _canonical_published_serialization
_cache_pack_digests = ContextVar("cache_pack_digests", default=False)


@lru_cache(maxsize=16)
def _pack_digest(text: str) -> str:
    # The fast JSON encoding is only the cache key. The published digest
    # still uses the original decimal normalization and sorted keys.
    return hashlib.sha256(_ORIGINAL_ENCODER(json.loads(text))).hexdigest()


def _published_datapack_manifest_hash(value: Mapping[str, Any]) -> str:
    encode = _canonical_published_serialization
    if _cache_pack_digests.get() and encode is _ORIGINAL_ENCODER:
        return _pack_digest(json.dumps(value, ensure_ascii=False))
    return hashlib.sha256(encode(value)).hexdigest()


def _kernel_datapack_binding_payload(
    datapack: ImccDatapack,
    *,
    model_id: str,
    coverage: Mapping[str, str],
) -> dict[str, Any]:
    # ImccDatapack stores coefficients as float64 arrays. tolist() walks them
    # in index order and yields Python binary64 floats; their shortest
    # round-trip decimal representation, consumed by the canonical encoder's
    # Decimal(str(value)) rule, preserves each nonzero coefficient across
    # platforms. The encoder normalizes both zero signs to `0`, so packs that
    # differ only by a zero's sign have the same binding digest.
    return {
        "model_id": model_id,
        "version": datapack.version,
        "parent_oxides": list(datapack.parent_oxides),
        "complex_names": list(datapack.reactions),
        "nu": datapack.nu.tolist(),
        "A": datapack.A.tolist(),
        "B": datapack.B.tolist(),
        "domains": [list(window) for window in datapack.domains],
        "paper_domains": [
            None if window is None else list(window)
            for window in datapack.paper_domains
        ],
        "coverage": dict(coverage),
    }


def _datapack_with_identity(
    datapack: ImccDatapack,
    *,
    model_id: str,
    coverage: str | Mapping[str, str],
    published_manifest_sha256: str | None = None,
    binding_digest: str | None = None,
    binding_manifest: Mapping[str, Any] | None = None,
) -> ImccDatapack:
    species_names = tuple(datapack.parent_oxides) + tuple(datapack.reactions)
    if len(set(species_names)) != len(species_names):
        raise ValueError("datapack parent and reaction names must be globally unique")
    coverage_by_species = (
        {name: coverage for name in species_names}
        if isinstance(coverage, str)
        else dict(coverage)
    )
    missing = sorted(set(species_names) - set(coverage_by_species))
    extra = sorted(set(coverage_by_species) - set(species_names))
    if missing or extra:
        raise ValueError(
            "datapack coverage must exactly match species; "
            f"missing={missing}, extra={extra}"
        )
    if not isinstance(model_id, str) or not model_id:
        raise ValueError("datapack model_id must be a non-empty string")
    if not all(
        isinstance(label, str) and label for label in coverage_by_species.values()
    ):
        raise ValueError("datapack coverage labels must be non-empty strings")
    kernel_binding_payload = _kernel_datapack_binding_payload(
        datapack,
        model_id=model_id,
        coverage=coverage_by_species,
    )
    content_binding_digest = _published_datapack_manifest_hash(
        kernel_binding_payload
    )
    solver_content_payload = {
        key: value
        for key, value in kernel_binding_payload.items()
        if key != "version"
    }
    solver_content_digest = _published_datapack_manifest_hash(
        solver_content_payload
    )
    manifest_binding_digest = (
        _published_datapack_manifest_hash(binding_manifest)
        if binding_manifest is not None
        else None
    )
    manifest_content_digest = (
        getattr(binding_manifest, "content_digest", None)
        if binding_manifest is not None
        else None
    )
    if (
        binding_manifest is not None
        and manifest_content_digest != content_binding_digest
    ):
        raise ValueError(
            "supplied datapack binding manifest does not match its content"
        )
    published_species = {
        name
        for name, label in coverage_by_species.items()
        if label == _PUBLISHED_COVERAGE
    }
    claims_published = model_id == _PUBLISHED_MODEL_ID or bool(published_species)
    if claims_published:
        if model_id not in {_PUBLISHED_MODEL_ID, _PUBLISHED_EXTENSION_MODEL_ID}:
            raise ValueError(
                "published IMCC coverage requires a recognized IMCC model identity"
            )
        if published_manifest_sha256 != _PUBLISHED_DATAPACK_SHA256:
            raise ValueError(
                "published IMCC identity requires the frozen complete canonical "
                "datapack hash"
            )
        expected_published_species = set(_PUBLISHED_PARENT_OXIDES) | set(
            datapack.reactions[:_PUBLISHED_CORE_ROWS]
        )
        if published_species != expected_published_species:
            raise ValueError(
                "A-published-imcc coverage must exactly match the frozen core"
            )
        if model_id == _PUBLISHED_MODEL_ID and (
            datapack.n_parents != len(_PUBLISHED_PARENT_OXIDES)
            or datapack.n_complexes != _PUBLISHED_CORE_ROWS
        ):
            raise ValueError(
                "plain IMCC-SF04 identity cannot include extension rows or parents"
            )
        if model_id == _PUBLISHED_MODEL_ID:
            matches_published_content = (
                solver_content_digest == _PUBLISHED_KERNEL_DATAPACK_SHA256
            )
        else:
            published_parent_count = len(_PUBLISHED_PARENT_OXIDES)
            published_row_count = _PUBLISHED_CORE_ROWS
            if (
                datapack.n_parents < published_parent_count
                or datapack.n_complexes < published_row_count
                or tuple(datapack.parent_oxides[:published_parent_count])
                != _PUBLISHED_PARENT_OXIDES
                or np.any(
                    datapack.nu[
                        published_parent_count:, :published_row_count
                    ]
                    != 0.0
                )
            ):
                matches_published_content = False
            else:
                published_names = tuple(
                    datapack.reactions[:published_row_count]
                )
                published_core_payload = {
                    "model_id": _PUBLISHED_MODEL_ID,
                    "parent_oxides": list(
                        datapack.parent_oxides[:published_parent_count]
                    ),
                    "complex_names": list(published_names),
                    "nu": datapack.nu[
                        :published_parent_count, :published_row_count
                    ].tolist(),
                    "A": datapack.A[:published_row_count].tolist(),
                    "B": datapack.B[:published_row_count].tolist(),
                    "domains": [
                        list(window)
                        for window in datapack.domains[:published_row_count]
                    ],
                    "paper_domains": [
                        None if window is None else list(window)
                        for window in datapack.paper_domains[:published_row_count]
                    ],
                    "coverage": {
                        name: _PUBLISHED_COVERAGE
                        for name in (
                            *datapack.parent_oxides[:published_parent_count],
                            *published_names,
                        )
                    },
                }
                matches_published_content = (
                    _published_datapack_manifest_hash(published_core_payload)
                    == _PUBLISHED_KERNEL_DATAPACK_SHA256
                )
        if not matches_published_content:
            raise ValueError(
                "published IMCC identity requires kernel content matching the "
                "frozen published core"
            )

    accepted_binding_digests = (
        [manifest_binding_digest]
        if manifest_binding_digest is not None
        else [content_binding_digest]
    )
    if claims_published:
        expected_published_binding_digest = (
            _PUBLISHED_KERNEL_BINDING_SHA256
            if model_id == _PUBLISHED_MODEL_ID
            else _PUBLISHED_EXTENSION_KERNEL_BINDING_SHA256
        )
        if (
            manifest_binding_digest is None
            and content_binding_digest == expected_published_binding_digest
        ):
            accepted_binding_digests.append(
                _PUBLISHED_DATAPACK_SHA256
                if model_id == _PUBLISHED_MODEL_ID
                else _PUBLISHED_EXTENSION_BINDING_SHA256
            )
    if binding_digest is not None and binding_digest not in accepted_binding_digests:
        raise ValueError(
            "supplied datapack binding digest does not match its content"
        )
    if binding_digest is None:
        # Direct labelling has historically used the kernel payload identity.
        # Manifest identities are retained only when the loader supplies the
        # manifest it hashed, or for a verified published pack above.
        binding_digest = content_binding_digest

    labelled = replace(
        datapack,
        nu=_immutable_array_copy(datapack.nu),
        A=_immutable_array_copy(datapack.A),
        B=_immutable_array_copy(datapack.B),
    )
    object.__setattr__(
        labelled,
        "_identity",
        _ImccDatapackIdentity(
            model_id=model_id,
            evidence_class=_UNTRUSTED_IDENTITY_TOKEN,
            coverage=MappingProxyType(coverage_by_species),
            binding_digest=binding_digest,
            proven=claims_published,
        ),
    )
    return labelled


def label_research_datapack(
    datapack: ImccDatapack,
    *,
    model_id: str,
    coverage: str | Mapping[str, str],
) -> ImccDatapack:
    """Return a non-published raw pack with explicit research provenance.

    This function refuses ``model_id == IMCC-SF04`` and any coverage
    value equal to ``A-published-imcc``. It hashes the labelled kernel content
    to produce a binding digest; it does not read a manifest. Published labels
    are attached by ``_label_loaded_datapack``
    when the caller supplies ``published_manifest_sha256`` equal to
    ``_PUBLISHED_DATAPACK_SHA256`` and the species/coverage/shape checks
    in ``_datapack_with_identity`` pass; adapter ``load_datapack()`` hashes
    the JSON manifest before calling that helper. Tests in this repository
    also import the private helper directly.
    """
    coverage_values = (
        (coverage,) if isinstance(coverage, str) else tuple(coverage.values())
    )
    if model_id == _PUBLISHED_MODEL_ID or _PUBLISHED_COVERAGE in coverage_values:
        raise ValueError(
            "research datapacks cannot claim published IMCC identity or coverage"
        )
    return _datapack_with_identity(
        datapack,
        model_id=model_id,
        coverage=coverage,
    )


def _label_loaded_datapack(
    datapack: ImccDatapack,
    *,
    model_id: str,
    coverage: Mapping[str, str],
    published_manifest_sha256: str | None = None,
    binding_digest: str | None = None,
    binding_manifest: Mapping[str, Any] | None = None,
) -> ImccDatapack:
    """Attach caller-supplied identity to an in-memory datapack.

    When the caller claims published IMCC identity or coverage,
    ``_datapack_with_identity`` checks the supplied manifest hash and a full
    content digest. A supplied hash alone cannot prove that the arrays match
    the published pack. When ``binding_manifest`` is provided, its historical
    canonical digest must match ``binding_digest`` and its loader-recorded
    content digest must match the supplied arrays; direct labelling otherwise
    accepts only a digest derived from the kernel payload or a pinned published
    manifest identity.
    """
    return _datapack_with_identity(
        datapack,
        model_id=model_id,
        coverage=coverage,
        published_manifest_sha256=published_manifest_sha256,
        binding_digest=binding_digest,
        binding_manifest=binding_manifest,
    )


# --------------------------------------------------------------------------- #
# Result / diagnostics
# --------------------------------------------------------------------------- #


@dataclass(frozen=True)
class ImccConvergence:
    """Convergence diagnostics for an accepted parent-balance root.

    ``residual_inf`` and ``residual_l2`` are always absolute norms of the
    unscaled parent-balance residual. A relative-tolerance refinement may
    control ``|f_i / X_i|`` internally, but the public record reports ``|f|``
    for both refined and unrefined roots.
    """

    iterations: int
    residual_inf: float
    residual_l2: float
    total_displacement: float
    status: str = "converged"
    # Appended after ``status`` with defaults so existing positional and
    # keyword constructions keep their meaning: "direct" / 0 is exactly what a
    # converged solve reported before continuation was budgeted separately.
    solver_path: str = "direct"
    continuation_stages: int = 0


@dataclass(frozen=True)
class ImccLabels:
    model_id: str = _UNTRUSTED_IDENTITY_TOKEN
    datapack_version: str = ""
    evidence_class: str = _UNTRUSTED_IDENTITY_TOKEN
    coverage: Mapping[str, str] = field(default_factory=dict)
    flags: tuple[str, ...] = ()


@dataclass(frozen=True)
class PackRowParticipation:
    """One pack row's participation in a successful melt association solve.

    Rows absent because a required parent oxide is zero are omitted. ``row_key``
    is the species formula when unique, or its zero-based pack row index when
    formulas are repeated.
    """

    row_key: str | int
    active: bool
    gating_reason: str | None
    equilibrium_mole_fraction: float


@dataclass(frozen=True)
class ImccResult:
    temperature_K: float
    parent_oxides: tuple[str, ...]
    parent_mol: np.ndarray
    basis: float
    parent_x: np.ndarray
    parent_x_star: np.ndarray
    parent_activity: np.ndarray
    parent_gamma: np.ndarray
    complex_x: np.ndarray
    species_x: np.ndarray
    species_names: tuple[str, ...]
    D: float
    convergence: ImccConvergence
    labels: ImccLabels
    extrapolated: bool = False
    # Extensive excess contributions use joules for the caller's supplied
    # analytical amounts. The ideal kernel leaves both at exactly zero.
    excess_gibbs_J: float = 0.0
    excess_enthalpy_J: float = 0.0
    receipt: CalculationReceipt | None = field(
        default=None, compare=False, hash=False
    )
    pack_row_participation: tuple[PackRowParticipation, ...] = ()
    uncertainty: Mapping[str, UncertaintyRecord | None] | None = field(
        default=None, compare=False, hash=False
    )
    uncertainty_reasons: Mapping[str, str] = field(
        default_factory=dict, compare=False, hash=False
    )

    def __post_init__(self) -> None:
        uncertainty = self.uncertainty
        reasons = dict(self.uncertainty_reasons)
        if uncertainty is None:
            unquantified = ["pack_fit"]
            if self.extrapolated:
                unquantified.append("temperature_extrapolation")
            uncertainty = {}
            for name, activity in zip(
                self.parent_oxides, self.parent_activity, strict=True
            ):
                if float(activity) == 0.0:
                    uncertainty[name] = None
                    reasons.setdefault(
                        name,
                        "activity is exactly zero; log10 uncertainty is undefined",
                    )
                else:
                    uncertainty[name] = uncertainty_record(
                        unquantified=tuple(unquantified)
                    )
        else:
            uncertainty = dict(uncertainty)

        above_standard = tuple(
            (name, float(activity))
            for name, activity in zip(
                self.parent_oxides, self.parent_activity, strict=True
            )
            # Ignore roundoff at the unit-activity boundary; larger values
            # indicate a dilute-law breakdown or phase saturation.
            if float(activity) > 1.0 + 1.0e-12
        )
        if above_standard:
            for name, _activity in above_standard:
                record = uncertainty.get(name)
                if record is None:
                    uncertainty[name] = uncertainty_record(
                        unquantified=("law_breakdown",)
                    )
                    reasons.pop(name, None)
                elif "law_breakdown" not in record.unquantified:
                    uncertainty[name] = uncertainty_record(
                        record.terms,
                        systematic=record.systematic,
                        unquantified=(*record.unquantified, "law_breakdown"),
                    )

            flags = list(getattr(self.labels, "flags", ()))
            for name, activity in above_standard:
                flag = (
                    "activity_exceeds_pure_liquid_standard: "
                    f"{name} activity={activity:.12g}; dilute law invalid or "
                    "phase saturated"
                )
                if flag not in flags:
                    flags.append(flag)
            object.__setattr__(
                self,
                "labels",
                replace(self.labels, flags=tuple(flags)),
            )

        object.__setattr__(self, "uncertainty", MappingProxyType(dict(uncertainty)))
        object.__setattr__(self, "uncertainty_reasons", MappingProxyType(reasons))

    def _parent_index(self, name: str) -> int:
        try:
            return self.parent_oxides.index(name)
        except ValueError:
            raise ImccSpeciesNotFoundError(
                f"unknown parent oxide {name!r}; available names: "
                f"{', '.join(self.parent_oxides)}"
            ) from None

    def activity(self, name: str) -> float:
        """Return a raw activity; systematic bounds remain in labels.notices."""
        notices = getattr(self.labels, "notices", ())
        if name in self.parent_oxides:
            return float(self.parent_activity[self._parent_index(name)])
        for notice in notices:
            if getattr(notice, "oxide", None) == name and hasattr(
                notice, "activity"
            ):
                raw_activity = getattr(notice, "activity")
                if raw_activity is None:
                    raise ImccComponentOutsideDomainError(
                        f"trace activity for {name!r} was refused: "
                        f"{getattr(notice, 'reference', None) or notice}"
                    )
                activity = float(raw_activity)
                if not math.isfinite(activity) or activity < 0.0:
                    raise ImccComponentOutsideDomainError(
                        f"registered trace activity for {name!r} is unavailable"
                    )
                return activity
            estimates = getattr(notice, "activities", {})
            estimate = estimates.get(name)
            if estimate is not None:
                if estimate.activity is None:
                    raise ImccComponentOutsideDomainError(
                        f"trace activity for {name!r} was refused: "
                        f"{estimate.reference or estimate.code}"
                    )
                activity = float(estimate.activity)
                if not math.isfinite(activity) or activity < 0.0:
                    raise ImccComponentOutsideDomainError(
                        f"registered trace activity for {name!r} is unavailable"
                    )
                return activity
        return float(self.parent_activity[self._parent_index(name)])

    def gamma(self, name: str) -> float:
        """Return one parent-oxide activity coefficient by name."""
        return float(self.parent_gamma[self._parent_index(name)])

    def trace_activities(self) -> Mapping[str, TraceActivityEstimate]:
        """Return the existing trace estimates in a read-only oxide mapping.

        Values are the ``TraceActivityEstimate`` objects attached to the
        result's typed trace flags. Refused estimates remain present with
        ``activity=None`` and their refusal code.
        """
        from openimcc.trace_components import TraceActivityFlag

        flags = (
            *getattr(self.labels, "flags", ()),
            *getattr(self.labels, "notices", ()),
        )
        return MappingProxyType({
            flag.oxide: flag.estimates[0]
            for flag in flags
            if isinstance(flag, TraceActivityFlag)
        })

    def to_dataframe(self) -> Any:
        """Return parent-oxide activities and coefficients as a pandas frame."""
        try:
            pd = importlib.import_module("pandas")
        except ImportError as exc:
            raise ImccDataframeUnavailableError(
                "to_dataframe() requires optional pandas; install openimcc[gas]"
            ) from exc
        return pd.DataFrame(
            {
                "species": self.parent_oxides,
                "x": self.parent_x,
                "x_star": self.parent_x_star,
                "activity": self.parent_activity,
                "gamma": self.parent_gamma,
            }
        ).set_index("species")


# --------------------------------------------------------------------------- #
# Solver
# --------------------------------------------------------------------------- #


def _active_residual(
    y: np.ndarray,
    x_target: np.ndarray,
    nu: np.ndarray,
    lnK: np.ndarray,
    S: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, float, np.ndarray]:
    """NumPy compatibility wrapper for the shared array residual."""
    return active_residual_jacobian(y, x_target, nu, lnK, S, np)


def _species_pair_residual_jacobian(
    z: np.ndarray,
    x_target: np.ndarray,
    nu: np.ndarray,
    lnK: np.ndarray,
    S: np.ndarray,
    interaction: np.ndarray,
    temperature_K: float,
) -> tuple[np.ndarray, np.ndarray, float, np.ndarray]:
    """Return balances and coupled mass action for a species-pair candidate.

    Premise: ``Gex/N = gex = 1/2 x.T W x`` on the normalized total-species
    composition ``x``. Differentiation of ``N*gex`` gives
    ``mu_ex = W*x - gex`` for every species, including spectators. The
    reaction residual is ``ln(xj)-nu.T@ln(xparent)-ln(K)+dmu/(R*T)``.
    Parent balances retain the kernel's existing ``D`` normalization. Every
    energy coefficient and potential is in J/mol, so ``dmu/(R*T)`` is
    dimensionless. With ``W=0`` this branch reduces algebraically to ideal
    mass action, but callers omit the branch for a zero matrix to preserve the
    established solver bit-for-bit.

    The Jacobian uses ``d(mu_ex)/dx = W - 1 (W*x).T`` at an iterate; at a
    normalized root its restriction to ``sum(dx)=0`` is the symmetric
    constrained Gibbs Hessian.
    """
    n_parent = x_target.size
    n_complex = lnK.size
    parent_log = z[:n_parent]
    complex_log = z[n_parent:]
    parent_x = np.exp(parent_log)
    complex_x = np.exp(complex_log)
    species_x = np.concatenate((parent_x, complex_x))

    wx = interaction @ species_x
    gex = 0.5 * float(species_x @ wx)
    mu_ex = wx - gex
    reaction_operator = np.hstack((-nu.T, np.eye(n_complex)))
    reaction_mu = reaction_operator @ mu_ex
    D = 1.0 + float(np.sum((S - 1.0) * complex_x))

    balance = parent_x + nu @ complex_x - x_target * D
    mass_action = (
        complex_log - nu.T @ parent_log - lnK
        + reaction_mu / (_R_J_MOL_K * temperature_K)
    )
    residual = np.concatenate((balance, mass_action))

    balance_parent_jac = np.diag(parent_x)
    balance_complex_jac = (
        nu - x_target[:, None] * (S - 1.0)[None, :]
    ) * complex_x[None, :]
    mu_jacobian = interaction - np.ones((species_x.size, 1)) * wx[None, :]
    mu_log_jacobian = mu_jacobian * species_x[None, :]
    reaction_jacobian = np.hstack((-nu.T, np.eye(n_complex)))
    reaction_jacobian = reaction_jacobian + (
        reaction_operator @ mu_log_jacobian
    ) / (_R_J_MOL_K * temperature_K)
    jacobian = np.vstack((
        np.hstack((balance_parent_jac, balance_complex_jac)),
        reaction_jacobian,
    ))
    return residual, np.concatenate((parent_x, complex_x)), D, jacobian


def _mqm_excess_gibbs_j_mol(x_sio2: float, temperature_K: float) -> float:
    """Return Wu mixing Gibbs energy minus the free-oxide ideal baseline."""
    from openimcc.mqm_mgo_sio2 import (
        _mixing_excess_gibbs_j_mol as _binary_mixing_excess_gibbs_j_mol,
    )

    return _binary_mixing_excess_gibbs_j_mol(x_sio2, temperature_K)


def _mqm_free_pool_state(
    n_mgo: float,
    n_sio2: float,
    temperature_K: float,
) -> tuple[float, float, float, float, float]:
    """Return ``(gE, mu_Mg,E, mu_Si,E, gE'', y)`` for the free pool.

    Premise: differentiating ``N_f*gE(y)`` gives the two partial potentials
    in the candidate definition. The first derivative is analytic for the
    pair entropy and enthalpy terms, with finite endpoint limits; the second
    derivative uses a wider 1e-4 stencil to keep the projected-Hessian check
    above float64 noise.
    Both g and its derivatives are J/mol, so division by RT in mass action is
    dimensionless. At a pure endpoint, the present oxide has zero excess
    potential and the absent oxide gets its finite insertion-potential limit.
    """
    total = n_mgo + n_sio2
    if total <= 0.0:
        return 0.0, 0.0, 0.0, 0.0, 0.0
    y = n_sio2 / total
    from openimcc.mqm_mgo_sio2 import _mixing_excess_edge_series_j_mol

    edge_state = _mixing_excess_edge_series_j_mol(y, temperature_K)
    if edge_state is not None:
        g, _dg, gpp, mu_mgo, mu_sio2 = edge_state
        if y <= 1.0e-14 or 1.0 - y <= 1.0e-14:
            gpp = 0.0
        return g, mu_mgo, mu_sio2, gpp, y
    g = _mqm_excess_gibbs_j_mol(y, temperature_K)
    from openimcc.mqm_mgo_sio2 import (
        _mixing_excess_gibbs_derivative_j_mol,
    )

    dg = _mixing_excess_gibbs_derivative_j_mol(y, temperature_K)
    if y <= 1.0e-14 or 1.0 - y <= 1.0e-14:
        gpp = 0.0
        mu_mgo = g - y * dg
        mu_sio2 = g + (1.0 - y) * dg
        return g, mu_mgo, mu_sio2, gpp, y
    h2 = min(1.0e-4, y / 2.0, (1.0 - y) / 2.0)
    gpp = (
        _mqm_excess_gibbs_j_mol(y + h2, temperature_K)
        - 2.0 * g
        + _mqm_excess_gibbs_j_mol(y - h2, temperature_K)
    ) / (h2 * h2)
    mu_mgo = g - y * dg
    mu_sio2 = g + (1.0 - y) * dg
    return g, mu_mgo, mu_sio2, gpp, y


def _mqm_candidate_pair_value(
    parameter: MqmCandidatePairParameter,
    equivalent_fractions: np.ndarray,
    block: MqmCandidateBlock,
    temperature_K: float,
    *,
    with_hessian: bool = False,
) -> (
    tuple[float, float, np.ndarray]
    | tuple[float, float, np.ndarray, np.ndarray]
):
    """Evaluate Δg=ω−ηT and its equivalent-fraction gradient in J/mol."""
    name_index = {name: index for index, name in enumerate(block.free_pool)}
    derivative = np.zeros(len(block.free_pool), dtype=float)
    second_derivative = (
        np.zeros((len(block.free_pool), len(block.free_pool)), dtype=float)
        if with_hessian else None
    )
    if parameter.expansion == "Y_component":
        assert parameter.expansion_oxide is not None
        component = name_index[parameter.expansion_oxide]
        variable = float(equivalent_fractions[component])
        derivative[component] = 1.0
    elif parameter.expansion == "pair_fraction":
        assert parameter.expansion_oxide is not None
        component = name_index[parameter.expansion_oxide]
        first = name_index[parameter.first_oxide]
        second = name_index[parameter.second_oxide]
        denominator = float(
            equivalent_fractions[first] + equivalent_fractions[second]
        )
        if denominator <= 0.0:
            raise ArithmeticError("MQM pair expansion has an empty pair basis")
        variable = float(equivalent_fractions[component]) / denominator
        other = second if component == first else first
        numerator_fraction = float(equivalent_fractions[component])
        other_fraction = float(equivalent_fractions[other])
        derivative[component] = other_fraction / denominator**2
        derivative[other] = -numerator_fraction / denominator**2
        if with_hessian:
            assert second_derivative is not None
            second_derivative[component, component] = (
                -2.0 * other_fraction / denominator**3
            )
            second_derivative[component, other] = (
                numerator_fraction - other_fraction
            ) / denominator**3
            second_derivative[other, component] = second_derivative[
                component, other
            ]
            second_derivative[other, other] = (
                2.0 * numerator_fraction / denominator**3
            )
    elif parameter.expansion == "constant":
        variable = 0.0
    else:
        raise AssertionError(f"unknown MQM expansion {parameter.expansion!r}")

    omega = math.fsum(
        coefficient * variable**power
        for power, coefficient in parameter.omega_coefficients_J_mol
    )
    eta = math.fsum(
        coefficient * variable**power
        for power, coefficient in parameter.eta_coefficients_J_mol_K
    )
    domega = math.fsum(
        power * coefficient * variable ** (power - 1)
        for power, coefficient in parameter.omega_coefficients_J_mol
        if power > 0
    )
    deta = math.fsum(
        power * coefficient * variable ** (power - 1)
        for power, coefficient in parameter.eta_coefficients_J_mol_K
        if power > 0
    )
    ddomega = (
        math.fsum(
            power * (power - 1) * coefficient * variable ** (power - 2)
            for power, coefficient in parameter.omega_coefficients_J_mol
            if power > 1
        )
        if with_hessian else 0.0
    )
    ddeta = (
        math.fsum(
            power * (power - 1) * coefficient * variable ** (power - 2)
            for power, coefficient in parameter.eta_coefficients_J_mol_K
            if power > 1
        )
        if with_hessian else 0.0
    )
    delta_g = omega - eta * temperature_K
    derivative_scale = domega - deta * temperature_K
    if with_hessian:
        assert second_derivative is not None
        second_derivative = (
            np.outer(derivative, derivative)
            * (ddomega - ddeta * temperature_K)
            + second_derivative * derivative_scale
        )
    derivative *= derivative_scale
    pair_key = frozenset((parameter.first_oxide, parameter.second_oxide))
    for ternary in block.ternary_parameters:
        if pair_key != frozenset((ternary.first_oxide, ternary.second_oxide)):
            continue
        numerator = float(equivalent_fractions[
            name_index[ternary.numerator_oxide]
        ])
        denominator = math.fsum(
            float(equivalent_fractions[name_index[name]])
            for name in ternary.denominator_oxides
        )
        if denominator <= 0.0:
            raise ArithmeticError("MQM ternary correction has an empty basis")
        ratio = numerator / denominator
        correction = ternary.coefficient_J_mol * ratio**ternary.power
        derivative_ratio = np.zeros(len(block.free_pool), dtype=float)
        # For r=Y_Al/(Y_Ca+Y_Al), with C=Y_Ca+Y_Al,
        # dr/dY_Ca=-Y_Al/C² and dr/dY_Al=Y_Ca/C². Thus the
        # -88144*r² correction contributes +176288*Y_Al²/C³ and
        # -176288*Y_Ca*Y_Al/C³ to those two partials. For
        # s=Y_Ca/C, ds/dY_Ca=Y_Al/C² and ds/dY_Al=-Y_Ca/C²,
        # so -48668*s contributes -48668*Y_Al/C² and
        # +48668*Y_Ca/C². The quotient rule below gives these
        # derivatives directly from the declared numerator and basis.
        for index in range(len(block.free_pool)):
            name = block.free_pool[index]
            derivative_ratio[index] = (
                (1.0 / denominator if name == ternary.numerator_oxide else 0.0)
                - numerator / denominator**2
                * (1.0 if name in ternary.denominator_oxides else 0.0)
            )
        derivative += (
            ternary.coefficient_J_mol
            * ternary.power
            * ratio ** (ternary.power - 1)
            * derivative_ratio
        )
        if with_hessian:
            assert second_derivative is not None
            denominator_mask = np.asarray(
                [name in ternary.denominator_oxides for name in block.free_pool],
                dtype=float,
            )
            numerator_mask = np.zeros(len(block.free_pool), dtype=float)
            numerator_mask[name_index[ternary.numerator_oxide]] = 1.0
            ratio_hessian = (
                -(
                    np.outer(numerator_mask, denominator_mask)
                    + np.outer(denominator_mask, numerator_mask)
                ) / denominator**2
                + 2.0 * numerator / denominator**3
                * np.outer(denominator_mask, denominator_mask)
            )
            correction_first = (
                ternary.coefficient_J_mol * ternary.power
                * ratio ** (ternary.power - 1)
            )
            correction_second = (
                ternary.coefficient_J_mol * ternary.power
                * (ternary.power - 1) * ratio ** (ternary.power - 2)
                if ternary.power > 1 else 0.0
            )
            second_derivative += (
                correction_second * np.outer(derivative_ratio, derivative_ratio)
                + correction_first * ratio_hessian
            )
        omega += correction
        delta_g += correction
    if with_hessian:
        assert second_derivative is not None
        return delta_g, omega, derivative, second_derivative
    return delta_g, omega, derivative


def _mqm_solve_multicomponent_pair_fractions(
    equivalent_fractions: np.ndarray,
    delta_g: np.ndarray,
    omega_g: np.ndarray,
    temperature_K: float,
) -> np.ndarray:
    """Solve all pair mass balances from positive homopair fractions."""
    component_count = equivalent_fractions.size
    if component_count == 1:
        return np.ones((1, 1), dtype=float)
    rt = _R_J_MOL_K * temperature_K
    log_association = np.clip(-delta_g / (2.0 * rt), -650.0, 650.0)
    association = np.exp(log_association)
    np.fill_diagonal(association, 0.0)
    log_u = 0.5 * (
        np.log(equivalent_fractions)
        - np.log1p(np.sum(association, axis=1))
    )

    def balances(
        value: np.ndarray,
        interactions: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        u = np.exp(np.clip(value, -350.0, 350.0))
        cross = interactions * np.outer(u, u)
        calculated = u * u + np.sum(cross, axis=1)
        jacobian = cross.copy()
        np.fill_diagonal(
            jacobian,
            2.0 * u * u + np.sum(cross, axis=1),
        )
        residual = np.log(calculated) - np.log(equivalent_fractions)
        jacobian /= calculated[:, None]
        return residual, jacobian, u

    def convex_merit(
        value: np.ndarray,
        interactions: np.ndarray,
    ) -> tuple[float, np.ndarray, np.ndarray]:
        u = np.exp(np.clip(value, -350.0, 350.0))
        cross = interactions * np.outer(u, u)
        calculated = u * u + np.sum(cross, axis=1)
        gradient = calculated - equivalent_fractions
        hessian = cross.copy()
        np.fill_diagonal(
            hessian,
            2.0 * u * u + np.sum(cross, axis=1),
        )
        objective = (
            0.5 * float(np.dot(u, u))
            + float(np.sum(np.triu(cross, 1)))
            - float(np.dot(equivalent_fractions, value))
        )
        return objective, gradient, hessian

    def saturated_binary_solution() -> np.ndarray:
        """Solve a stalled binary limit in log pair or homopair coordinates."""
        y0, y1 = map(float, equivalent_fractions)
        log_k = -float(delta_g[0, 1]) / rt
        smallest = float(np.nextafter(0.0, 1.0))
        pairs = np.zeros((2, 2), dtype=float)
        if log_k <= 0.0:
            log_y0, log_y1 = math.log(y0), math.log(y1)
            low = 0.5 * (log_k + log_y0 + log_y1) - 64.0
            high = min(log_y0, log_y1)

            def log_balance(log_q: float) -> float:
                ratio0 = math.exp(log_q - log_y0)
                ratio1 = math.exp(log_q - log_y1)
                if ratio0 >= 1.0 or ratio1 >= 1.0:
                    return math.inf
                return (
                    2.0 * log_q
                    - log_y0 - math.log1p(-ratio0)
                    - log_y1 - math.log1p(-ratio1)
                    - log_k
                )

            while log_balance(low) >= 0.0:
                low -= 64.0
            for _ in range(128):
                middle = 0.5 * (low + high)
                if log_balance(middle) < 0.0:
                    low = middle
                else:
                    high = middle
            q = max(math.exp(0.5 * (low + high)), smallest)
            pairs[0, 0] = max(y0 - q, smallest)
            pairs[1, 1] = max(y1 - q, smallest)
        else:
            small_index = 0 if y0 <= y1 else 1
            large_index = 1 - small_index
            y_small = min(y0, y1)
            y_large = max(y0, y1)
            log_y_small = math.log(y_small)
            difference = y_large - y_small
            log_difference = math.log(difference) if difference > 0.0 else -math.inf
            low = log_y_small - log_k - 64.0
            high = log_y_small

            def log_homopair_balance(log_s: float) -> float:
                ratio = math.exp(log_s - log_y_small)
                if ratio >= 1.0:
                    return -math.inf
                log_q = log_y_small + math.log1p(-ratio)
                return (
                    2.0 * log_q - log_s
                    - float(np.logaddexp(log_difference, log_s))
                    - log_k
                )

            while log_homopair_balance(low) <= 0.0:
                low -= 64.0
            for _ in range(128):
                middle = 0.5 * (low + high)
                if log_homopair_balance(middle) > 0.0:
                    low = middle
                else:
                    high = middle
            log_s = 0.5 * (low + high)
            homopair_small = max(math.exp(max(log_s, math.log(smallest))), smallest)
            q = max(y_small - homopair_small, 0.0)
            pairs[small_index, small_index] = homopair_small
            pairs[large_index, large_index] = difference + homopair_small
        pairs[0, 1] = pairs[1, 0] = max(2.0 * q, smallest)
        return pairs

    def solve_balance(
        start: np.ndarray,
        interactions: np.ndarray,
    ) -> np.ndarray | None:
        value = start.copy()
        for _ in range(100):
            residual, jacobian, _u = balances(value, interactions)
            norm = float(np.max(np.abs(residual)))
            if norm <= 2.0e-14:
                break
            try:
                step = np.linalg.solve(jacobian, residual)
            except np.linalg.LinAlgError:
                step, *_ = np.linalg.lstsq(jacobian, residual, rcond=None)
            accepted = False
            damping = 1.0
            while damping >= 2.0**-24:
                trial = value - damping * step
                trial_residual, _trial_jacobian, _trial_u = balances(
                    trial, interactions
                )
                if float(np.max(np.abs(trial_residual))) < norm:
                    value = trial
                    accepted = True
                    break
                damping *= 0.5
            if not accepted:
                # Preserve the legacy near-root exit for the initial solve so
                # converged v2/v3 results retain their exact floating-point path.
                if norm <= 1.0e-11:
                    break
                objective, gradient, hessian = convex_merit(
                    value, interactions
                )
                try:
                    step = np.linalg.solve(hessian, gradient)
                except np.linalg.LinAlgError:
                    step, *_ = np.linalg.lstsq(hessian, gradient, rcond=None)
                descent = float(np.dot(gradient, step))
                damping = 1.0
                while damping >= 2.0**-24:
                    trial = value - damping * step
                    trial_objective, _trial_gradient, _trial_hessian = (
                        convex_merit(trial, interactions)
                    )
                    if trial_objective <= (
                        objective - 1.0e-4 * damping * descent
                    ):
                        value = trial
                        accepted = True
                        break
                    damping *= 0.5
                if not accepted:
                    return None
        else:
            return None
        residual, _jacobian, _u = balances(value, interactions)
        return value if float(np.max(np.abs(residual))) <= 1.0e-10 else None

    solution = solve_balance(log_u, association)
    if solution is None:
        effective_eta = (omega_g - delta_g) / temperature_K

        def association_at(temperature: float) -> np.ndarray:
            if temperature == temperature_K:
                return association
            delta_at_temperature = omega_g - effective_eta * temperature
            current = np.exp(np.clip(
                -delta_at_temperature / (2.0 * _R_J_MOL_K * temperature),
                -650.0,
                650.0,
            ))
            np.fill_diagonal(current, 0.0)
            return current

        # The original Newton path remains authoritative when it converges.
        # On a stall, continue the exact balances from 1600 K in temperature;
        # every stage uses the same published omega and eta and the final stage
        # uses the requested temperature's unmodified association matrix.
        for start_temperature in (1600.0, 3000.0):
            for intervals in (8, 16, 32, 64, 128):
                stage_interactions = association_at(start_temperature)
                stage_solution = solve_balance(
                    0.5 * (
                        np.log(equivalent_fractions)
                        - np.log1p(np.sum(stage_interactions, axis=1))
                    ),
                    stage_interactions,
                )
                if stage_solution is None:
                    continue
                current_solution = stage_solution
                for next_temperature in np.linspace(
                    start_temperature, temperature_K, intervals + 1
                )[1:]:
                    stage_interactions = association_at(float(next_temperature))
                    current_solution = solve_balance(
                        current_solution, stage_interactions
                    )
                    if current_solution is None:
                        break
                if current_solution is not None:
                    solution = current_solution
                    break
            if solution is not None:
                break
        if solution is None:
            # The exact convex balances can be too ill-conditioned for a
            # damped Newton step near a fully ordered pair distribution.
            # Retry the same log-homopair residual with the existing
            # least-squares solver; retain the pair-balance acceptance bound.
            refined = least_squares(
                lambda value: balances(value, association)[0],
                log_u,
                jac=lambda value: balances(value, association)[1],
                x_scale="jac",
                xtol=1.0e-14,
                ftol=1.0e-14,
                gtol=1.0e-14,
                max_nfev=1000,
            )
            refined_residual, _refined_jacobian, _refined_u = balances(
                refined.x, association
            )
            if float(np.max(np.abs(refined_residual))) <= 1.0e-10:
                solution = refined.x
        if solution is None:
            if component_count == 2:
                return saturated_binary_solution()
            raise ArithmeticError("MQM pair-fraction balance did not descend")

    log_u = solution
    residual, _jacobian, u = balances(log_u, association)
    if float(np.max(np.abs(residual))) > 1.0e-10:
        raise ArithmeticError("MQM pair-fraction balance did not converge")
    cross = association * np.outer(u, u)
    pairs = 2.0 * cross
    np.fill_diagonal(pairs, u * u)
    return pairs


def _mqm_multicomponent_pool_core(
    pool_moles: np.ndarray,
    temperature_K: float,
    block: MqmCandidateBlock,
    *,
    insertion_potentials: bool = True,
    with_hessian: bool = False,
) -> (
    tuple[float, np.ndarray, np.ndarray, np.ndarray, float]
    | tuple[float, np.ndarray, np.ndarray, np.ndarray, float, np.ndarray]
):
    """Return ``gE, μE, Y, p_ij, hE`` for the Toop-interpolated free pool.

    For free-oxide amounts n_i and coordination numbers z_i, equivalent
    fractions are Y_i=z_i*n_i/sum(z*n). The normalized pair fractions obey
    sum(p_ij)=1 and Y_i=p_ii+1/2*sum(j!=i,p_ij). Pair equilibrium for the
    exchange reaction (i-i)+(j-j)=2(i-j) is
    p_ij^2/(4*p_ii*p_jj)=exp(-Δg_ij/(R*T)); p_ii=u_i^2 and
    p_ij=2*exp(-Δg_ij/(2*R*T))*u_i*u_j solve that relation together with the
    component balances.

    The minimized pair excess per mole of oxide formula units is
    (sum(z*n)/(2*sum(n))) * [R*T*sum(i<=j,p_ij*ln(p_ij/((2-δ_ij)*Y_i*Y_j)))
    + 1/2*sum(i<j,p_ij*Δg_ij)]. The logarithm arguments are dimensionless;
    Δg and R*T are J/mol of pair exchange, so gE and its partial potentials
    are J/mol oxide. Wu's Toop rule evaluates every silica-basic binary
    ω(Y_SiO2),η(Y_SiO2) at the full-pool Y_SiO2. For a basic-basic pair it
    evaluates that binary at Y_first/(Y_first+Y_second). This uses the
    published pair coefficients only and adds no fitted ternary term.

    In a two-oxide limit, the pair balances reduce to Wu's binary q equation
    with p_ij=2q, p_ii=Y_i-q and p_jj=Y_j-q; the expression above is then the
    published binary pair Gibbs expression. The MgO–SiO2 limit calls its
    original evaluator directly, preserving that implementation exactly.
    """
    oxide_count = len(block.free_pool)
    moles = np.asarray(pool_moles, dtype=float)
    if moles.shape != (oxide_count,) or np.any(moles < 0.0):
        raise ValueError("MQM free-pool moles must be a nonnegative pool vector")
    total_moles = float(np.sum(moles))
    mu = np.zeros(oxide_count, dtype=float)
    equivalent = np.zeros(oxide_count, dtype=float)
    pair_fractions = np.zeros((oxide_count, oxide_count), dtype=float)
    if total_moles <= 0.0:
        result = (0.0, mu, equivalent, pair_fractions, 0.0)
        return (*result, np.zeros((oxide_count, oxide_count), dtype=float)) \
            if with_hessian else result

    coordination = np.asarray(block.coordination_numbers, dtype=float)
    pair_basis = float(np.dot(coordination, moles))
    active = np.flatnonzero(moles > 0.0)
    equivalent = coordination * moles / pair_basis
    if active.size == 1:
        pair_fractions[active[0], active[0]] = 1.0
        if insertion_potentials:
            for index in range(oxide_count):
                if index == active[0]:
                    continue
                step = total_moles * 1.0e-6
                perturbed = moles.copy()
                perturbed[index] = step
                perturbed_g, *_ = _mqm_multicomponent_pool_core(
                    perturbed,
                    temperature_K,
                    block,
                    insertion_potentials=False,
                )
                mu[index] = (
                    (total_moles + step) * perturbed_g
                ) / step
        result = (0.0, mu, equivalent, pair_fractions, 0.0)
        return (*result, np.zeros((oxide_count, oxide_count), dtype=float)) \
            if with_hessian else result

    active_names = tuple(block.free_pool[index] for index in active)
    active_y = equivalent[active]
    interaction_by_pair = {
        frozenset((parameter.first_oxide, parameter.second_oxide)): parameter
        for parameter in block.pair_parameters
    }
    delta = np.zeros((active.size, active.size), dtype=float)
    omega = np.zeros_like(delta)
    delta_gradient: dict[tuple[int, int], np.ndarray] = {}
    delta_hessian: dict[tuple[int, int], np.ndarray] = {}
    for local_i, name_i in enumerate(active_names):
        for local_j in range(local_i + 1, active.size):
            name_j = active_names[local_j]
            parameter = interaction_by_pair.get(frozenset((name_i, name_j)))
            # V4 is derived from the published binaries and has no published
            # parameters for Na/K with Ca/Mg/Fe or Na-K. Those Toop binary
            # limits are ideal, so their exchange energy and gradient stay 0.
            if parameter is None:
                continue
            pair_value = _mqm_candidate_pair_value(
                parameter,
                equivalent,
                block,
                temperature_K,
                with_hessian=with_hessian,
            )
            if with_hessian:
                pair_delta, pair_omega, pair_gradient, pair_hessian = pair_value
                delta_hessian[(local_i, local_j)] = pair_hessian
            else:
                pair_delta, pair_omega, pair_gradient = pair_value
            delta[local_i, local_j] = pair_delta
            delta[local_j, local_i] = pair_delta
            omega[local_i, local_j] = pair_omega
            omega[local_j, local_i] = pair_omega
            delta_gradient[(local_i, local_j)] = pair_gradient

    active_pairs = _mqm_solve_multicomponent_pair_fractions(
        active_y, delta, omega, temperature_K
    )
    for local_i, global_i in enumerate(active):
        for local_j, global_j in enumerate(active):
            pair_fractions[global_i, global_j] = active_pairs[local_i, local_j]

    pair_entropy_terms = []
    for local_i, global_i in enumerate(active):
        pair = float(active_pairs[local_i, local_i])
        y_i = float(active_y[local_i])
        pair_entropy_terms.append(pair * math.log(pair / (y_i * y_i)))
        for local_j in range(local_i + 1, active.size):
            pair = float(active_pairs[local_i, local_j])
            y_j = float(active_y[local_j])
            pair_entropy_terms.append(
                pair * math.log(pair / (2.0 * y_i * y_j))
            )
    pair_entropy = math.fsum(pair_entropy_terms)
    pair_interaction = math.fsum(
        float(active_pairs[i, j]) * float(delta[i, j]) / 2.0
        for i in range(active.size)
        for j in range(i + 1, active.size)
    )
    pair_objective = (
        _R_J_MOL_K * temperature_K * pair_entropy + pair_interaction
    )
    pair_count_per_formula_mole = pair_basis / (2.0 * total_moles)
    g_excess = pair_count_per_formula_mole * pair_objective

    # Write the bracketed pair objective as Φ(Y,p), with constraints
    # Y_i = p_ii + 1/2 Σ_{j!=i} p_ij. At pair equilibrium, the envelope
    # theorem removes dp_ij/dY_k. The diagonal stationarity multiplier is
    # RT[ln(p_ii/Y_i²)+1]; differentiating the explicit Y denominators adds
    # -2RT, so ∂Φ/∂Y_i = RT ln(p_ii/Y_i²) - RT, plus the explicit interaction
    # derivative 1/2 Σ_{a<b} p_ab ∂Δg_ab/∂Y_i. The common -RT vanishes in the
    # simplex projection below because Σ_i Y_i=1.
    #
    # The interaction derivative follows the Toop coordinate r: for a
    # silica-basic pair r=Y_SiO2, so dr/dY_SiO2=1. For a basic-basic pair
    # with c=Y_a+Y_b, the named-component coordinate r=Y_a/c has derivatives
    # dr/dY_a=Y_b/c² and dr/dY_b=-Y_a/c²; when r=Y_b/c these derivatives
    # are -Y_b/c² and Y_a/c². _mqm_candidate_pair_value applies this chain
    # rule and returns each ∂Δg_ab/∂Y_i in J/mol.
    #
    # With B=Σ_i z_i n_i, N=Σ_i n_i, and Y_i=z_i n_i/B, the extensive excess
    # Gibbs energy is N*gE=B*Φ/2. Since ∂Y_k/∂n_i=z_i(δ_ik-Y_k)/B,
    # μ_i,E=∂(N*gE)/∂n_i = z_i/2[Φ + ∂Φ/∂Y_i - Σ_k Y_k∂Φ/∂Y_k].
    # Y, p, and z are dimensionless; Φ and its Y derivatives are J/mol pair
    # exchange, so μ_i,E is J/mol oxide. Omitting the common -RT in the stored
    # gradient is exact because it cancels in the displayed simplex
    # projection.
    objective_gradient = np.zeros(oxide_count, dtype=float)
    for local_i, global_i in enumerate(active):
        diagonal_pair = float(active_pairs[local_i, local_i])
        y_i = float(active_y[local_i])
        objective_gradient[global_i] += (
            _R_J_MOL_K * temperature_K
            * math.log(diagonal_pair / (y_i * y_i))
        )
        for local_j in range(local_i + 1, active.size):
            global_j = active[local_j]
            pair = float(active_pairs[local_i, local_j])
            gradient = delta_gradient.get((local_i, local_j))
            if gradient is not None:
                objective_gradient += 0.5 * pair * gradient
    simplex_projection = float(np.dot(equivalent, objective_gradient))
    for global_i in active:
        mu[global_i] = (
            coordination[global_i]
            * 0.5
            * (
                pair_objective
                + objective_gradient[global_i]
                - simplex_projection
            )
        )

    hessian = np.zeros((oxide_count, oxide_count), dtype=float)
    if with_hessian:
        # Implicitly differentiate Y_i=u_i²+Σ_j A_ij*u_i*u_j, then apply the
        # chain rule from equivalent fractions to oxide moles. M is
        # ∂Y/∂ln(u), and C is the explicit Y derivative through A(Y).
        # The result has J/mol² units; ideal-pair parameters give zero after
        # simplex projection, which is the limiting sanity check.
        pair_cross = active_pairs.copy() / 2.0
        np.fill_diagonal(pair_cross, 0.0)
        pair_balance_jacobian = pair_cross.copy()
        np.fill_diagonal(
            pair_balance_jacobian,
            2.0 * np.diag(active_pairs) + np.sum(pair_cross, axis=1),
        )
        explicit_y_derivative = np.zeros_like(pair_balance_jacobian)
        for (local_i, local_j), pair_gradient in delta_gradient.items():
            derivative_log_association = (
                -pair_gradient[active] / (2.0 * _R_J_MOL_K * temperature_K)
            )
            explicit_y_derivative[local_i] += (
                pair_cross[local_i, local_j] * derivative_log_association
            )
            explicit_y_derivative[local_j] += (
                pair_cross[local_i, local_j] * derivative_log_association
            )
        dlog_u_dy = np.linalg.solve(
            pair_balance_jacobian,
            np.eye(active.size, dtype=float) - explicit_y_derivative,
        )
        objective_hessian = 2.0 * _R_J_MOL_K * temperature_K * (
            dlog_u_dy - np.diag(1.0 / active_y)
        )
        for (local_i, local_j), pair_gradient in delta_gradient.items():
            gradient = pair_gradient[active]
            pair = float(active_pairs[local_i, local_j])
            pair_derivative = pair * (
                dlog_u_dy[local_i]
                + dlog_u_dy[local_j]
                - gradient / (2.0 * _R_J_MOL_K * temperature_K)
            )
            second = delta_hessian[(local_i, local_j)][
                np.ix_(active, active)
            ]
            objective_hessian += 0.5 * (
                np.outer(gradient, pair_derivative) + pair * second
            )
        objective_hessian = 0.5 * (
            objective_hessian + objective_hessian.T
        )
        q_y = objective_hessian @ active_y
        projected_hessian = (
            objective_hessian
            - q_y[:, None]
            - q_y[None, :]
            + float(np.dot(active_y, q_y))
        )
        active_coordination = coordination[active]
        hessian[np.ix_(active, active)] = (
            np.outer(active_coordination, active_coordination)
            * projected_hessian / (2.0 * pair_basis)
        )

    omega_pair_term = math.fsum(
        float(active_pairs[i, j]) * float(omega[i, j]) / 2.0
        for i in range(active.size)
        for j in range(i + 1, active.size)
    )
    enthalpy_excess = pair_count_per_formula_mole * omega_pair_term
    if insertion_potentials:
        base_extensive = total_moles * g_excess
        for index in range(oxide_count):
            if moles[index] > 0.0:
                continue
            step = total_moles * 1.0e-6
            perturbed = moles.copy()
            perturbed[index] = step
            perturbed_g, *_ = _mqm_multicomponent_pool_core(
                perturbed,
                temperature_K,
                block,
                insertion_potentials=False,
            )
            mu[index] = (
                (total_moles + step) * perturbed_g - base_extensive
            ) / step
    result = (g_excess, mu, equivalent, pair_fractions, enthalpy_excess)
    return (*result, hessian) if with_hessian else result


def _mqm_multicomponent_pool_state(
    pool_moles: np.ndarray,
    temperature_K: float,
    block: MqmCandidateBlock,
    *,
    with_hessian: bool = True,
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray, float]:
    """Return excess G, μ, Hessian, equivalent fractions, and excess H."""
    moles = np.asarray(pool_moles, dtype=float)
    count = len(block.free_pool)
    hessian = np.zeros((count, count), dtype=float)
    mu = np.zeros(count, dtype=float)
    active_names = {
        block.free_pool[index]
        for index in np.flatnonzero(moles > 0.0)
    }
    # The original binary helper remains the exact MgO–SiO2 implementation.
    # This makes that published sub-binary byte-for-byte behavior unchanged.
    if active_names <= {"MgO", "SiO2"}:
        name_index = {name: index for index, name in enumerate(block.free_pool)}
        n_mgo = float(moles[name_index["MgO"]])
        n_sio2 = float(moles[name_index["SiO2"]])
        g, mu_mgo, mu_sio2, gpp, y = _mqm_free_pool_state(
            n_mgo, n_sio2, temperature_K
        )
        mu[name_index["MgO"]] = mu_mgo
        mu[name_index["SiO2"]] = mu_sio2
        total = n_mgo + n_sio2
        if (
            with_hessian and total > 0.0
            and n_mgo > 0.0 and n_sio2 > 0.0
        ):
            mg_index, si_index = name_index["MgO"], name_index["SiO2"]
            x_mgo = 1.0 - y
            hessian[mg_index, mg_index] = gpp * y * y / total
            hessian[mg_index, si_index] = -gpp * y * x_mgo / total
            hessian[si_index, mg_index] = hessian[mg_index, si_index]
            hessian[si_index, si_index] = gpp * x_mgo * x_mgo / total
        equivalent = np.zeros(count, dtype=float)
        pair_fractions = np.zeros((count, count), dtype=float)
        if total > 0.0:
            z = np.asarray(block.coordination_numbers, dtype=float)
            equivalent = z * moles / float(np.dot(z, moles))
        enthalpy = 0.0
        if total > 0.0:
            from openimcc.mqm_mgo_sio2 import _mixing_enthalpy_j_mol
            enthalpy = _mixing_enthalpy_j_mol(y, temperature_K)
        return g, mu, hessian, equivalent, enthalpy

    core_result = _mqm_multicomponent_pool_core(
        moles,
        temperature_K,
        block,
        with_hessian=with_hessian,
    )
    if with_hessian:
        g, mu, equivalent, _pairs, enthalpy, hessian = core_result
    else:
        g, mu, equivalent, _pairs, enthalpy = core_result
    return g, mu, hessian, equivalent, enthalpy


def _mqm_candidate_excess_hessian(
    species_x: np.ndarray,
    temperature_K: float,
    parent_names: Sequence[str],
    mqm_strength: float = 1.0,
    mqm_candidate: MqmCandidateBlock | None = None,
) -> tuple[np.ndarray, float, float]:
    """Return the full-species Gibbs Hessian and free-pool excess state."""
    hessian = np.zeros((species_x.size, species_x.size), dtype=float)
    if mqm_candidate is not None and mqm_candidate.pair_parameters:
        pool_moles, mapping = _mqm_candidate_pool_moles_from_parents(
            species_x[:len(parent_names)], parent_names, mqm_candidate
        )
        pool_parent_indices = [parent_index for _, parent_index, _ in mapping]
        pool_parameter_indices = [pool_index for pool_index, _, _ in mapping]
        multipliers = np.asarray([item[2] for item in mapping], dtype=float)
        g, _mu, pool_hessian, equivalent, _enthalpy = (
            _mqm_multicomponent_pool_state(
                pool_moles, temperature_K, mqm_candidate
            )
        )
        parent_hessian = pool_hessian[
            np.ix_(pool_parameter_indices, pool_parameter_indices)
        ]
        if np.all(multipliers == 1.0):
            hessian[np.ix_(pool_parent_indices, pool_parent_indices)] = (
                parent_hessian * mqm_strength
            )
        else:
            _g_basis, _mu_basis, basis_hessian = (
                _mqm_candidate_component_basis_correction(
                    pool_moles, mqm_candidate, temperature_K
                )
            )
            hessian[np.ix_(pool_parent_indices, pool_parent_indices)] = (
                parent_hessian * np.outer(multipliers, multipliers)
                + basis_hessian[
                    np.ix_(pool_parameter_indices, pool_parameter_indices)
                ]
            ) * mqm_strength
        si_index = mqm_candidate.free_pool.index("SiO2")
        return hessian, g * mqm_strength, float(equivalent[si_index])
    mg_index = parent_names.index("MgO") if "MgO" in parent_names else None
    si_index = parent_names.index("SiO2") if "SiO2" in parent_names else None
    if mg_index is None or si_index is None:
        return hessian, 0.0, 0.0
    n_mgo = float(species_x[mg_index])
    n_sio2 = float(species_x[si_index])
    g, _mu_mgo, _mu_sio2, gpp, y = _mqm_free_pool_state(
        n_mgo, n_sio2, temperature_K
    )
    g *= mqm_strength
    gpp *= mqm_strength
    total = n_mgo + n_sio2
    if total > 0.0 and n_mgo > 0.0 and n_sio2 > 0.0:
        x_mgo = 1.0 - y
        hessian[mg_index, mg_index] = gpp * y * y / total
        hessian[mg_index, si_index] = -gpp * y * x_mgo / total
        hessian[si_index, mg_index] = hessian[mg_index, si_index]
        hessian[si_index, si_index] = gpp * x_mgo * x_mgo / total
    return hessian, g, y


def _mqm_candidate_gibbs_j_mol(
    species_x: np.ndarray,
    lnK: np.ndarray,
    S: np.ndarray,
    temperature_K: float,
    parent_names: Sequence[str],
    mqm_candidate: MqmCandidateBlock | None = None,
) -> float:
    """Return the MQM candidate Gibbs energy per mole of feed oxides.

    At fixed analytical feed the parent standard-state terms are common to
    every root and cancel. The remaining Gibbs energy per total-species mole
    is RT*(sum(x*ln(x)) - sum(x_complex*lnK)) plus the free-pool excess term.
    Divide by D, the oxide formula units per total-species mole, to compare
    roots on the same feed basis. Each term before division is J/mol total
    species, and D is dimensionless.
    """
    n_parent = len(parent_names)
    complex_x = species_x[n_parent:]
    species_entropy_and_standard = math.fsum(
        float(amount) * math.log(float(amount))
        for amount in species_x if amount > 0.0
    ) - math.fsum(
        float(amount) * float(log_k)
        for amount, log_k in zip(complex_x, lnK, strict=True)
    )
    D = 1.0 + float(np.sum((S - 1.0) * complex_x))
    if not math.isfinite(D) or D <= 0.0:
        return float("inf")

    excess_per_species_mole = 0.0
    if mqm_candidate is not None and mqm_candidate.pair_parameters:
        pool_moles, _mapping = _mqm_candidate_pool_moles_from_parents(
            species_x[:n_parent], parent_names, mqm_candidate
        )
        g_excess, _mu, _hessian, _equivalent, _enthalpy = (
            _mqm_multicomponent_pool_state(
                pool_moles,
                temperature_K,
                mqm_candidate,
                with_hessian=False,
            )
        )
        excess_per_species_mole = float(np.sum(pool_moles)) * g_excess
        if any(
            multiplier != 1.0
            for multiplier in mqm_candidate.component_moles_per_parent_mole
        ):
            basis_gibbs, _basis_mu, _basis_hessian = (
                _mqm_candidate_component_basis_correction(
                    pool_moles, mqm_candidate, temperature_K
                )
            )
            excess_per_species_mole += basis_gibbs
    elif "MgO" in parent_names and "SiO2" in parent_names:
        mg_index = parent_names.index("MgO")
        si_index = parent_names.index("SiO2")
        n_mgo = float(species_x[mg_index])
        n_sio2 = float(species_x[si_index])
        g_excess, _mu_mgo, _mu_sio2, _gpp, _y = _mqm_free_pool_state(
            n_mgo, n_sio2, temperature_K
        )
        excess_per_species_mole = (n_mgo + n_sio2) * g_excess

    return (
        _R_J_MOL_K * temperature_K * species_entropy_and_standard
        + excess_per_species_mole
    ) / D


def _minimum_gibbs_stable_mqm_root(
    roots: Sequence[tuple[Any, float]],
    gibbs_energy: Callable[[Any], float],
    stability_tolerance: float,
) -> Any | None:
    """Choose the least-G root only after filtering unstable stationary roots."""
    stable_roots = [
        root
        for root, minimum_eigenvalue in roots
        if not math.isnan(minimum_eigenvalue)
        and minimum_eigenvalue >= -stability_tolerance
    ]
    if not stable_roots:
        return None
    return min(stable_roots, key=gibbs_energy)


def _mqm_candidate_pool_tangent_plane_minimum(
    pool_moles: np.ndarray,
    temperature_K: float,
    block: MqmCandidateBlock,
) -> tuple[float, np.ndarray]:
    """Return the lowest free-pool TPD and its full-pool trial composition.

    The minimization covers the active oxide simplex and starts from the
    current pool, its vertices, its center, and all edge midpoints. SLSQP is
    used only after a speciation root converges, never inside the mass-action
    residual. The measured quantity and tolerance are both J/mol oxide.
    """
    amounts = np.asarray(pool_moles, dtype=float)
    total = float(np.sum(amounts))
    active = np.flatnonzero(amounts > 0.0)
    if total <= 0.0 or active.size < 2:
        composition = np.zeros(len(block.free_pool), dtype=float)
        if total > 0.0:
            composition[active] = amounts[active] / total
        return 0.0, composition
    current = amounts[active] / total
    pool_state = _mqm_multicomponent_pool_state(
        amounts, temperature_K, block, with_hessian=False
    )
    mu_excess = pool_state[1][active]
    rt = _R_J_MOL_K * temperature_K
    mu_reference = rt * np.log(current) + mu_excess
    count = active.size
    tangent_plane_cache: dict[bytes, tuple[float, np.ndarray]] = {}

    def gibbs_mix_state(
        composition: np.ndarray,
    ) -> tuple[float, np.ndarray, np.ndarray]:
        values = np.asarray(composition, dtype=float)
        if np.any(values < -1.0e-10):
            return float("inf"), np.zeros(count, dtype=float), np.zeros(count)
        values = np.maximum(values, 0.0)
        subtotal = float(np.sum(values))
        if subtotal <= 0.0:
            return float("inf"), np.zeros(count, dtype=float), np.zeros(count)
        normalized = values / subtotal
        full = np.zeros(len(block.free_pool), dtype=float)
        full[active] = normalized
        g_excess, mu_excess, *_ = _mqm_multicomponent_pool_core(
            full, temperature_K, block, insertion_potentials=False
        )
        ideal = math.fsum(
            float(value) * math.log(float(value))
            for value in normalized if value > 0.0
        )
        gradient_composition = normalized
        if np.any(gradient_composition == 0.0):
            # The ideal-mixing derivative is singular at a simplex face. Use
            # a trace-sized interior point only for the gradient; the objective
            # remains evaluated at the exact requested composition.
            gradient_composition = np.maximum(gradient_composition, 1.0e-12)
            gradient_composition /= float(np.sum(gradient_composition))
            gradient_full = np.zeros(len(block.free_pool), dtype=float)
            gradient_full[active] = gradient_composition
            _gradient_g, gradient_mu, *_ = _mqm_multicomponent_pool_core(
                gradient_full,
                temperature_K,
                block,
                insertion_potentials=False,
            )
        else:
            gradient_mu = mu_excess
        gradient = (
            rt * (np.log(gradient_composition) + 1.0)
            + gradient_mu[active]
            - mu_reference
        )
        gradient -= float(np.dot(gradient, normalized))
        gradient /= subtotal
        return rt * ideal + g_excess, gradient, normalized

    current_gibbs, _current_gradient, _current = gibbs_mix_state(current)
    baseline = current_gibbs - float(np.dot(mu_reference, current))

    def tangent_plane_state(
        composition: np.ndarray,
    ) -> tuple[float, np.ndarray]:
        values = np.asarray(composition, dtype=float)
        key = values.tobytes()
        cached = tangent_plane_cache.get(key)
        if cached is not None:
            return cached
        gibbs, gradient, normalized = gibbs_mix_state(values)
        if not math.isfinite(gibbs):
            result = (float("inf"), gradient)
        else:
            result = (
                gibbs - float(np.dot(mu_reference, normalized)) - baseline,
                gradient,
            )
        tangent_plane_cache[key] = result
        return result

    def tangent_plane(composition: np.ndarray) -> float:
        return tangent_plane_state(composition)[0]

    starts = [current, np.full(count, 1.0 / count)]
    starts.extend(np.eye(count, dtype=float))
    for first in range(count):
        for second in range(first + 1, count):
            midpoint = np.zeros(count, dtype=float)
            midpoint[first] = midpoint[second] = 0.5
            starts.append(midpoint)
    best_distance = float("inf")
    best_composition = current.copy()

    def record(composition: np.ndarray, distance: float) -> None:
        nonlocal best_distance, best_composition
        if math.isfinite(distance) and distance < best_distance:
            best_distance = distance
            best_composition = np.asarray(composition, dtype=float).copy()

    for start in starts:
        record(start, tangent_plane(start))
    constraints = ({"type": "eq", "fun": lambda value: float(np.sum(value) - 1.0)},)
    for start in starts:
        result = minimize(
            tangent_plane_state,
            start,
            method="SLSQP",
            jac=True,
            bounds=[(0.0, 1.0)] * count,
            constraints=constraints,
            options={"ftol": 1.0e-9, "maxiter": 100},
        )
        candidate = np.asarray(result.x, dtype=float)
        if candidate.shape == current.shape and np.all(np.isfinite(candidate)):
            candidate = np.maximum(candidate, 0.0)
            subtotal = float(np.sum(candidate))
            if subtotal > 0.0:
                candidate /= subtotal
                record(candidate, tangent_plane(candidate))

    full_composition = np.zeros(len(block.free_pool), dtype=float)
    full_composition[active] = best_composition
    return best_distance, full_composition


def _mqm_candidate_pool_tangent_plane_distance(
    pool_moles: np.ndarray,
    temperature_K: float,
    block: MqmCandidateBlock,
) -> float:
    """Return the lowest multicomponent free-pool tangent-plane distance."""
    distance, _composition = _mqm_candidate_pool_tangent_plane_minimum(
        pool_moles, temperature_K, block
    )
    return distance


def _mqm_candidate_full_liquid_tangent_plane_distance(
    reference_z: np.ndarray,
    parent_composition: np.ndarray,
    pool_trial: np.ndarray,
    nu: np.ndarray,
    lnK: np.ndarray,
    S: np.ndarray,
    temperature_K: float,
    tol: float,
    max_iter: int,
    parent_names: Sequence[str],
    block: MqmCandidateBlock,
) -> float:
    """Evaluate full-liquid TPD at the mapped free-pool witness."""
    # On the parent-composition simplex x, the tangent at reference x0 is
    # g(x0) + mu0·(x - x0), so TPD(x) = g(x) minus that plane. Here x is bulk
    # parent composition, while mu0 comes from free-parent activities plus
    # MQM excess potentials. Re-equilibrate retained associates at the mapped
    # pool witness: fixing them would evaluate a non-equilibrium slice, not
    # the full liquid Gibbs function. Gibbs, parent potentials and TPD are
    # J/mol oxide. This confirms the pool witness, not a global certificate.
    x_reference = np.asarray(parent_composition, dtype=float)
    reference_z = np.asarray(reference_z, dtype=float)
    n_parent = x_reference.size
    n_species = n_parent + lnK.size
    rt = _R_J_MOL_K * temperature_K
    reference_species = np.exp(reference_z)
    reference_mu = rt * reference_z[:n_parent]
    reference_pool, reference_mapping = _mqm_candidate_pool_moles_from_parents(
        reference_species[:n_parent], parent_names, block
    )
    _g, pool_mu, _hessian, _equivalent, _enthalpy = (
        _mqm_multicomponent_pool_state(
            reference_pool, temperature_K, block, with_hessian=False
        )
    )
    _basis_gibbs, basis_mu, _basis_hessian = (
        _mqm_candidate_component_basis_correction(
            reference_pool, block, temperature_K
        )
    )
    for pool_index, parent_index, multiplier in reference_mapping:
        reference_mu[parent_index] += (
            multiplier * pool_mu[pool_index] + basis_mu[pool_index]
        )
    reference_gibbs = _mqm_candidate_gibbs_j_mol(
        reference_species, lnK, S, temperature_K, parent_names, block
    )
    tangent_intercept = reference_gibbs - float(
        np.dot(reference_mu, x_reference)
    )

    # Keep logarithmic parent species defined when the witness lies on a face.
    composition_floor = 1.0e-14
    witness = np.maximum(np.asarray(pool_trial, dtype=float), composition_floor)
    witness /= float(np.sum(witness))

    lower = np.full(n_species, -200.0)
    upper = np.full(n_species, 100.0)
    solver_tol = min(tol, 1.0e-14)
    residual_tol = 2.0 * tol
    max_nfev = max(10, max_iter * (n_species + 1))
    log_change = np.log(witness / x_reference)
    start = reference_z.copy()
    start[:n_parent] += log_change
    if lnK.size:
        start[n_parent:] += nu.T @ log_change

    def residual_jacobian(value: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        residual, _species, _D, jacobian = _mqm_candidate_residual_jacobian(
            value, witness, nu, lnK, S, temperature_K, parent_names,
            mqm_candidate=block,
        )
        residual = residual.copy()
        jacobian = jacobian.copy()
        residual[:n_parent] /= witness
        jacobian[:n_parent] /= witness[:, None]
        return residual, jacobian

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            solved = least_squares(
                lambda value: residual_jacobian(value)[0],
                np.clip(start, lower, upper),
                jac=lambda value: residual_jacobian(value)[1],
                bounds=(lower, upper),
                method="trf",
                ftol=solver_tol,
                xtol=solver_tol,
                gtol=solver_tol,
                max_nfev=max_nfev,
            )
        residual, species, D, _jacobian = _mqm_candidate_residual_jacobian(
            solved.x, witness, nu, lnK, S, temperature_K, parent_names,
            mqm_candidate=block,
        )
    except (ValueError, FloatingPointError):
        return float("inf")

    residual_inf = float(np.linalg.norm(residual, ord=np.inf))
    relative_inf = (
        float(np.linalg.norm(residual[:n_parent] / (D * witness), ord=np.inf))
        if math.isfinite(D) and D > 0.0 else float("inf")
    )
    if (
        not solved.success or not math.isfinite(D) or D <= 0.0
        or residual_inf > residual_tol or relative_inf > tol
        or not np.all(np.isfinite(species))
    ):
        return float("inf")

    gibbs = _mqm_candidate_gibbs_j_mol(
        species, lnK, S, temperature_K, parent_names, block
    )
    return gibbs - float(np.dot(reference_mu, witness)) - tangent_intercept


def _mqm_candidate_residual_jacobian(
    z: np.ndarray,
    x_target: np.ndarray,
    nu: np.ndarray,
    lnK: np.ndarray,
    S: np.ndarray,
    temperature_K: float,
    parent_names: Sequence[str],
    mqm_strength: float = 1.0,
    mqm_candidate: MqmCandidateBlock | None = None,
) -> tuple[np.ndarray, np.ndarray, float, np.ndarray]:
    """Evaluate balances and mass action with the separate Wu Gibbs block."""
    n_parent = x_target.size
    n_complex = lnK.size
    parent_log = z[:n_parent]
    complex_log = z[n_parent:]
    parent_x = np.exp(parent_log)
    complex_x = np.exp(complex_log)
    species_x = np.concatenate((parent_x, complex_x))
    hessian, _g, _y = _mqm_candidate_excess_hessian(
        species_x,
        temperature_K,
        parent_names,
        mqm_strength,
        mqm_candidate,
    )
    chemical_potential = np.zeros(species_x.size, dtype=float)
    if mqm_candidate is not None and mqm_candidate.pair_parameters:
        pool_moles, mapping = _mqm_candidate_pool_moles_from_parents(
            parent_x, parent_names, mqm_candidate
        )
        _g, pool_mu, _pool_hessian, _equivalent, _enthalpy = (
            _mqm_multicomponent_pool_state(
                pool_moles, temperature_K, mqm_candidate
            )
        )
        _basis_gibbs, basis_mu, _basis_hessian = (
            _mqm_candidate_component_basis_correction(
                pool_moles, mqm_candidate, temperature_K
            )
        )
        for pool_index, parent_index, multiplier in mapping:
            chemical_potential[parent_index] = mqm_strength * (
                multiplier * pool_mu[pool_index] + basis_mu[pool_index]
            )
    elif "MgO" in parent_names and "SiO2" in parent_names:
        mg_index = parent_names.index("MgO")
        si_index = parent_names.index("SiO2")
        _g, mu_mgo, mu_sio2, _gpp, _y = _mqm_free_pool_state(
            float(parent_x[mg_index]),
            float(parent_x[si_index]),
            temperature_K,
        )
        chemical_potential[mg_index] = mqm_strength * mu_mgo
        chemical_potential[si_index] = mqm_strength * mu_sio2

    reaction_operator = np.hstack((-nu.T, np.eye(n_complex)))
    D = 1.0 + float(np.sum((S - 1.0) * complex_x))
    balance = parent_x + nu @ complex_x - x_target * D
    mass_action = (
        complex_log - nu.T @ parent_log - lnK
        + reaction_operator @ chemical_potential
        / (_R_J_MOL_K * temperature_K)
    )
    residual = np.concatenate((balance, mass_action))

    balance_parent_jac = np.diag(parent_x)
    balance_complex_jac = (
        nu - x_target[:, None] * (S - 1.0)[None, :]
    ) * complex_x[None, :]
    mu_log_jacobian = hessian * species_x[None, :]
    reaction_jacobian = reaction_operator + (
        reaction_operator @ mu_log_jacobian
    ) / (_R_J_MOL_K * temperature_K)
    jacobian = np.vstack((
        np.hstack((balance_parent_jac, balance_complex_jac)),
        reaction_jacobian,
    ))
    return residual, species_x, D, jacobian


def _mqm_candidate_reduced_balance_jacobian(
    y: np.ndarray,
    complex_x: np.ndarray,
    x_target: np.ndarray,
    nu: np.ndarray,
    lnK: np.ndarray,
    S: np.ndarray,
    temperature_K: float,
    parent_names: Sequence[str],
    mqm_candidate: MqmCandidateBlock | None = None,
) -> np.ndarray:
    """Eliminate mass-action species from the MQM parent-balance Jacobian."""
    z = np.concatenate((y, np.log(complex_x)))
    _residual, _species, _D, jacobian = _mqm_candidate_residual_jacobian(
        z,
        x_target,
        nu,
        lnK,
        S,
        temperature_K,
        parent_names,
        mqm_candidate=mqm_candidate,
    )
    n_parent = x_target.size
    if complex_x.size == 0:
        return jacobian[:n_parent, :n_parent]
    # Parent potentials depend only on the two free oxides, so dR/dlog(x_j)
    # is identity. Eliminate log complexes by the Schur complement.
    return (
        jacobian[:n_parent, :n_parent]
        - jacobian[:n_parent, n_parent:]
        @ jacobian[n_parent:, :n_parent]
    )


def _solve_species_pair_active(
    x_target: np.ndarray,
    nu: np.ndarray,
    lnK: np.ndarray,
    S: np.ndarray,
    interaction: np.ndarray | None,
    temperature_K: float,
    tol: float,
    max_iter: int,
    *,
    y_init: np.ndarray | None = None,
    relative_log_x_recovery: bool = False,
    mqm_candidate: MqmCandidateBlock | None = None,
    parent_names: Sequence[str] | None = None,
    confirm_full_liquid_tpd: bool = True,
) -> tuple[np.ndarray, np.ndarray, float, int, float, float, float, str, int]:
    """Solve an active nonideal model, compare starts, and certify stability."""
    if max_iter <= 0:
        raise ImccNonconvergenceError(
            "nonideal melt solve did not run (max_iter <= 0)",
            {"iterations": 0, "residual_inf": float("inf"), "residual_l2": float("inf")},
        )

    n_parent = x_target.size
    n_complex = lnK.size
    n_species = n_parent + n_complex
    if interaction is not None and interaction.shape != (n_species, n_species):
        raise ValueError("species-pair interaction matrix has the wrong shape")
    if interaction is None and mqm_candidate is None:
        raise ValueError("a species-pair interaction or MQM block is required")
    active_parent_names = (
        tuple(str(name) for name in parent_names)
        if parent_names is not None
        else tuple(f"parent {index}" for index in range(n_parent))
    )
    if len(active_parent_names) != n_parent:
        raise ValueError("parent_names must match active parents")
    pool_tangent_plane_cache: list[
        tuple[np.ndarray, float, np.ndarray]
    ] = []

    def evaluate_model(
        value: np.ndarray, mqm_strength: float = 1.0
    ) -> tuple[np.ndarray, np.ndarray, float, np.ndarray]:
        if interaction is not None:
            return _species_pair_residual_jacobian(
                value, x_target, nu, lnK, S, interaction, temperature_K
            )
        return _mqm_candidate_residual_jacobian(
            value, x_target, nu, lnK, S, temperature_K, active_parent_names,
            mqm_strength, mqm_candidate,
        )

    def in_mqm_gap(
        species_x: np.ndarray,
    ) -> tuple[
        bool,
        float,
        float | None,
        tuple[float, float] | None,
        np.ndarray | None,
    ]:
        if mqm_candidate is None:
            return False, 0.0, None, None, None
        if mqm_candidate.pair_parameters:
            pool_moles, _mapping = _mqm_candidate_pool_moles_from_parents(
                species_x[:len(active_parent_names)],
                active_parent_names,
                mqm_candidate,
            )
            active_pool = {
                mqm_candidate.free_pool[index]
                for index in np.flatnonzero(pool_moles > 0.0)
            }
            if active_pool <= {"MgO", "SiO2"}:
                mg_index = mqm_candidate.free_pool.index("MgO")
                si_index = mqm_candidate.free_pool.index("SiO2")
                _g, _mu_mgo, _mu_sio2, _gpp, y_pool = _mqm_free_pool_state(
                    float(pool_moles[mg_index]),
                    float(pool_moles[si_index]),
                    temperature_K,
                )
                from openimcc.mqm_mgo_sio2 import (
                    _BINODAL_STEP,
                    _two_liquid_bounds,
                )

                bounds = _two_liquid_bounds(temperature_K)
                inside = bounds is not None and (
                    bounds[0] - _BINODAL_STEP
                    <= y_pool
                    <= bounds[1] + _BINODAL_STEP
                )
                return inside, y_pool, None, bounds, None
            # Independent starts can converge to the same pool within solver
            # roundoff; reuse the expensive TPD search only inside 16 ulps.
            cache_tolerance = (
                16.0 * np.finfo(float).eps
                * max(1.0, float(np.sum(pool_moles)))
            )
            cached_result = next(
                (
                    (distance, trial)
                    for cached_moles, distance, trial
                    in pool_tangent_plane_cache
                    if np.array_equal(pool_moles > 0.0, cached_moles > 0.0)
                    and float(np.max(np.abs(pool_moles - cached_moles)))
                    <= cache_tolerance
                ),
                None,
            )
            if cached_result is None:
                pool_tangent_plane, pool_trial = (
                    _mqm_candidate_pool_tangent_plane_minimum(
                        pool_moles, temperature_K, mqm_candidate
                    )
                )
                pool_tangent_plane_cache.append(
                    (
                        pool_moles.copy(),
                        pool_tangent_plane,
                        pool_trial.copy(),
                    )
                )
            else:
                pool_tangent_plane, pool_trial = cached_result
            tolerance = max(
                1.0e-6,
                1.0e-8 * _R_J_MOL_K * temperature_K,
            )
            return (
                pool_tangent_plane < -tolerance,
                pool_tangent_plane,
                tolerance,
                None,
                pool_trial,
            )
        mg_index = active_parent_names.index("MgO") if "MgO" in active_parent_names else None
        si_index = active_parent_names.index("SiO2") if "SiO2" in active_parent_names else None
        if mg_index is None or si_index is None:
            return False, 0.0, None, None, None
        n_mgo = float(species_x[mg_index])
        n_sio2 = float(species_x[si_index])
        _g, _mu_mgo, _mu_sio2, _gpp, y_pool = _mqm_free_pool_state(
            n_mgo, n_sio2, temperature_K
        )
        from openimcc.mqm_mgo_sio2 import _BINODAL_STEP, _two_liquid_bounds

        # The binary helper's sampled lower convex hull approximates the
        # common tangent. Treat other oxides as spectators and test only the
        # free MgO-SiO2 pool coordinate, including the hull grid tolerance.
        bounds = _two_liquid_bounds(temperature_K)
        inside = bounds is not None and (
            bounds[0] - _BINODAL_STEP <= y_pool <= bounds[1] + _BINODAL_STEP
        )
        return inside, y_pool, None, bounds, None

    def refuse_nonconvex(
        y_pool: float,
        full_tangent_plane: float | None,
        tolerance: float | None,
        bounds: tuple[float, float] | None,
    ) -> NoReturn:
        if (
            mqm_candidate is not None
            and mqm_candidate.pair_parameters
            and bounds is None
        ):
            full_tpd_detail = (
                "full-liquid TPD=unavailable (confirmation could not be "
                "evaluated; pool result stands)"
                if full_tangent_plane is None
                else f"full-liquid TPD={full_tangent_plane:.8g} J/mol oxide"
            )
            raise ImccMQMCandidateNonconvexError(
                "the full-liquid Wu MQM Gibbs function has a negative "
                "tangent-plane distance or an unconfirmed negative pool "
                "result "
                f"(pool TPD={y_pool:.8g} J/mol oxide, {full_tpd_detail}, "
                f"tolerance={tolerance:.8g} J/mol oxide, "
                f"T={temperature_K:.8g} K)"
            )
        raise ImccMQMCandidateNonconvexError(
            "the Wu MQM free MgO/SiO2 pool lies inside or near the "
            "silica-rich two-liquid field "
            f"(y_Si={y_pool:.8g}, bounds={bounds}, T={temperature_K:.8g} K)"
        )

    def projected_stability_min_eigenvalue(species_x: np.ndarray) -> float:
        """Return the least projected Gibbs-Hessian eigenvalue for one root."""
        if n_complex == 0:
            return float("inf")
        nullspace = np.vstack((-nu, np.eye(n_complex)))
        ideal_projected = _R_J_MOL_K * temperature_K * (
            nullspace.T @ (nullspace / species_x[:, None])
            - np.outer(np.sum(nullspace, axis=0), np.sum(nullspace, axis=0))
        )
        if interaction is not None:
            wx = interaction @ species_x
            gex = 0.5 * float(species_x @ wx)
            ones = np.ones(n_species)
            excess_hessian = (
                interaction
                - np.outer(ones, wx)
                - np.outer(wx, ones)
                + 2.0 * gex * np.ones((n_species, n_species))
            )
        else:
            excess_hessian, _gex, _pool_y = _mqm_candidate_excess_hessian(
                species_x,
                temperature_K,
                active_parent_names,
                mqm_candidate=mqm_candidate,
            )
        projected = ideal_projected + nullspace.T @ excess_hessian @ nullspace
        # Diagonal congruence preserves inertia while scaling trace-species
        # directions before the eigenvalue check.
        diagonal = np.diag(projected)
        if np.any(diagonal <= 0.0) or not np.all(np.isfinite(diagonal)):
            return float(np.min(diagonal))
        scale = 1.0 / np.sqrt(diagonal)
        equilibrated = projected * scale[:, None] * scale[None, :]
        return float(np.linalg.eigvalsh(equilibrated)[0])

    lower = np.full(n_species, -200.0)
    upper = np.full(n_species, 100.0)
    if y_init is not None:
        warm_y = _warm_start_vector(y_init)
        if warm_y.shape != x_target.shape or not np.all(np.isfinite(warm_y)):
            raise ImccInvalidWarmStartError(
                "y_init must be a finite vector matching active parents"
            )
        if np.any(warm_y < -200.0) or np.any(warm_y > 100.0):
            raise ImccInvalidWarmStartError(
                "y_init values must lie inside the solver bounds [-200, 100]"
            )
    else:
        warm_y = None

    if n_complex:
        try:
            ideal = _solve_active(
                x_target, nu, lnK, S, tol, max_iter, y_init=warm_y
            )
            ideal_y, ideal_g = ideal[0], ideal[1]
            ideal_z = np.concatenate((ideal_y, np.log(ideal_g)))
        except (ImccNonconvergenceError, ValueError):
            ideal_y = np.log(np.maximum(x_target, 1.0e-12))
            ideal_z = np.concatenate((ideal_y, lnK + nu.T @ ideal_y))
    else:
        ideal_y = np.log(x_target)
        ideal_z = ideal_y.copy()

    seeds = [ideal_z]
    if warm_y is not None:
        warm_z = (
            np.concatenate((warm_y, lnK + nu.T @ warm_y))
            if n_complex else warm_y.copy()
        )
        seeds.append(warm_z)

    # Move each species participating in a nonzero pair in both directions.
    # These deterministic starts test basin agreement without introducing a
    # random seed or claiming that finite starts prove global uniqueness.
    if interaction is not None:
        interacting = np.flatnonzero(np.any(interaction != 0.0, axis=0))
    else:
        participating_names = (
            (mqm_candidate.parent_oxide_names or mqm_candidate.free_pool)
            if mqm_candidate is not None and mqm_candidate.pair_parameters
            else ("MgO", "SiO2")
        )
        participating_parents = {
            active_parent_names.index(name)
            for name in participating_names
            if name in active_parent_names
        }
        interacting = np.asarray(sorted(participating_parents), dtype=int)
        if participating_parents:
            influenced_complexes = np.flatnonzero(
                np.any(nu[list(participating_parents), :] > 0.0, axis=0)
            ) + n_parent
            interacting = np.concatenate((interacting, influenced_complexes))
    for species_index in interacting:
        for displacement in (-2.0, 2.0):
            seed = ideal_z.copy()
            seed[species_index] += displacement
            seeds.append(seed)

    unique_seeds: list[np.ndarray] = []
    for seed in seeds:
        # Keep the existing guard for malformed non-finite starts, but bring
        # every finite start into the least-squares bounds before it runs.
        # In-bound starts are unchanged, so ordinary species-pair roots follow
        # the same solver path and receive exactly the same initial values.
        bounded_seed = (
            np.clip(seed, lower, upper)
            if np.all(np.isfinite(seed)) else seed
        )
        if not any(
            np.array_equal(bounded_seed, existing) for existing in unique_seeds
        ):
            unique_seeds.append(bounded_seed)

    max_nfev = max(10, max_iter * (n_species + 1))
    solver_tol = min(tol, 1.0e-14) if mqm_candidate is not None else tol
    # The MQM path checks parent balances separately in relative form below;
    # allow a small equation-residual margin for the coupled mass-action solve.
    residual_tol = 2.0 * tol if mqm_candidate is not None else tol
    roots: list[tuple[np.ndarray, np.ndarray, float, int, float, float, float]] = []
    residual_records: list[dict[str, float | int]] = []
    best_z: np.ndarray | None = None
    best_residual = float("inf")

    def run(
        start: np.ndarray,
        relative: bool = False,
        solve_tol: float = tol,
        mqm_strength: float = 1.0,
    ) -> Any:
        def residual_jac(value: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            residual, _species, D, jacobian = evaluate_model(
                value, mqm_strength
            )
            if relative:
                # Scale inventory equations by feed abundance so trace
                # parents receive the same refinement priority as majors.
                residual = residual.copy()
                jacobian = jacobian.copy()
                residual[:n_parent] /= x_target
                jacobian[:n_parent] /= x_target[:, None]
            return residual, jacobian

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            return least_squares(
                lambda value: residual_jac(value)[0], start,
                jac=lambda value: residual_jac(value)[1],
                bounds=(lower, upper), method="trf",
                ftol=solve_tol, xtol=solve_tol, gtol=solve_tol,
                max_nfev=max_nfev,
            )

    for seed_index, seed in enumerate(unique_seeds):
        if not np.all(np.isfinite(seed)) or np.any(seed < lower) or np.any(seed > upper):
            continue

        try:
            solved = run(
                seed,
                relative=mqm_candidate is not None,
                solve_tol=solver_tol,
            )
        except (ValueError, FloatingPointError):
            continue

        residual, species_x, D, _jacobian = evaluate_model(solved.x)
        residual_inf = float(np.linalg.norm(residual, ord=np.inf))
        residual_l2 = float(np.linalg.norm(residual, ord=2))
        relative_balance = residual[:n_parent] / (D * x_target)
        relative_inf = float(np.linalg.norm(relative_balance, ord=np.inf))
        residual_records.append({
            "seed": seed_index,
            "iterations": int(solved.nfev),
            "residual_inf": residual_inf,
        })
        if residual_inf < best_residual:
            best_residual = residual_inf
            best_z = solved.x.copy()
        if (
            math.isfinite(D) and D > 0.0
            and residual_inf <= residual_tol and relative_inf <= tol
            and np.all(np.isfinite(species_x))
        ):
            roots.append((
                solved.x.copy(), species_x, D, int(solved.nfev),
                residual_inf, residual_l2, float(np.linalg.norm(solved.x - ideal_z)),
            ))

    if relative_log_x_recovery and not roots:
        # Retry from the best absolute iterate with parent-scaled balances.
        # Least-squares then resolves trace inventories that are negligible in
        # the unscaled objective, while the acceptance checks below retain the
        # original absolute and relative requirements.
        start = best_z if best_z is not None else ideal_z
        if np.all(np.isfinite(start)):
            start = np.clip(start, lower, upper)
        try:
            _f0, _x0, start_D, _J0 = evaluate_model(start)
            relative_tol = (
                min(tol * min(start_D, 1.0), solver_tol)
                if start_D > 0.0 else solver_tol
            )
            solved = run(start, relative=True, solve_tol=relative_tol)
            residual, species_x, D, _jacobian = evaluate_model(solved.x)
            residual_inf = float(np.linalg.norm(residual, ord=np.inf))
            residual_l2 = float(np.linalg.norm(residual, ord=2))
            relative_inf = float(np.linalg.norm(
                residual[:n_parent] / (D * x_target), ord=np.inf
            )) if math.isfinite(D) and D > 0.0 else float("inf")
            if (
                math.isfinite(D) and D > 0.0
                and residual_inf <= residual_tol and relative_inf <= tol
                and np.all(np.isfinite(species_x))
            ):
                roots.append((
                    solved.x.copy(), species_x, D, int(solved.nfev),
                    residual_inf, residual_l2,
                    float(np.linalg.norm(solved.x - ideal_z)),
                ))
            if residual_inf < best_residual:
                best_residual = residual_inf
                best_z = solved.x.copy()
        except (ValueError, FloatingPointError):
            pass

    used_mqm_continuation = False
    continuation_iterations = 0
    continuation_attempts = 0
    if mqm_candidate is not None:
        # Premise: the ideal association root is the lambda=0 solution, while
        # the candidate residual adds lambda*mu_ex from N_f*gE. Following that
        # stationary root from lambda=0 to 1 gives a composition-based seed
        # without changing the published Wu coefficients or final equations.
        # Keep this endpoint as another root beside direct full-strength roots.
        # The same lambda scales gE, both partial potentials, and its Hessian,
        # preserving their derivative relationship at every continuation stage.
        continuation_was_needed = not roots
        strength = 0.0
        step = 0.25
        start = ideal_z.copy()
        while strength < 1.0 and continuation_attempts < 32:
            continuation_attempts += 1
            next_strength = min(1.0, strength + step)
            try:
                solved = run(
                    start,
                    relative=True,
                    solve_tol=solver_tol,
                    mqm_strength=next_strength,
                )
                residual, species_x, D, _jacobian = evaluate_model(
                    solved.x, next_strength
                )
                residual_inf = float(np.linalg.norm(residual, ord=np.inf))
                relative_inf = (
                    float(np.linalg.norm(
                        residual[:n_parent] / (D * x_target), ord=np.inf
                    ))
                    if math.isfinite(D) and D > 0.0 else float("inf")
                )
                # Include rejected stages too, so diagnostics count every
                # continuation solver iteration rather than accepted stages.
                continuation_iterations += int(solved.nfev)
                accepted = (
                    math.isfinite(D) and D > 0.0
                    and residual_inf <= residual_tol
                    and relative_inf <= tol
                    and np.all(np.isfinite(species_x))
                )
            except (ValueError, FloatingPointError):
                accepted = False

            if accepted:
                strength = next_strength
                start = solved.x.copy()
                step = min(step * 1.5, 0.5)
            else:
                step /= 2.0
                if step < 1.0 / 128.0:
                    break

        if strength == 1.0:
            residual, species_x, D, _jacobian = evaluate_model(start)
            residual_inf = float(np.linalg.norm(residual, ord=np.inf))
            residual_l2 = float(np.linalg.norm(residual, ord=2))
            relative_inf = float(np.linalg.norm(
                residual[:n_parent] / (D * x_target), ord=np.inf
            )) if D > 0.0 else float("inf")
            if (
                residual_inf <= residual_tol and relative_inf <= tol
                and np.all(np.isfinite(species_x))
            ):
                used_mqm_continuation = continuation_was_needed
                roots.append((
                    start, species_x, D, continuation_iterations,
                    residual_inf, residual_l2,
                    float(np.linalg.norm(start - ideal_z)),
                ))
                if residual_inf < best_residual:
                    best_residual = residual_inf
                    best_z = start.copy()

    if not roots:
        best = min(residual_records, key=lambda item: float(item["residual_inf"])) if residual_records else {}
        raise ImccNonconvergenceError(
            "nonideal mass-action and parent-balance solve did not converge",
            {
                # Direct starts are recorded individually; continuation nfev
                # is accumulated separately above, including rejected stages.
                "iterations": (
                    sum(int(item["iterations"]) for item in residual_records)
                    + continuation_iterations
                ),
                "continuation_attempts": continuation_attempts,
                "continuation_iterations": continuation_iterations,
                "residual_inf": float(best.get("residual_inf", float("inf"))),
                "starts": residual_records,
                "final_y": best_z[:n_parent].tolist() if best_z is not None else ideal_y.tolist(),
            },
        )

    root_difference_tol = max(100.0 * tol, 1.0e-8)
    if mqm_candidate is None:
        distinct = [
            root for root in roots[1:]
            if float(np.max(np.abs(root[1] - roots[0][1])))
            > root_difference_tol
        ]
        if distinct:
            raise ImccSpeciesPairMultipleRootsError(
                "deterministic nonideal starts converged to distinct roots; "
                "the single-liquid result is refused",
            )
        root = roots[0]
    else:
        candidate_roots = []
        binary_gap_roots = []
        stability_tolerance = (
            100.0 * np.finfo(float).eps * max(1, n_species)
        )
        for candidate_root in roots:
            (
                pool_negative,
                y_pool,
                tpd_tolerance,
                bounds,
                pool_trial,
            ) = in_mqm_gap(candidate_root[1])
            min_eigenvalue = projected_stability_min_eigenvalue(
                candidate_root[1]
            )
            if pool_negative and pool_trial is None:
                # The sampled binary envelope remains a direct refusal gate.
                binary_gap_roots.append((candidate_root, y_pool, bounds))
                continue
            gibbs = _mqm_candidate_gibbs_j_mol(
                candidate_root[1],
                lnK,
                S,
                temperature_K,
                active_parent_names,
                mqm_candidate,
            )
            candidate_roots.append((
                gibbs,
                candidate_root,
                pool_negative,
                y_pool,
                tpd_tolerance,
                pool_trial,
                min_eigenvalue,
            ))

        def full_liquid_tpd(candidate: tuple[Any, ...]) -> float:
            (
                _gibbs,
                candidate_root,
                _pool_negative,
                _y_pool,
                _tpd_tolerance,
                pool_trial,
                _min_eigenvalue,
            ) = candidate
            assert pool_trial is not None
            pool_parent_map = _mqm_candidate_pool_parent_map(
                active_parent_names, mqm_candidate
            )
            pool_parent_total = math.fsum(
                float(x_target[parent_index])
                for _pool_index, parent_index, _multiplier in pool_parent_map
            )
            mapped_pool_trial = x_target.copy()
            if all(multiplier == 1.0 for _, _, multiplier in pool_parent_map):
                for pool_index, parent_index, _multiplier in pool_parent_map:
                    mapped_pool_trial[parent_index] = (
                        pool_parent_total * pool_trial[pool_index]
                    )
            else:
                parent_fraction = np.zeros(len(active_parent_names), dtype=float)
                for pool_index, parent_index, multiplier in pool_parent_map:
                    parent_fraction[parent_index] = (
                        pool_trial[pool_index] / multiplier
                    )
                parent_fraction_total = float(np.sum(parent_fraction))
                if parent_fraction_total <= 0.0:
                    return float("inf")
                for _, parent_index, _multiplier in pool_parent_map:
                    mapped_pool_trial[parent_index] = (
                        pool_parent_total
                        * parent_fraction[parent_index]
                        / parent_fraction_total
                    )
            mapped_pool_trial /= float(np.sum(mapped_pool_trial))
            return _mqm_candidate_full_liquid_tangent_plane_distance(
                candidate_root[0],
                x_target,
                mapped_pool_trial,
                nu,
                lnK,
                S,
                temperature_K,
                tol,
                max_iter,
                active_parent_names,
                mqm_candidate,
            )

        stable_candidate_roots = [
            candidate
            for candidate in candidate_roots
            if not math.isnan(candidate[6])
            and candidate[6] >= -stability_tolerance
        ]
        root = _minimum_gibbs_stable_mqm_root(
            [(candidate[1], candidate[6]) for candidate in stable_candidate_roots],
            lambda candidate_root: next(
                candidate[0]
                for candidate in stable_candidate_roots
                if candidate[1] is candidate_root
            ),
            stability_tolerance,
        )
        if root is None:
            if binary_gap_roots:
                _candidate_root, y_pool, bounds = binary_gap_roots[0]
                refuse_nonconvex(y_pool, None, None, bounds)
            raise ImccSpeciesPairUnstableError(
                "all converged MQM candidate roots fail the projected local "
                "Gibbs stability check",
            )
        selected = next(
            candidate
            for candidate in stable_candidate_roots
            if candidate[1] is root
        )
        (
            _gibbs,
            _candidate_root,
            pool_negative,
            y_pool,
            tpd_tolerance,
            _pool_trial,
            _min_eigenvalue,
        ) = selected
        if pool_negative and confirm_full_liquid_tpd:
            full_tangent_plane = full_liquid_tpd(selected)
            if not math.isfinite(full_tangent_plane):
                refuse_nonconvex(y_pool, None, tpd_tolerance, None)
            if full_tangent_plane < -float(tpd_tolerance):
                refuse_nonconvex(
                    y_pool, full_tangent_plane, tpd_tolerance, None
                )

        # At fixed feed, the helper ranks only locally stable, single-liquid
        # roots. Parent standard-state terms cancel; free-pool excess and
        # complex standards remain in the Gibbs energy per feed formula unit.

    # Local stability is tested on feasible composition changes only. The
    # active conservation matrix is C=[I, nu], so Z=[-nu; I] is an exact
    # basis for null(C), the speciation changes at fixed analytical feed.
    root_z, species_x, D, iterations, residual_inf, residual_l2, displacement = root
    if n_complex:
        min_eigenvalue = projected_stability_min_eigenvalue(species_x)
        stability_tolerance = (
            100.0 * np.finfo(float).eps * max(1, n_species)
        )
        if (
            not math.isfinite(min_eigenvalue)
            or min_eigenvalue < -stability_tolerance
        ):
            raise ImccSpeciesPairUnstableError(
                "nonideal root fails the projected local Gibbs stability "
                "check (minimum equilibrated eigenvalue "
                f"{min_eigenvalue:.12g})",
            )

    y_active = root_z[:n_parent]
    complex_x = species_x[n_parent:]
    return (
        y_active,
        complex_x,
        D,
        iterations,
        residual_inf,
        residual_l2,
        displacement,
        "species-pair-multistart" if interaction is not None else (
            "mqm-candidate-continuation"
            if used_mqm_continuation else "mqm-candidate-multistart"
        ),
        0,
    )


def _association_continuation_log_lambdas(
    nu: np.ndarray,
    lnK: np.ndarray,
    ideal_y: np.ndarray,
    max_logk_step: float = _CONTINUATION_LOGK_STEP,
) -> np.ndarray:
    # Premise: g_j = K_j exp(nu_j·y). Algebra: choose ln(lambda) so every
    # ideal-seed complex is <= 1e-4, then raise ln(lambda) by at most the
    # configured step per stage. Units check: lambda is dimensionless; sanity:
    # lambda -> 0 removes association and makes y=ln(x) the exact root.
    max_log_complex_at_ideal = float(np.max(lnK + nu.T @ ideal_y))
    start_log_lambda = min(
        0.0,
        math.log(_CONTINUATION_INITIAL_COMPLEX_X) - max_log_complex_at_ideal,
    )
    stage_count = max(
        1,
        math.ceil(-start_log_lambda / max_logk_step),
    )
    return np.linspace(start_log_lambda, 0.0, stage_count + 1)


def active_residual_jacobian(
    y: Any,
    x_target: Any,
    nu: Any,
    lnK: Any,
    S: Any,
    xp: Any = np,
) -> tuple[Any, Any, Any, Any]:
    """
    Pure array-namespace implementation of the active parent residual/Jacobian.

    ``xp`` is a Python Array API namespace (NumPy by default); supplying the
    namespace keeps the equations usable by optional array backends without
    importing or requiring one here.

    Derivation
    ----------
    Premise: 46 species mix ideally. Let ``x_i*`` be the mole fraction of
    unbound parent ``i`` on the total-species basis; ``x_j`` the mole fraction
    of complex ``j``. Mass action:

        x_j = K_j(T) * prod_i (x_i*)^{nu_ij},       log10 K_j = A_j + B_j / T.

    Taking natural logs,

        ln K_j = ln(10) * (A_j + B_j / T).

    Let ``n_i`` be the analytical (total) moles of parent oxide ``i`` and
    ``N_total`` the total moles of the 46 species. Then

        n_i = N_total * x_i* + N_total * sum_j nu_ij x_j.            (1)

    Define the total-species denominator

        D = 1 + sum_j (S_j - 1) x_j,   where   S_j = sum_i nu_ij.    (2)

    Summing (1) over ``i`` gives ``sum_i n_i = N_total * D``, so the analytical
    mole fraction ``x_i = n_i / sum_k n_k`` satisfies

        x_i = (x_i* + sum_j nu_ij x_j) / D.                         (3)

    Residual in log-space variables ``y_i = ln x_i*``:

        f_i(y) = x_i* + sum_j nu_ij x_j(y) - x_i * D(y) = 0.        (4)

    Unit check: all terms are dimensionless mole fractions; ``D`` is
    dimensionless.

    Sanity case: ``K_j -> 0`` for all ``j`` => ``x_j -> 0``, ``D -> 1``, and
    ``f_i = x_i* - x_i``, so ``x_i* = x_i`` and ``gamma_i = 1``.

    Jacobian
    --------
    Differentiating (4) and using ``g_j = exp(lnK_j + sum_i nu_ij y_i) = x_j``:

        J_ik = delta_ik x_i*
               + sum_j g_j * [nu_ij - x_i(S_j - 1)] * nu_kj.

    Here ``x_i`` is the analytical (total) parent fraction, not the unbound
    fraction ``x_i*``. This is the expression implemented below.

    Returns
    -------
    f: residual vector (n_active,)
    g: complex mole fractions (n_active_complexes,)
    D: total-species denominator
    J: Jacobian (n_active, n_active)
    """
    x_star = xp.exp(y)
    # Mass-action complex mole fractions on the total-species basis.
    g = xp.exp(lnK + nu.T @ y)
    D = 1.0 + xp.sum((S - 1.0) * g)
    # Parent-balance residual (analytical vs total-species bookkeeping).
    f = x_star + nu @ g - x_target * D
    # Jacobian.
    M = nu - x_target[:, None] * (S[None, :] - 1.0)
    J = xp.eye(x_star.shape[0], dtype=x_star.dtype) * x_star[:, None]
    J = J + M @ (g[:, None] * nu.T)
    return f, g, D, J


def _solve_active(
    x_target: np.ndarray,
    nu: np.ndarray,
    lnK: np.ndarray,
    S: np.ndarray,
    tol: float,
    max_iter: int,
    *,
    y_init: np.ndarray | None = None,
    relative_tolerance: bool = False,
) -> tuple[np.ndarray, np.ndarray, float, int, float, float, float, str, int]:
    """
    Solve the reduced log-space parent-balance system.

    Uses ``scipy.optimize.least_squares`` with the analytical Jacobian and
    explicit bounds in log-space variables ``y_i = ln x_i*``. This enforces
    strict positivity of the unbound parent fractions and is stable for
    strongly associated systems.

    Solver robustness
    -----------------
    ``tol`` is applied to one of two explicitly distinct norms:
    ``absolute_balance_inf = ||f||_inf`` when ``relative_tolerance`` is false,
    and ``parent_scaled_balance_inf = ||f / x_target||_inf`` when it is true.
    The root certificate is separate and checks per-parent relative inventory
    error ``f_i / (D * x_target_i)``.

    The ideal-fraction start ``x_i* = x_i`` (i.e. ``y = ln x``) is the correct
    solution in the no-complexing limit (K -> 0).  Direct-start stalls on this
    path are diagnosed from the retained fields: final ``y``, residual norms,
    displacement, SciPy ``nfev``, and SciPy's termination message.  Those
    fields do not measure residual-surface flatness, do not retain the
    Jacobian or gradient, and do not distinguish an active bound from a
    basin.  The same residual-above-tol + y-near-bound + xtol pattern also
    occurs when the physical root lies outside the imposed ``[-200, 100]``
    box.  Sanity case established here: one-parent ``nu=0.5``,
    ``log10(K)=50`` has asymptotic root ``y = -2 ln(K) ≈ -230.26``, below
    the lower bound; the solver parked at ``y ≈ -200`` with SciPy xtol,
    ``residual_inf ≈ 3.72e6``, 200 evaluations, and ``|J| ≈ 1.86e6`` at
    that point (not a flat residual).  The rung-3 workbook regression
    (31/70 melt solves refusing) showed residual floors of 3e-3 to 1.4e-1
    with final y values parked near the bound; that pattern alone does not
    identify the cause.

    If the direct solve stalls, association-strength continuation supplies a
    physically connected start.  Multiplying every equilibrium constant by
    ``lambda`` changes the mass-action term to

        x_j(lambda) = lambda K_j prod_i (x_i*)**nu_ij.

    At ``lambda -> 0``, complexes vanish and ``y = ln(x)`` is the exact
    solution.  We choose the first log(lambda) so every complex evaluated at
    that ideal solution is at most 1e-4, then increase log(lambda) by no more
    than two decades per stage until lambda = 1. If that path stalls above
    tolerance, it retries with one-decade stages. This follows the same
    equilibrium branch instead of guessing composition-specific starts.  All
    residuals are dimensionless; lambda is dimensionless.  Direct and
    continuation each receive the original evaluation allowance.  If
    continuation cannot reach tolerance inside its allowance, the typed
    ``ImccNonconvergenceError`` remains the outcome.
    """
    n = len(x_target)
    if n == 0:
        raise ValueError("active parent set is empty")

    if max_iter <= 0:
        raise ImccNonconvergenceError(
            "IMCC-SF04 parent-balance solve did not run (max_iter <= 0)",
            {"iterations": 0, "residual_inf": float("inf"), "residual_l2": float("inf")},
        )

    # The relative-tolerance path receives only positive active parents and
    # must seed them at their actual scale. Keep the legacy evaluate() seed
    # unchanged so its established outputs remain bit-identical.
    y0 = (
        np.log(x_target)
        if relative_tolerance
        else np.log(np.maximum(x_target, 1.0e-12))
    )
    direct_y0 = y0 if y_init is None else _warm_start_vector(y_init)
    if direct_y0.shape != y0.shape or not np.all(np.isfinite(direct_y0)):
        raise ImccInvalidWarmStartError(
            "y_init must be a finite vector matching active parents"
        )

    # Trust-region reflective least-squares with explicit bounds keeps the
    # log-space variables away from the exponential overflow cliff while still
    # allowing very small unbound fractions (lower bound -200 -> x* ~ 1e-87).
    lb = np.full(n, -200.0)
    ub = np.full(n, 100.0)
    if np.any(direct_y0 < lb) or np.any(direct_y0 > ub):
        raise ImccInvalidWarmStartError(
            "y_init values must lie inside the solver bounds [-200, 100]"
        )
    max_nfev = max(10, max_iter * (n + 1))

    def _attempt(
        y_init: np.ndarray,
        trial_lnK: np.ndarray,
        nfev_budget: int,
    ) -> tuple[np.ndarray, np.ndarray, float, int, float, float, float, str] | None:
        """One least-squares attempt; returns None if residuals are non-finite."""
        if nfev_budget <= 0:
            return None

        def fun(y: np.ndarray) -> np.ndarray:
            f, _g, _D, _J = _active_residual(y, x_target, nu, trial_lnK, S)
            return f / x_target if relative_tolerance else f

        def jac(y: np.ndarray) -> np.ndarray:
            _f, _g, _D, J = _active_residual(y, x_target, nu, trial_lnK, S)
            return J / x_target[:, None] if relative_tolerance else J

        try:
            # SciPy can warn while exploring deliberately ill-conditioned
            # extrapolated systems. The residual and convergence checks below
            # decide whether the result is usable or becomes a typed refusal.
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                sol = least_squares(
                    fun,
                    y_init,
                    jac=jac,
                    bounds=(lb, ub),
                    method="trf",
                    ftol=tol,
                    xtol=tol,
                    gtol=tol,
                    max_nfev=nfev_budget,
                )
        except ValueError:
            # Non-finite residuals during this attempt (e.g. extreme K values).
            return None
        y = sol.x
        f, g, D, _J = _active_residual(y, x_target, nu, trial_lnK, S)
        residual = f / x_target if relative_tolerance else f
        residual_inf = float(np.linalg.norm(residual, ord=np.inf))
        residual_l2 = float(np.linalg.norm(residual, ord=2))
        total_displacement = float(np.linalg.norm(y - y0))
        return (
            y,
            g,
            D,
            int(sol.nfev),
            residual_inf,
            residual_l2,
            total_displacement,
            str(sol.message),
        )

    # The direct solve remains the fast path. The final message is retained only
    # for a typed refusal, so converged returns slice it off.
    first = _attempt(direct_y0, lnK, max_nfev)
    if first is None:
        raise ImccNonconvergenceError(
            "IMCC-SF04 parent-balance solve produced non-finite residuals",
            {
                "iterations": 0,
                "residual_inf": float("inf"),
                "residual_l2": float("inf"),
                "final_y": y0.tolist(),
                "total_displacement": 0.0,
                "continuation": [],
                "solver_path": "failed",
                "continuation_stages": 0,
            },
        )

    polished = False
    if first[4] > tol and not relative_tolerance:
        # A trace-parent root can be numerically close in absolute residual
        # while still failing the relative inventory certificate. If SciPy
        # stops on gtol just above the requested absolute tolerance, polish
        # that direct iterate with the existing analytic Jacobian. Keep the
        # result only when both the solver residual and inventory certificate
        # pass; otherwise retain the original result and use continuation.
        polish_y = first[0].copy()
        polish_steps = 0
        for _ in range(12):
            polish_f, polish_g, polish_D, polish_J = _active_residual(
                polish_y, x_target, nu, lnK, S
            )
            polish_residual = polish_f
            polish_residual_inf = float(np.linalg.norm(polish_residual, ord=np.inf))
            if (
                math.isfinite(polish_D)
                and polish_D > 0.0
                and polish_residual_inf <= tol
            ):
                relative_error = polish_f / (polish_D * x_target)
                if (
                    np.all(np.isfinite(relative_error))
                    and np.all(np.abs(relative_error) <= tol)
                ):
                    polish_l2 = float(np.linalg.norm(polish_residual, ord=2))
                    first = (
                        polish_y,
                        polish_g,
                        polish_D,
                        first[3] + polish_steps,
                        polish_residual_inf,
                        polish_l2,
                        float(np.linalg.norm(polish_y - y0)),
                        f"{first[7]}; analytic Newton polish",
                    )
                    polished = True
                    break
            try:
                correction = np.linalg.solve(polish_J, polish_f)
            except np.linalg.LinAlgError:
                break
            candidate_y = polish_y - correction
            if (
                not np.all(np.isfinite(candidate_y))
                or np.any(candidate_y < lb)
                or np.any(candidate_y > ub)
            ):
                break
            polish_y = candidate_y
            polish_steps += 1

    if first[4] <= tol:
        solver_path = "direct-newton-polish" if polished else "direct"
        return (*first[:7], solver_path, 0)

    total_nfev = first[3]

    def _run_continuation(
        log_lambdas: np.ndarray,
    ) -> tuple[
        tuple[np.ndarray, np.ndarray, float, int, float, float, float, str] | None,
        tuple[np.ndarray, np.ndarray, float, int, float, float, float, str],
        int,
        int,
        list[dict[str, float | int]],
    ]:
        continuation_nfev = 0
        stages = 0
        records = [
            {
                "log_lambda": 0.0,
                "iterations": first[3],
                "residual_inf": first[4],
            }
        ]
        best = first
        y_stage = y0
        for log_lambda in log_lambdas:
            # Keep the direct fast path's full allowance so every previously
            # converged direct result stays bit-identical. A stalled direct solve
            # gets no more than that same allowance for continuation.
            remaining_nfev = max_nfev - continuation_nfev
            attempt = _attempt(y_stage, lnK + log_lambda, remaining_nfev)
            if attempt is None:
                break
            stages += 1
            continuation_nfev += attempt[3]
            records.append(
                {
                    "log_lambda": float(log_lambda),
                    "iterations": attempt[3],
                    "residual_inf": attempt[4],
                }
            )
            if log_lambda == 0.0 and attempt[4] < best[4]:
                best = attempt
            if attempt[4] > tol:
                break
            y_stage = attempt[0]
            if log_lambda == 0.0:
                return attempt, best, continuation_nfev, stages, records
        return None, best, continuation_nfev, stages, records

    log_lambdas = _association_continuation_log_lambdas(nu, lnK, y0)
    continued, best, continuation_nfev, continuation_stages, continuation = (
        _run_continuation(log_lambdas)
    )
    total_nfev += continuation_nfev
    if continued is None and log_lambdas[-1] == 0.0:
        # Keep ordinary roots bit-identical on the established coarse path. A
        # stalled full-strength endpoint gets one retry on a finer connected
        # path, which can resolve trace-parent roots that the coarse rung misses.
        fine_lambdas = _association_continuation_log_lambdas(
            nu, lnK, y0, _CONTINUATION_LOGK_STEP / 2.0
        )
        continued, fine_best, retry_nfev, continuation_stages, continuation = (
            _run_continuation(fine_lambdas)
        )
        total_nfev += retry_nfev
        if fine_best[4] < best[4]:
            best = fine_best

    if continued is not None:
        return (
            continued[0],
            continued[1],
            continued[2],
            total_nfev,
            continued[4],
            continued[5],
            continued[6],
            "continuation",
            continuation_stages,
        )

    # Continuation did not reach lambda=1 at tolerance. Diagnostics remain for
    # the full-strength system; intermediate homotopy residuals are a trajectory,
    # not substitutes for the requested physical solution.
    (
        y_best,
        g_best,
        D_best,
        nfev_best,
        res_inf_best,
        res_l2_best,
        disp_best,
        msg_best,
    ) = best
    diagnostics = {
        "iterations": total_nfev,
        "residual_inf": res_inf_best,
        "residual_l2": res_l2_best,
        "final_y": y_best.tolist(),
        "total_displacement": disp_best,
        "scipy_message": msg_best,
        "continuation": continuation,
        "solver_path": "failed",
        "continuation_stages": continuation_stages,
    }
    raise ImccNonconvergenceError(
        "IMCC-SF04 parent-balance solve did not converge "
        f"(residual_inf={res_inf_best:.6g}; {msg_best})",
        diagnostics,
    )


def _certify_active_root(
    x_target: np.ndarray,
    nu: np.ndarray,
    lnK: np.ndarray,
    S: np.ndarray,
    tol: float,
    max_iter: int,
    solution: tuple[
        np.ndarray, np.ndarray, float, int, float, float, float, str, int
    ],
    *,
    parent_names: Sequence[str] | None = None,
    species_pair_interaction: np.ndarray | None = None,
    mqm_candidate: MqmCandidateBlock | None = None,
    temperature_K: float | None = None,
    confirm_full_liquid_tpd: bool = True,
) -> tuple[
    tuple[np.ndarray, np.ndarray, float, int, float, float, float, str, int], bool
]:
    """Certify every active parent balance, refining an accepted root once."""
    y, g, D, *_ = solution
    names = (
        tuple(str(name) for name in parent_names)
        if parent_names is not None
        else tuple(f"active parent {index}" for index in range(len(x_target)))
    )
    if len(names) != len(x_target):
        raise ValueError("parent_names must match the active parent vector")

    # The model balance is X_i = (a_i + sum_j nu_ij*g_j) / D, with
    # a_i=exp(y_i), nu_ij>=0, g_j>=0, and D>0. Therefore the exact free-parent
    # bound is a_i <= D*X_i. Also, the relative inventory error is exactly
    # f_i/(D*X_i), where f_i is the existing parent-balance residual. Use the
    # public dimensionless solver tolerance as tol_rel; checking every positive
    # parent avoids an arbitrary trace cutoff. An absolute |f_i|<=tol only
    # implies relative error <=tol/(D*X_i), so it can allow order-one error
    # when a trace X_i is on the scale of tol. At tol=1e-12, tol_rel is about
    # 4.5e3 float64 epsilons, above summation roundoff for this fixed system.
    tol_rel = float(tol)

    def measure(
        candidate_y: np.ndarray,
        candidate_g: np.ndarray,
        candidate_D: float,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            activity = np.exp(candidate_y)
            bound_rhs = candidate_D * x_target
            relative_error = (
                activity + nu @ candidate_g
            ) / bound_rhs - 1.0
        if mqm_candidate is not None:
            # The exact activity bound can coincide with an active parent
            # after elimination. Permit only the caller's relative balance
            # tolerance for candidate roundoff; the inventory certificate
            # below applies that same bound to every parent.
            bound_limit = bound_rhs * (
                1.0 + tol_rel + 8.0 * np.finfo(float).eps
            )
        else:
            bound_limit = bound_rhs
        return relative_error, activity, bound_rhs, activity <= bound_limit

    def certified(
        relative_error: np.ndarray, bound_ok: np.ndarray, candidate_D: float
    ) -> bool:
        return bool(
            math.isfinite(candidate_D)
            and candidate_D > 0.0
            and np.all(np.isfinite(relative_error))
            and np.all(np.abs(relative_error) <= tol_rel)
            and np.all(bound_ok)
        )

    def refuse(
        relative_error: np.ndarray,
        activity: np.ndarray,
        bound_rhs: np.ndarray,
        bound_ok: np.ndarray,
        *,
        cause: ImccNonconvergenceError | None = None,
    ) -> NoReturn:
        bad = np.flatnonzero(
            (~np.isfinite(relative_error))
            | (np.abs(relative_error) > tol_rel)
            | (~bound_ok)
        )
        if bad.size == 0:
            bad = np.arange(len(relative_error))
        finite_error = np.where(
            np.isfinite(relative_error), np.abs(relative_error), np.inf
        )
        index = int(bad[np.argmax(finite_error[bad])])
        error = float(relative_error[index])
        bound_violation = not bool(bound_ok[index])
        message = (
            "IMCC-SF04 parent-balance certification failed for parent "
            f"{names[index]}: relative inventory error={error:+.6g} "
            f"(tol_rel={tol_rel:.6g})"
        )
        if bound_violation:
            message += (
                f"; activity {activity[index]:.6g} exceeds D*X_i="
                f"{bound_rhs[index]:.6g}"
            )
        diagnostics: dict[str, Any] = {
            "parent": names[index],
            "relative_inventory_error": error,
            "tol_rel": tol_rel,
            "activity_bound_violated": bound_violation,
            "activity": float(activity[index]),
            "activity_bound": float(bound_rhs[index]),
            "solver_path": solution[7],
        }
        if cause is not None:
            message += f"; relative-tolerance refinement failed: {cause}"
            diagnostics["refinement_diagnostics"] = cause.diagnostics
        raise ImccNonconvergenceError(message, diagnostics) from None

    relative_error, activity, bound_rhs, bound_ok = measure(y, g, D)
    if certified(relative_error, bound_ok, D):
        return solution, False

    if not math.isfinite(D) or D <= 0.0:
        refuse(relative_error, activity, bound_rhs, bound_ok)

    if species_pair_interaction is not None or mqm_candidate is not None:
        if temperature_K is None:
            raise ValueError("temperature_K is required for nonideal certification")
        refined = _solve_species_pair_active(
            x_target,
            nu,
            lnK,
            S,
            species_pair_interaction,
            temperature_K,
            tol,
            max_iter,
            y_init=y,
            relative_log_x_recovery=True,
            mqm_candidate=mqm_candidate,
            parent_names=names,
            confirm_full_liquid_tpd=confirm_full_liquid_tpd,
        )
        refined_error, refined_activity, refined_bound_rhs, refined_bound_ok = (
            measure(refined[0], refined[1], refined[2])
        )
        if not certified(refined_error, refined_bound_ok, refined[2]):
            refuse(refined_error, refined_activity, refined_bound_rhs, refined_bound_ok)
        return (
            (
                *refined[:3],
                solution[3] + refined[3],
                refined[4],
                refined[5],
                refined[6],
                refined[7],
                solution[8] + refined[8],
            ),
            True,
        )

    # _solve_active(relative_tolerance=True) scales f_i by X_i. Since the exact
    # inventory error divides once more by D, scale that solver tolerance by
    # min(D, 1): this targets tol_rel in the exact inventory ratio without
    # loosening the caller's original tolerance. D is recomputed below and the
    # exact certificate is checked again after refinement.
    relative_solve_tol = tol_rel * min(D, 1.0)
    try:
        refined = _solve_active(
            x_target,
            nu,
            lnK,
            S,
            relative_solve_tol,
            max_iter,
            y_init=y,
            relative_tolerance=True,
        )
    except ImccNonconvergenceError as exc:
        # Prefer the strict refinement above to preserve existing results.
        # Nonnegative complexes imply a <= a + nu@g <= D*X*(1 + tol_rel)
        # for a certified inventory. All factors are dimensionless. A free
        # parent can attain equality and exp(log(D*X)) can round high.
        # Use the MQM guard for division and multiplication roundoff only.
        # The inventory test still rejects any relative error above tol_rel.
        limit = bound_rhs * (1.0 + tol_rel + 8.0 * np.finfo(float).eps)
        if certified(relative_error, activity <= limit, D):
            return solution, False
        refuse(relative_error, activity, bound_rhs, bound_ok, cause=exc)

    refined_y, refined_g, refined_D = refined[:3]
    refined_error, refined_activity, refined_bound_rhs, refined_bound_ok = measure(
        refined_y, refined_g, refined_D
    )
    # For a parent with no complex inventory the exact bound is equality, but
    # exp(log(D*X_i)) can round above D*X_i by several ulps. Only when the
    # relative balance already passes, move a violating y_i to the greatest
    # float64 value whose exp is below the bound, then recompute mass action and
    # D. Recheck both conditions after each adjustment; a real residual failure
    # cannot be hidden by this equality-rounding correction.
    if np.all(np.isfinite(refined_error)) and np.all(
        np.abs(refined_error) <= tol_rel
    ):
        while np.any(~refined_bound_ok):
            violating = np.flatnonzero(~refined_bound_ok)
            lower_y = refined_y.copy()
            target_activity = np.nextafter(refined_bound_rhs[violating], 0.0)
            if np.any(target_activity <= 0.0):
                break
            with np.errstate(divide="ignore", invalid="ignore"):
                log_target_activity = np.log(target_activity)
            lower_y[violating] = np.minimum(
                lower_y[violating], log_target_activity
            )
            with np.errstate(over="ignore", invalid="ignore", under="ignore"):
                above_target = np.exp(lower_y[violating]) > target_activity
            while np.any(above_target):
                indices = violating[above_target]
                lower_y[indices] = np.nextafter(lower_y[indices], -np.inf)
                with np.errstate(over="ignore", invalid="ignore", under="ignore"):
                    above_target = np.exp(lower_y[violating]) > target_activity
            if np.any(lower_y < -200.0) or np.array_equal(lower_y, refined_y):
                break
            with np.errstate(over="ignore", invalid="ignore", under="ignore"):
                _f, refined_g, refined_D, _J = _active_residual(
                    lower_y, x_target, nu, lnK, S
                )
            refined_y = lower_y
            refined_error, refined_activity, refined_bound_rhs, refined_bound_ok = (
                measure(refined_y, refined_g, refined_D)
            )
            if not (
                np.all(np.isfinite(refined_error))
                and np.all(np.abs(refined_error) <= tol_rel)
            ):
                break
    if not certified(refined_error, refined_bound_ok, refined_D):
        refuse(
            refined_error,
            refined_activity,
            refined_bound_rhs,
            refined_bound_ok,
        )

    refined_solution = (
        refined_y,
        refined_g,
        refined_D,
        solution[3] + refined[3],
        refined[4],
        refined[5],
        refined[6],
        solution[7],
        solution[8] + refined[8],
    )
    return refined_solution, True


def solve_active_warm(
    x_target: np.ndarray,
    nu: np.ndarray,
    lnK: np.ndarray,
    S: np.ndarray,
    tol: float,
    max_iter: int,
    *,
    y_init: np.ndarray | None = None,
    parent_names: Sequence[str] | None = None,
    mqm_candidate: MqmCandidateBlock | None = None,
    temperature_K: float | None = None,
) -> tuple[
    np.ndarray, np.ndarray, float, int, float, float, float, str, int, bool
]:
    """Solve using ``parent_scaled_balance_inf = ||f / x_target||_inf``.

    The public tolerance is checked against this norm in the Newton and SciPy
    paths. The returned root then passes the separate per-parent relative
    inventory certificate ``f_i / (D * x_target_i)``.
    """
    active_names = (
        tuple(str(name) for name in parent_names)
        if parent_names is not None
        else tuple(_PUBLISHED_PARENT_OXIDES[:len(x_target)])
    )
    if (
        (
            mqm_candidate is not None
            and "MgO" in active_names
            and "SiO2" in active_names
        )
        or _mqm_candidate_v3_or_later_pair_model_active(
            mqm_candidate, active_names
        )
    ):
        if temperature_K is None:
            raise ValueError("temperature_K is required for the MQM candidate")
        if not mqm_candidate.T_range_K[0] <= temperature_K <= mqm_candidate.T_range_K[1]:
            raise ImccTOutsideDatapackDomainError(
                f"temperature {temperature_K:g} K is outside the MQM candidate "
                f"range [{mqm_candidate.T_range_K[0]:g}, "
                f"{mqm_candidate.T_range_K[1]:g}] K"
            )
        solution = _solve_species_pair_active(
            x_target,
            nu,
            lnK,
            S,
            None,
            temperature_K,
            tol,
            max_iter,
            y_init=y_init,
            relative_log_x_recovery=True,
            mqm_candidate=mqm_candidate,
            parent_names=active_names,
        )
        certified, _refined = _certify_active_root(
            x_target,
            nu,
            lnK,
            S,
            tol,
            max_iter,
            solution,
            parent_names=active_names,
            mqm_candidate=mqm_candidate,
            temperature_K=temperature_K,
        )
        return (*certified, False)

    # Active parents are positive by construction; retaining their real scale
    # avoids a 1e-12 floor for ppm and lower feed fractions.
    ideal_y = np.log(x_target)
    if y_init is None:
        y = ideal_y.copy()
    else:
        y = _warm_start_vector(y_init)
        if y.shape != ideal_y.shape or not np.all(np.isfinite(y)):
            raise ImccInvalidWarmStartError(
                "y_init must be a finite vector matching active parents"
            )
    y = np.clip(y, -200.0, 100.0)

    def _newton_attempt(
        trial_lnK: np.ndarray,
        y_init: np.ndarray,
        *,
        scale_rows: bool,
    ) -> tuple[
        tuple[np.ndarray, np.ndarray, float, int, float, float] | None,
        np.ndarray,
        int,
    ]:
        """Try one damped-Newton solve, optionally scaling balance rows."""
        y_attempt = np.clip(
            np.asarray(y_init, dtype=np.float64).copy(), -200.0, 100.0
        )
        for iteration in range(max_iter + 1):
            with np.errstate(over="ignore", invalid="ignore", under="ignore"):
                f, g, D, J = _active_residual(
                    y_attempt, x_target, nu, trial_lnK, S
                )
                scaled = f / x_target
            if not (
                np.all(np.isfinite(scaled))
                and np.all(np.isfinite(g))
                and math.isfinite(float(D))
                and np.all(np.isfinite(J))
            ):
                return None, y_attempt, iteration
            residual_inf = float(np.linalg.norm(scaled, ord=np.inf))
            residual_l2 = float(np.linalg.norm(scaled, ord=2))
            if residual_inf <= tol:
                return (
                    y_attempt,
                    g,
                    float(D),
                    iteration,
                    residual_inf,
                    residual_l2,
                ), y_attempt, iteration
            if iteration == max_iter:
                return None, y_attempt, iteration
            try:
                if scale_rows:
                    step = np.linalg.solve(J / x_target[:, None], -scaled)
                else:
                    step = np.linalg.solve(J, -f)
            except np.linalg.LinAlgError:
                return None, y_attempt, iteration
            if not np.all(np.isfinite(step)):
                return None, y_attempt, iteration

            accepted = False
            alpha = 1.0
            for _ in range(24):
                candidate = y_attempt + alpha * step
                if np.all(candidate >= -200.0) and np.all(candidate <= 100.0):
                    with np.errstate(
                        over="ignore", invalid="ignore", under="ignore"
                    ):
                        trial_f, _trial_g, _trial_D, _trial_J = _active_residual(
                            candidate, x_target, nu, trial_lnK, S
                        )
                        trial_norm = float(
                            np.linalg.norm(trial_f / x_target, ord=np.inf)
                        )
                    if math.isfinite(trial_norm) and trial_norm < residual_inf:
                        y_attempt = candidate
                        accepted = True
                        break
                alpha *= 0.5
            if not accepted:
                return None, y_attempt, iteration
        return None, y_attempt, max_iter

    first, _, direct_iterations = _newton_attempt(lnK, y, scale_rows=False)
    if first is not None:
        y, g, D, newton_iterations, residual_inf, residual_l2 = first
        certified, _refined = _certify_active_root(
            x_target,
            nu,
            lnK,
            S,
            tol,
            max_iter,
            (
                y,
                g,
                D,
                newton_iterations,
                residual_inf,
                residual_l2,
                float(np.linalg.norm(y - ideal_y)),
                "newton",
                0,
            ),
            parent_names=parent_names,
        )
        return (
            *certified,
            False,
        )

    # Follow the association branch inside Newton before using SciPy. Scaling
    # each balance by its analytical amount leaves the root unchanged and puts
    # each parent row on the same relative scale in the linear solve.
    total_iterations = direct_iterations
    continuation_stages = 0
    y_stage = ideal_y.copy()
    for log_lambda in _association_continuation_log_lambdas(nu, lnK, ideal_y):
        stage, y_stage_next, stage_iterations = _newton_attempt(
            lnK + log_lambda,
            y_stage,
            scale_rows=True,
        )
        total_iterations += stage_iterations
        if stage is None:
            break
        continuation_stages += 1
        y_stage = y_stage_next
        if log_lambda == 0.0:
            y, g, D, _stage_iterations, residual_inf, residual_l2 = stage
            certified, _refined = _certify_active_root(
                x_target,
                nu,
                lnK,
                S,
                tol,
                max_iter,
                (
                    y,
                    g,
                    D,
                    total_iterations,
                    residual_inf,
                    residual_l2,
                    float(np.linalg.norm(y - ideal_y)),
                    "newton",
                    continuation_stages,
                ),
                parent_names=parent_names,
            )
            return (
                *certified,
                False,
            )

    # SciPy remains the last resort and receives the latest connected Newton
    # iterate, with each balance scaled to its analytical amount.
    fallback = _solve_active(
        x_target,
        nu,
        lnK,
        S,
        tol,
        max_iter,
        y_init=y_stage,
        relative_tolerance=True,
    )
    certified, _refined = _certify_active_root(
        x_target,
        nu,
        lnK,
        S,
        tol,
        max_iter,
        fallback,
        parent_names=parent_names,
    )
    return (*certified, True)


def _solve_imcc_sf04_with_seed(
    parent_mol: Sequence[float],
    T_K: float,
    datapack: ImccDatapack,
    *,
    allow_extrapolation: bool = False,
    basis: float | None = None,
    extra_mol: Mapping[str, float] | None = None,
    tol: float = 1.0e-12,
    max_iter: int = 100,
    y_init: np.ndarray | None = None,
    relative_recovery: bool = False,
    relative_log_x_recovery: bool = False,
    species_pair_W: np.ndarray | None = None,
    confirm_full_liquid_tpd: bool = True,
) -> tuple[ImccResult, np.ndarray]:
    """
    Solve the IMCC-SF04 ideal-associated-solution equilibrium.

    Parameters
    ----------
    parent_mol:
        Mol vector over the datapack's parent oxides.
    T_K:
        Temperature in Kelvin.
    datapack:
        Mass-action data pack.
    allow_extrapolation:
        If ``True``, evaluate rows outside their declared T domains and mark
        the result as extrapolated; if ``False``, refuse.
    basis:
        Declared normalization basis. If ``None``, ``basis = sum(parent_mol)``.
    extra_mol:
        Optional mapping of additional components. Positive ``Fe2O3`` triggers
        ``ImccFerricInputUnsupportedError``; other positive components trigger
        ``ImccComponentOutsideDomainError``.
    y_init:
        Optional natural-log free-parent fractions aligned with the active
        parents in datapack order. The vector must be finite, match the active
        parent count, and lie inside the solver bounds.
    relative_recovery:
        Internal continuation option to retry an absolute-tolerance stall
        with parent-scaled residuals. Public solves leave this disabled.
    relative_log_x_recovery:
        Internal last-resort option to solve with parent-scaled residuals
        from the ideal-fraction start. The public adapter enables this only
        after its existing recovery stages fail.
    confirm_full_liquid_tpd:
        Internal recovery option; intermediate feed compositions can use a
        locally stable root as a continuation seed without running the
        requested-feed stability gate.
    tol:
        Positive finite infinity-norm residual convergence tolerance. SciPy
        ``least_squares`` receives this value as ``ftol``, ``xtol``, and
        ``gtol``. Non-finite or non-positive ``tol`` is refused before the
        solve: ``residual_inf <= inf`` is true for every finite residual, so
        ``tol=inf`` previously labelled an unmoved initial guess as
        ``status="converged"``.
    max_iter:
        Positive scale used inside ``_solve_active`` to build the SciPy
        ``max_nfev`` budget as ``max(10, max_iter * (n_active + 1))``. The
        solver uses trust-region reflective least-squares and may apply an
        analytic Newton polish when the direct result stalls just above
        tolerance. That success reports ``solver_path="direct-newton-polish"``;
        its ``ImccConvergence.iterations`` count is SciPy ``nfev`` plus the
        Newton correction steps. Other direct successes report SciPy ``nfev``.
        Because of the floor of ten,
        ``max_iter=1`` does not impose a one-evaluation ceiling on the
        paths in ``_solve_active``.

    Returns
    -------
    tuple[ImccResult, np.ndarray]
        The certified result and the pre-refinement log activities to use only
        as a continuation start. The second item is not a returned solution.

    Raises
    ------
    ImccTOutsideDatapackDomainError
        ``T_K`` outside a data-pack row domain.
    ImccCompositionIncompleteError
        Missing, negative, or basis-mismatched input.
    ImccFerricInputUnsupportedError
        ``Fe2O3`` present in ``extra_mol``.
    ImccComponentOutsideDomainError
        Unexpected components in ``extra_mol`` or parent vector length mismatch.
    ImccNonconvergenceError
        Parent-balance residual did not meet ``tol`` inside the function-
        evaluation budget, the solve produced non-finite residuals, or
        ``max_iter <= 0`` so the solve did not run.
    ValueError
        ``tol`` is not a positive finite number, or ``max_iter`` is not
        finite.
    """
    # --- Input validation ----------------------------------------------------
    parent_mol = np.asarray(parent_mol, dtype=float)
    if parent_mol.ndim != 1:
        raise ImccCompositionIncompleteError(
            "parent_mol must be a 1-D array or vector"
        )
    if parent_mol.shape[0] != datapack.n_parents:
        if parent_mol.shape[0] > datapack.n_parents:
            raise ImccComponentOutsideDomainError(
                f"parent vector length {parent_mol.shape[0]} exceeds the "
                f"IMCC-SF04 parent basis of {datapack.n_parents} oxides"
            )
        raise ImccCompositionIncompleteError(
            f"parent vector length {parent_mol.shape[0]} does not match the "
            f"declared {datapack.n_parents} oxide basis"
        )

    if not np.all(np.isfinite(parent_mol)):
        raise ImccCompositionIncompleteError(
            "parent mol vector contains non-finite values"
        )

    if np.any(parent_mol < 0.0):
        raise ImccCompositionIncompleteError(
            "parent mol vector contains negative values"
        )

    # Finite entries can still overflow when summed; the next finiteness check
    # turns that expected condition into the typed refusal callers receive.
    with np.errstate(over="ignore"):
        total = float(parent_mol.sum())
    if not math.isfinite(total):
        raise ImccCompositionIncompleteError("parent mole total is not finite")
    if total <= 0.0:
        raise ImccCompositionIncompleteError("total parent moles are zero")

    if basis is None:
        basis = total
    else:
        basis = float(basis)
        # `basis <= 0.0` alone is not a guard: under IEEE 754 every ordered
        # comparison with nan is False, and inf <= 0 is False, so both pass.
        # The division `parent_mol / basis` below then yields all zeros (inf)
        # or all nan, and the call used to refuse much later as "no positive
        # parent oxides" -- a true refusal carrying a false reason, since the
        # composition was fine and the basis was the invalid input.
        if not math.isfinite(basis) or basis <= 0.0:
            raise ImccCompositionIncompleteError(
                f"declared basis must be a positive finite number, got {basis}"
            )
        if abs(total - basis) > _BASIS_NORMALIZATION_RELATIVE_SLACK * basis:
            raise ImccCompositionIncompleteError(
                f"parent mol sum {total:.12g} does not match declared basis "
                f"{basis:.12g} within 1e-6 relative"
            )

    if not is_declared_real_scalar(T_K, allow_numeric_str=True):
        raise ImccTOutsideDatapackDomainError(
            "temperature must be a real number"
        )
    try:
        T = float(T_K)
    except OverflowError as exc:
        raise ImccTOutsideDatapackDomainError(
            "temperature is too large to represent as a finite Kelvin value"
        ) from exc
    if not math.isfinite(T) or T <= 0.0:
        raise ImccTOutsideDatapackDomainError(
            f"temperature {T_K} is not a positive finite Kelvin value"
        )

    # Extra-component screening (Tier-B/C and ferric refusal).
    if extra_mol:
        for species, mol in extra_mol.items():
            value = float(mol)
            # Checked before the zero-skip and the sign test, for the same
            # IEEE 754 reason as the basis guard: nan and inf pass `< 0.0`.
            if not math.isfinite(value):
                raise ImccCompositionIncompleteError(
                    f"extra component {species} has non-finite moles {value}"
                )
            if value == 0.0:
                continue
            if value < 0.0:
                raise ImccCompositionIncompleteError(
                    f"extra component {species} has negative moles {value}; "
                    "extra components must be non-negative"
                )
            if species == "Fe2O3":
                raise ImccFerricInputUnsupportedError(
                    "Fe2O3 input is unsupported; convert to FeO under the "
                    "caller's redox model before calling IMCC-SF04"
                )
            raise ImccComponentOutsideDomainError(
                f"component {species} is outside the IMCC-SF04 parent basis"
            )

    if not is_declared_real_scalar(tol, allow_numeric_str=True):
        raise ValueError(
            f"tol must be a positive finite residual tolerance, got {tol!r}"
        )
    try:
        tol = float(tol)
    except (OverflowError, TypeError, ValueError) as exc:
        raise ValueError(
            f"tol must be a positive finite residual tolerance, got {tol!r}"
        ) from exc
    if not math.isfinite(tol) or tol <= 0.0:
        raise ValueError(
            f"tol must be a positive finite residual tolerance, got {tol!r}"
        )
    try:
        max_iter_f = float(max_iter)
    except (OverflowError, TypeError, ValueError) as exc:
        raise ValueError(
            f"max_iter must be a finite number, got {max_iter!r}"
        ) from exc
    if not math.isfinite(max_iter_f):
        raise ValueError(
            f"max_iter must be a finite number, got {max_iter!r}"
        )
    if isinstance(max_iter, bool) or not isinstance(max_iter, Integral):
        raise ValueError(
            f"max_iter must be an integer count, got {max_iter!r}"
        )

    # --- Analytical parent fractions on the declared basis -------------------
    # x_i = parent_mol_i / basis. This equals n_i / sum_k n_k only when
    # basis is exactly the parent-mol sum. The acceptance condition is
    # abs(sum(parent_mol) - basis) <= 1e-6 * basis; accepted x is not
    # renormalized. Unit check: moles / moles, dimensionless.
    # Sanity: |1.0000005 - 1| = 5e-7 < 1e-6, hence accepted.
    x = parent_mol / basis
    underflowed = (parent_mol > 0.0) & (x == 0.0)
    if np.any(underflowed):
        index = int(np.flatnonzero(underflowed)[0])
        raise ImccCompositionIncompleteError(
            f"positive {datapack.parent_oxides[index]} amount has an "
            "unrepresentable normalized mole fraction"
        )

    # --- Active parent/complex subset ----------------------------------------
    # A parent with zero analytical moles cannot supply a complex.
    active_parent = x > 0.0
    # A complex is inactive on this path if any parent with nu_ij > 0 is
    # inactive. ImccDatapack refuses all-zero columns, so every complex has
    # at least one required parent; a missing required parent inactivates
    # the complex. Parents with nu_ij == 0 are not required.
    inactive_complex = np.any(
        (datapack.nu > 0.0) & (~active_parent[:, None]), axis=0
    )
    active_complex = ~inactive_complex

    # Temperature-domain check (per-row, fail-loud default). Only active
    # complexes (those that consume at least one present parent) have their
    # declared T domains honored on this path. Domain endpoints are finite
    # by ImccDatapack construction.
    extrapolated = False
    paper_window_rows: list[str] = []
    active_indices = np.flatnonzero(active_complex)
    for idx in active_indices:
        low, high = datapack.domains[idx]
        if T < low or T > high:
            if not allow_extrapolation:
                raise ImccTOutsideDatapackDomainError(
                    f"temperature {T_K} K is outside the declared domain "
                    f"[{low}, {high}] K for complex {datapack.reactions[idx]}"
                )
            extrapolated = True
        paper_domain = datapack.paper_domains[idx]
        if (
            paper_domain is not None
            and low <= T <= high
            and (T < paper_domain[0] or T > paper_domain[1])
        ):
            paper_window_rows.append(datapack.reactions[idx])

    flags = ()
    if paper_window_rows:
        flags = (
            "paper-demonstrated-window: "
            f"T={T:g} K is outside the paper-demonstrated domain for rows: "
            + ", ".join(paper_window_rows),
        )
    if datapack.mqm_candidate is not None:
        flags = (
            *flags,
            "mqm-candidate: " + datapack.mqm_candidate.source_citation,
        )

    # --- Complex equilibrium constants at T (active subset only) ------------
    log10_K_active = datapack.A[active_complex] + datapack.B[active_complex] / T
    lnK_active = LOG10 * log10_K_active

    x_active = x[active_parent]
    nu_active = datapack.nu[active_parent, :][:, active_complex]
    S_active = nu_active.sum(axis=0)
    active_parent_names = tuple(
        datapack.parent_oxides[index]
        for index in np.flatnonzero(active_parent)
    )

    if x_active.size == 0:
        # Should not happen because total > 0.
        raise ImccCompositionIncompleteError("no positive parent oxides")

    if species_pair_W is not None:
        species_indices = np.concatenate((
            np.flatnonzero(active_parent),
            datapack.n_parents + np.flatnonzero(active_complex),
        ))
        active_interaction = species_pair_W[np.ix_(species_indices, species_indices)]
        if active_interaction.shape != (species_indices.size, species_indices.size):
            raise ValueError("species-pair interaction matrix has the wrong shape")
    else:
        active_interaction = None

    mqm_candidate = datapack.mqm_candidate
    # Preserve the published v2 gate below: its CaO–MgO(–FeO) pairs retain
    # the same silica-free limitation. V3 and later add silica-free pairs.
    mqm_active = (
        _mqm_candidate_v3_or_later_pair_model_active(
            mqm_candidate, active_parent_names
        )
        or (
            mqm_candidate is not None
            and "SiO2" in active_parent_names
            and (
                (
                    bool(mqm_candidate.pair_parameters)
                    and any(
                        oxide != "SiO2" and oxide in active_parent_names
                        for oxide in (
                            mqm_candidate.parent_oxide_names
                            or mqm_candidate.free_pool
                        )
                    )
                )
                or (
                    not mqm_candidate.pair_parameters
                    and "MgO" in active_parent_names
                )
            )
        )
    )
    if mqm_active:
        if active_interaction is not None and np.any(active_interaction != 0.0):
            raise ValueError("the MQM candidate cannot be combined with species-pair terms")
        if not mqm_candidate.T_range_K[0] <= T <= mqm_candidate.T_range_K[1]:
            raise ImccTOutsideDatapackDomainError(
                f"temperature {T:g} K is outside the MQM candidate range "
                f"[{mqm_candidate.T_range_K[0]:g}, "
                f"{mqm_candidate.T_range_K[1]:g}] K"
            )
        solution = _solve_species_pair_active(
            x_active,
            nu_active,
            lnK_active,
            S_active,
            None,
            T,
            float(tol),
            int(max_iter),
            y_init=y_init,
            relative_log_x_recovery=(
                relative_recovery or relative_log_x_recovery
            ),
            mqm_candidate=mqm_candidate,
            parent_names=active_parent_names,
            confirm_full_liquid_tpd=confirm_full_liquid_tpd,
        )
        continuation_y = solution[0]
        solution, refined = _certify_active_root(
            x_active,
            nu_active,
            lnK_active,
            S_active,
            tol,
            max_iter,
            solution,
            parent_names=active_parent_names,
            mqm_candidate=mqm_candidate,
            temperature_K=T,
            confirm_full_liquid_tpd=confirm_full_liquid_tpd,
        )
    elif active_interaction is not None and np.any(active_interaction != 0.0):
        solution = _solve_species_pair_active(
            x_active,
            nu_active,
            lnK_active,
            S_active,
            active_interaction,
            T,
            float(tol),
            int(max_iter),
            y_init=y_init,
            relative_log_x_recovery=(
                relative_recovery or relative_log_x_recovery
            ),
        )
        continuation_y = solution[0]
        solution, refined = _certify_active_root(
            x_active,
            nu_active,
            lnK_active,
            S_active,
            tol,
            max_iter,
            solution,
            parent_names=active_parent_names,
            species_pair_interaction=active_interaction,
            temperature_K=T,
        )
    else:
        # Keep the established least-squares starts for reproducibility.
        solve_y_init = y_init
        solve_tol = tol
        relative_tolerance = False
        if relative_log_x_recovery:
            # log(x) is the exact no-complexing solution and keeps this bounded
            # final retry to one start. Cap the scaled tolerance at 1e-14, the
            # precision needed to resolve the trace-parent inventories, without
            # relaxing a stricter caller tolerance.
            solve_y_init = np.log(x_active)
            solve_tol = min(float(tol), 1.0e-14)
            relative_tolerance = True
        try:
            solution = _solve_active(
                x_active,
                nu_active,
                lnK_active,
                S_active,
                solve_tol,
                max_iter,
                y_init=solve_y_init,
                relative_tolerance=relative_tolerance,
            )
        except ImccNonconvergenceError as absolute_error:
            if relative_log_x_recovery:
                # Least squares can stall away from a root or just above its
                # tighter internal cutoff. Follow the association branch with
                # the existing damped Newton solver at the caller's tolerance.
                solution = solve_active_warm(
                    x_active, nu_active, lnK_active, S_active, tol, max_iter,
                    parent_names=active_parent_names,
                )[:-1]
            else:
                if not relative_recovery:
                    raise
                failed_y = np.asarray(
                    absolute_error.diagnostics.get("final_y", ()), dtype=float
                )
                if (
                    failed_y.ndim != 1
                    or failed_y.size != x_active.size
                    or not np.all(np.isfinite(failed_y))
                ):
                    raise
                _failed_f, _failed_g, failed_D, _failed_J = _active_residual(
                    failed_y, x_active, nu_active, lnK_active, S_active
                )
                if not math.isfinite(failed_D) or failed_D <= 0.0:
                    raise
                # The relative solver measures f_i/X_i, while the certificate measures
                # f_i/(D*X_i). Scaling by min(D, 1) targets tol_rel without loosening
                # the public tolerance when the current iterate has D > 1.
                relative_solve_tol = float(tol) * min(failed_D, 1.0)
                try:
                    solution = _solve_active(
                        x_active,
                        nu_active,
                        lnK_active,
                        S_active,
                        relative_solve_tol,
                        max_iter,
                        y_init=failed_y,
                        relative_tolerance=True,
                    )
                except ImccNonconvergenceError:
                    raise absolute_error from None
        if relative_log_x_recovery:
            solution = (*solution[:7], "relative-log-x", solution[8])
        # Keep the original accepted iterate available as a continuation start.
        # The result below is still certified before it leaves this function.
        continuation_y = solution[0]
        solution, refined = _certify_active_root(
            x_active,
            nu_active,
            lnK_active,
            S_active,
            tol,
            max_iter,
            solution,
            parent_names=tuple(
                datapack.parent_oxides[index]
                for index in np.flatnonzero(active_parent)
            ),
        )
        if relative_log_x_recovery:
            solution = (*solution[:7], "relative-log-x", solution[8])
    (
        y_active,
        g_active,
        D,
        iterations,
        res_inf,
        res_l2,
        final_step,
        solver_path,
        continuation_stages,
    ) = solution
    if (
        active_interaction is None or not np.any(active_interaction != 0.0)
    ) and not mqm_active and (
        relative_recovery or relative_log_x_recovery or refined
    ):
        # The absolute path already records these norms. A relative solve or
        # refinement records |f/X|, so recompute |f| only for those uncommon
        # roots and keep the default passing path at the certificate's O(P*C)
        # cost.
        final_residual, _final_g, _final_D, _final_J = _active_residual(
            y_active, x_active, nu_active, lnK_active, S_active
        )
        res_inf = float(np.linalg.norm(final_residual, ord=np.inf))
        res_l2 = float(np.linalg.norm(final_residual, ord=2))

    # Reconstruct the full speciation vector (8 parents + 38 complexes).
    n_parents = datapack.n_parents
    n_complexes = datapack.n_complexes
    parent_x_star = np.zeros(n_parents, dtype=float)
    parent_x_star[active_parent] = np.exp(y_active)
    complex_x = np.zeros(n_complexes, dtype=float)
    complex_x[active_complex] = g_active

    # Activity = unbound parent mole fraction on the total-species basis.
    parent_activity = parent_x_star.copy()

    # gamma_i = x_i* / x_i. Different bases: x_i* is unbound parent on the
    # total-species (N_total) basis; x_i is analytical parent on the
    # declared-basis vector above (n_i / basis).
    #
    # From (2): D = 1 + sum_j (S_j - 1) x_j, and sum_i n_i = N_total * D
    # when x is n / sum(n). Then D = n_analytical / N_total.
    # Unit check: S_j and x_j are dimensionless, so D is dimensionless.
    # Sign of (D - 1) follows (S_j - 1) for each contributing complex:
    #   S_j > 1 (association, e.g. B2): D > 1, N_total shrinks vs n_analytical
    #   S_j = 1: that complex does not change D
    #   S_j < 1 (fractional stoichiometry, allowed by this datapack): D < 1,
    #            N_total grows vs n_analytical
    # For a parent with nu_ij = 0 for every active j, (3) gives gamma_i = D,
    # so gamma_i > 1 on that inert-parent path requires D > 1 (net S > 1).
    # Sanity: B2 (S=2) has gamma_A > 1; one-parent S=0.5, K=1 gives
    # D ≈ 0.691 < 1 and gamma ≈ 0.382.
    with np.errstate(divide="ignore", invalid="ignore"):
        parent_gamma = np.where(x > 0.0, parent_x_star / x, 0.0)

    species_x = np.concatenate([parent_x_star, complex_x])
    species_names = tuple(datapack.parent_oxides) + tuple(datapack.reactions)

    convergence = ImccConvergence(
        iterations=iterations,
        residual_inf=res_inf,
        residual_l2=res_l2,
        total_displacement=final_step,
        solver_path=solver_path,
        continuation_stages=continuation_stages,
        status="converged",
    )

    labels = ImccLabels(
        model_id=datapack.model_id,
        datapack_version=datapack.version,
        coverage={
            name: datapack.coverage.get(name, _UNTRUSTED_IDENTITY_TOKEN)
            for name in species_names
        },
        evidence_class=datapack.evidence_class,
        flags=flags,
    )

    result = ImccResult(
        temperature_K=T,
        parent_oxides=tuple(datapack.parent_oxides),
        parent_mol=parent_mol,
        basis=basis,
        parent_x=x,
        parent_x_star=parent_x_star,
        parent_activity=parent_activity,
        parent_gamma=parent_gamma,
        complex_x=complex_x,
        species_x=species_x,
        species_names=species_names,
        D=D,
        convergence=convergence,
        labels=labels,
        extrapolated=extrapolated,
    )
    return result, continuation_y


def solve_imcc_sf04(
    parent_mol: Sequence[float],
    T_K: float,
    datapack: ImccDatapack,
    *,
    allow_extrapolation: bool = False,
    basis: float | None = None,
    extra_mol: Mapping[str, float] | None = None,
    tol: float = 1.0e-12,
    max_iter: int = 100,
    y_init: np.ndarray | None = None,
) -> ImccResult:
    """Return the certified result of the IMCC-SF04 parent-balance solve."""
    if datapack.model_id == _EXCESS_GIBBS_MODEL_ID:
        raise _ImccExcessGibbsKernelRequiresAdapterError(
            "the public kernel solver is ideal-only for an excess-Gibbs candidate; "
            "pass the loaded wrapper returned by openimcc.model.load_datapack() "
            "to openimcc.model.evaluate()"
        )
    if datapack.mqm_candidate is not None:
        raise ImccMQMCandidateKernelRequiresAdapterError(
            "the public kernel solver is ideal-only for an MQM candidate; "
            "pass the loaded wrapper returned by openimcc.model.load_datapack() "
            "to openimcc.model.evaluate()"
        )
    result, _continuation_y = _solve_imcc_sf04_with_seed(
        parent_mol,
        T_K,
        datapack,
        allow_extrapolation=allow_extrapolation,
        basis=basis,
        extra_mol=extra_mol,
        tol=tol,
        max_iter=max_iter,
        y_init=y_init,
    )
    return result
