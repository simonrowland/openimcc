"""Closed and imposed Fe redox equilibrium on the IMCC liquid kernel."""

from __future__ import annotations

import csv
from collections.abc import Mapping, Sequence
from dataclasses import InitVar, dataclass, field, replace
from fractions import Fraction
from functools import lru_cache
from importlib import resources
import math
from numbers import Real
from pathlib import Path
from threading import RLock
from types import MappingProxyType
from typing import Any, Literal, TYPE_CHECKING

import numpy as np
from scipy.optimize import linprog

from openimcc._constants import MOLAR_MASS_G_MOL, R_J_MOL_K as _R_J_MOL_K
from openimcc.kernel import (
    ImccRefusal,
    _mqm_candidate_component_basis_correction,
    _mqm_candidate_parent_activity_factors,
    _mqm_candidate_v3_or_later_pair_model_active,
    _mqm_candidate_pool_moles_from_parents,
    _mqm_candidate_reduced_balance_jacobian,
    _mqm_free_pool_state,
    _mqm_multicomponent_pool_state,
    active_residual_jacobian,
    solve_active_warm,
)
from openimcc.model import (
    ImccComponentOutsideDomainError,
    ImccLoadedDatapack,
    ImccMalformedDatapackError,
    ImccTOutsideDatapackDomainError,
    ImccUnprovenDatapackError,
    DEFAULT_MELT_PACK_NAME,
    _FEO_LIQUID_CANDIDATE_ABSENT,
    _NO_FEO_LIQUID_CANDIDATE,
    PackRowParticipation,
    _require_mqm_candidate_scope,
    _pack_row_participation,
    load_datapack,
)
from openimcc.redox_pack import (
    RedoxInputError,
    RedoxPack,
    load_redox_pack,
    ln_k_prime,
    species_gibbs_j_mol,
)
from openimcc.scalar_boundary import is_declared_real_scalar
from openimcc.receipt import CalculationReceipt, build_calculation_receipt
from openimcc.standards import (
    PackStandardNotice,
    _cached_check_pack_standards,
    _pack_standard_notices,
    _raise_for_strict_pack_standards,
)

if TYPE_CHECKING:
    from openimcc.profiles import Profile


_DEFAULT_DATAPACK_PATH = (
    Path(__file__).parent / "data" / "packs" / DEFAULT_MELT_PACK_NAME
)
_DEFAULT_REDOX_PACK_PATH = (
    Path(__file__).parent / "data" / "packs" / "openimcc-redox-v6.json"
)
_DG46_FEO_DELTA_G = "27778.965828 - 10.961554232*T"
_FEO_BASIS_CHECK_TEMPERATURES_K = (1200.0, 1600.0, 2200.0)
_FEO_BASIS_TOLERANCE_J_MOL = 1.0
_BERRY_OPTICAL_BASICITY = {
    # Berry et al. (2024, GCA 366, Table 1 and supplementary text) give the
    # seven listed coefficients; Duffy (1989), Table 1, p. 36 prints K2O
    # as 1.4 on the same optical-basicity scale. Cr2O3 is omitted because its value
    # on this scale could not be verified in either cited primary table.
    "SiO2": ("Si", 1, 2, 0.48),
    "Al2O3": ("Al", 2, 3, 0.61),
    "MgO": ("Mg", 1, 1, 0.78),
    "CaO": ("Ca", 1, 1, 1.00),
    "TiO2": ("Ti", 1, 2, 1.10),
    "Na2O": ("Na", 2, 1, 1.15),
    "K2O": ("K", 2, 1, 1.40),
    "FeO": ("Fe", 1, 1, 1.00),
}
_ORIGINAL_LOAD_DATAPACK = load_datapack
_ORIGINAL_LOAD_REDOX_PACK = load_redox_pack
_DEFAULT_PACK_CACHE_LOCK = RLock()
_DEFAULT_DATAPACK_CACHE: tuple[tuple[str, int, int], Any] | None = None
_DEFAULT_REDOX_PACK_CACHE: tuple[tuple[str, int, int], RedoxPack] | None = None


def _unreadable_pack(
    path: Path, exc: OSError | RuntimeError, *, description: str
) -> ImccMalformedDatapackError:
    # Keep a missing or unreadable pack inside the refusal hierarchy.
    # The message names only the file and the OS reason, never a full path;
    # the original exception stays chained as __cause__.
    reason = getattr(exc, "strerror", None) or type(exc).__name__
    return ImccMalformedDatapackError(
        f"{description} {path.name} is not readable: {reason}"
    )


class _RedoxDefaultPackInputError(ImccMalformedDatapackError, RedoxInputError):
    """Keep default-pack schema failures in both public refusal hierarchies."""


def _pack_file_identity(path: Path) -> tuple[str, int, int]:
    # The cache key is (resolved path, mtime_ns, size). A rewrite that leaves
    # all three unchanged is served from the cache: a same-size rewrite that
    # restores mtime_ns, or one on a filesystem whose timestamp resolution is
    # too coarse to register it. Hashing the file on every call would cost
    # what the cache saves, so that limit is accepted for packaged data.
    try:
        resolved = path.resolve(strict=True)
        stat = resolved.stat()
    except (OSError, RuntimeError) as exc:
        raise _unreadable_pack(path, exc, description="default datapack") from exc
    return str(resolved), stat.st_mtime_ns, stat.st_size


def _load_default_datapack() -> Any:
    """Reuse the immutable default melt pack until its file identity changes."""
    if load_datapack is not _ORIGINAL_LOAD_DATAPACK:
        return load_datapack()
    identity = _pack_file_identity(_DEFAULT_DATAPACK_PATH)
    global _DEFAULT_DATAPACK_CACHE
    with _DEFAULT_PACK_CACHE_LOCK:
        if _DEFAULT_DATAPACK_CACHE is None or _DEFAULT_DATAPACK_CACHE[0] != identity:
            try:
                loaded = load_datapack(_DEFAULT_DATAPACK_PATH)
            except OSError as exc:
                raise _unreadable_pack(
                    _DEFAULT_DATAPACK_PATH, exc, description="default datapack"
                ) from exc
            _DEFAULT_DATAPACK_CACHE = (identity, loaded)
        return _DEFAULT_DATAPACK_CACHE[1]


def _load_default_redox_pack() -> RedoxPack:
    """Reuse the recursively read-only redox pack until its file changes."""
    if load_redox_pack is not _ORIGINAL_LOAD_REDOX_PACK:
        return load_redox_pack()
    identity = _pack_file_identity(_DEFAULT_REDOX_PACK_PATH)
    global _DEFAULT_REDOX_PACK_CACHE
    with _DEFAULT_PACK_CACHE_LOCK:
        if _DEFAULT_REDOX_PACK_CACHE is None or _DEFAULT_REDOX_PACK_CACHE[0] != identity:
            try:
                loaded = load_redox_pack()
            except OSError as exc:
                raise _unreadable_pack(
                    _DEFAULT_REDOX_PACK_PATH, exc, description="default datapack"
                ) from exc
            except ValueError as exc:
                raise _RedoxDefaultPackInputError(
                    "default redox datapack "
                    f"{_DEFAULT_REDOX_PACK_PATH.name} is invalid: {exc}"
                ) from exc
            _DEFAULT_REDOX_PACK_CACHE = (identity, loaded)
        return _DEFAULT_REDOX_PACK_CACHE[1]


class RedoxExcessGibbsUnsupportedError(RedoxInputError):
    """The redox solver cannot yet use analytical-parent excess activities."""

    code = "redox_excess_gibbs_unsupported"


class RedoxNoLiveCoupleError(ImccRefusal):
    """No finite oxygen-fugacity equality exists for the supplied feed."""

    code = "redox_no_live_couple"


class RedoxEndpointError(ImccRefusal):
    """A typed absence or one-sided thermodynamic endpoint."""

    code = "redox_endpoint"

    def __init__(
        self,
        message: str,
        *,
        endpoint: str,
        flags: Sequence[str],
        lambda_bound: float | None = None,
        oxygen_residual_mol: float | None = None,
    ) -> None:
        super().__init__(message)
        self.endpoint = endpoint
        self.flags = tuple(flags)
        self.lambda_bound = lambda_bound
        self.oxygen_residual_mol = oxygen_residual_mol


class RedoxNumericalError(ImccRefusal):
    """A derivative or safeguarded root could not produce a finite state."""

    code = "redox_numerical_failure"


@dataclass(frozen=True)
class RedoxResult:
    """A complete redox point with speciation, valence ledger, and row flags.

    ``extrapolated_redox_rows`` lists active redox rows evaluated outside their
    evidence intervals. ``active_row_band_intersection_K`` is the intersection
    of the active base and redox row evidence intervals.
    ``feo_liquid_basis`` identifies the verified FeO(l) standard shared by the
    selected melt and redox packs.
    """

    temperature_K: float
    mode: Literal["closed", "imposed"]
    lambda_ln_f_o2: float
    lambda_sat: float
    parent_moles: Mapping[str, float]
    parent_activity: Mapping[str, float]
    species_moles: Mapping[str, float]
    ferric_fe_mol: float
    ferrous_fe_mol: float
    oxygen_inventory_mol: float | None
    oxygen_mol: float
    oxygen_residual_mol: float | None
    oxygen_uptake_mol: float
    oxygen_capacity_mol_per_ln_f_o2: float
    metal_moles: float
    metal_buffered: bool
    endpoint_status: str
    flags: tuple[str, ...]
    last_resort_ideal_parents: tuple[str, ...]
    extrapolated_redox_rows: tuple[str, ...]
    active_row_band_intersection_K: tuple[float, float]
    solver_path: str
    fallback_fired: bool
    warm_start: tuple[float, ...]
    element_moles_by_oxidation_state: Mapping[str, Mapping[int, float]] = field(
        default_factory=lambda: MappingProxyType({})
    )
    unmodelled_redox_couples: tuple[Mapping[str, Any], ...] = ()
    redox_pack_digest: str = ""
    melt_pack_binding_digest: str | None = None
    chromous_cr_mol: float = 0.0
    chromic_cr_mol: float = 0.0
    cr_oxygen_capacity_mol: float = 0.0
    titanous_ti_mol: float = 0.0
    titanic_ti_mol: float = 0.0
    ti_oxygen_capacity_mol: float = 0.0
    composition_redox_iterations: int = 0
    profile: str | None = None
    violated_axes: tuple[str, ...] = ()
    dependency_axes: tuple[str, ...] = ()
    receipt: CalculationReceipt | None = field(
        default=None, compare=False, hash=False
    )
    pack_row_participation: tuple[PackRowParticipation, ...] = ()
    _pack_standard_notices: InitVar[tuple[PackStandardNotice, ...]] = ()
    feo_liquid_basis: Mapping[str, str] | None = None

    def __post_init__(
        self, _pack_standard_notices: tuple[PackStandardNotice, ...]
    ) -> None:
        object.__setattr__(self, "_pack_standard_notices", _pack_standard_notices)

    @property
    def notices(self) -> tuple[PackStandardNotice, ...]:
        return self._pack_standard_notices

    @property
    def speciation(self) -> Mapping[str, float]:
        """Alias for species amounts, in moles of formula units."""
        return self.species_moles

    @property
    def partition(self) -> Mapping[str, float]:
        """Return the Fe metal and dissolved-Fe ledger."""
        return MappingProxyType(
            {
                "Fe_dissolved_mol": self.parent_moles["FeO"],
                "Fe_metal_mol": self.metal_moles,
            }
        )


@dataclass(frozen=True)
class _LiquidState:
    parent_moles: np.ndarray
    basis: float
    active_parent: np.ndarray
    active_complex: np.ndarray
    complex_names: tuple[str, ...]
    complex_oxygen_counts: np.ndarray
    complex_oxygen_deltas: np.ndarray
    complex_lambda_shift: np.ndarray
    x_target: np.ndarray
    nu: np.ndarray
    lnK: np.ndarray
    S: np.ndarray
    y: np.ndarray
    g: np.ndarray
    D: float
    J: np.ndarray
    solver_path: str
    iterations: int
    residual_inf: float
    residual_l2: float
    total_displacement: float
    continuation_stages: int
    inner_fallback_fired: bool
    composition_redox_iterations: int = 0


@dataclass(frozen=True)
class _Response:
    oxygen_mol: float
    oxygen_capacity: float
    oxygen_derivative_m: float
    lambda_sat_derivative_m: float
    y_lambda: np.ndarray
    y_m: np.ndarray


def _parent_records(redox_pack: RedoxPack) -> dict[str, Mapping[str, Any]]:
    return {str(parent["element"]): parent for parent in redox_pack.parents}


def _redox_parent_names(redox_pack: RedoxPack) -> tuple[str, ...]:
    return tuple(
        str(parent["parent_oxide"]).removesuffix("(l)")
        for parent in redox_pack.parents
    )


def _redox_parent_stoichiometry(
    base_datapack: Any, redox_pack: RedoxPack
) -> np.ndarray:
    parent_names = _redox_parent_names(redox_pack)
    parent_index = {name: index for index, name in enumerate(parent_names)}
    nu = np.zeros(
        (len(parent_names), base_datapack.n_complexes), dtype=np.float64
    )
    for base_index, name in enumerate(base_datapack.parent_oxides):
        if name in parent_index:
            nu[parent_index[name], :] = base_datapack.nu[base_index, :]
    return nu


def _redox_complex_rows(redox_pack: RedoxPack) -> tuple[Mapping[str, Any], ...]:
    parent_names = set(_redox_parent_names(redox_pack))
    return tuple(
        row
        for row in redox_pack.rows
        if str(row["complex"]).removesuffix("(l)") not in parent_names
    )


def _linear_composition_coefficients(row: Mapping[str, Any]) -> Mapping[str, Any] | None:
    legacy = row.get("composition_coefficients")
    if legacy is not None:
        return legacy
    term = row.get("composition_term")
    if term is not None and term.get("kind") == "linear_cation_fractions":
        return term["coefficients"]
    return None


def _redox_complex_stoichiometry(
    parent_names: Sequence[str],
    rows: Sequence[Mapping[str, Any]],
) -> np.ndarray:
    parent_index = {name: index for index, name in enumerate(parent_names)}
    nu = np.zeros((len(parent_names), len(rows)), dtype=np.float64)
    for column, row in enumerate(rows):
        for parent, amount in row["nu"].items():
            nu[parent_index[str(parent).removesuffix("(l)")], column] = float(amount)
    return nu


def _parent_oxygen_counts(
    parent_names: Sequence[str], redox_pack: RedoxPack
) -> np.ndarray:
    by_oxide = {
        str(parent["parent_oxide"]).removesuffix("(l)"): parent
        for parent in redox_pack.parents
    }
    return np.asarray(
        [
            float(by_oxide[name]["parent_formula_atoms"].get("O", 0.0))
            for name in parent_names
        ],
        dtype=np.float64,
    )


def _active_oxygen_changing_elements(
    parent_moles: np.ndarray, redox_pack: RedoxPack
) -> tuple[str, ...]:
    """Return elements with an available oxygen-changing redox-pack row."""
    parent_names = _redox_parent_names(redox_pack)
    rows = _redox_complex_rows(redox_pack)
    if not rows:
        return ()
    nu = _redox_complex_stoichiometry(parent_names, rows)
    oxygen_delta = np.asarray(
        [
            float(
                redox_pack.content["thermo_species"][str(row["complex"])]
                ["formula_atoms"].get("O", 0.0)
            )
            for row in rows
        ],
        dtype=np.float64,
    ) - _parent_oxygen_counts(parent_names, redox_pack) @ nu
    active = np.all(
        (nu <= 0.0) | (parent_moles[:, np.newaxis] > 0.0), axis=0
    ) & (oxygen_delta != 0.0)
    elements: list[str] = []
    for column in np.flatnonzero(active):
        for index in np.flatnonzero(nu[:, column] > 0.0):
            element = str(redox_pack.parents[int(index)]["element"])
            if element not in elements:
                elements.append(element)
    return tuple(elements)


def _complex_oxygen_data(
    base_datapack: Any,
    redox_pack: RedoxPack,
    parent_oxygen: np.ndarray,
    redox_rows: Sequence[Mapping[str, Any]],
    redox_nu: np.ndarray,
) -> tuple[tuple[str, ...], np.ndarray, np.ndarray, np.ndarray]:
    base_oxygen = parent_oxygen @ _redox_parent_stoichiometry(
        base_datapack, redox_pack
    )
    thermo_species = redox_pack.content["thermo_species"]
    product_oxygen = np.asarray(
        [
            float(thermo_species[str(row["complex"])]["formula_atoms"].get("O", 0.0))
            for row in redox_rows
        ],
        dtype=np.float64,
    )
    consumed_oxygen = parent_oxygen @ redox_nu
    # Premise: registered parents are the reduced composition basis. Algebra:
    # Delta-O = O_product - sum(nu_i*O_parent_i), including oxygen inherited
    # from consumed pseudo-complexes. Units are mol O atoms per mol product.
    # Sanity: FeO1.5 has +0.5 O; Fe3O4 on three FeO parents has +1 O.
    oxygen_delta = product_oxygen - consumed_oxygen
    oxygen_counts = np.concatenate((base_oxygen, product_oxygen))
    deltas = np.concatenate(
        (np.zeros(base_datapack.n_complexes, dtype=np.float64), oxygen_delta)
    )
    shifts = np.concatenate(
        (
            np.zeros(base_datapack.n_complexes, dtype=np.float64),
            0.5 * oxygen_delta,
        )
    )
    names = tuple(base_datapack.reactions) + tuple(
        str(row["complex"]) for row in redox_rows
    )
    return names, oxygen_counts, deltas, shifts


def _oxygen_inventory_targets(
    parent_moles: np.ndarray,
    oxygen_parent_counts: np.ndarray,
    fe_index: int,
    oxygen_inventory: float,
    redox_pack: RedoxPack,
) -> tuple[float, float, bool]:
    parent_names = _redox_parent_names(redox_pack)
    redox_rows = _redox_complex_rows(redox_pack)
    redox_nu = _redox_complex_stoichiometry(parent_names, redox_rows)
    thermo_species = redox_pack.content["thermo_species"]
    product_oxygen = np.asarray(
        [
            float(thermo_species[str(row["complex"])]["formula_atoms"].get("O", 0.0))
            for row in redox_rows
        ],
        dtype=np.float64,
    )
    row_oxygen_delta = product_oxygen - oxygen_parent_counts @ redox_nu
    shared_positive_rows = bool(
        np.any(
            np.count_nonzero(
                (redox_nu > 0.0) & (row_oxygen_delta[np.newaxis, :] > 0.0),
                axis=1,
            )
            > 1
        )
    )

    # Premise: a row's extent is limited by each consumed parent. Algebra:
    # n_max=min_i(n_i/nu_ij), so its endpoint shift is Delta-O_j*n_max.
    # Units are mol O atoms. Sanity: FeO1.5 adds 0.5 O/Fe; TiO removes 1 O/Ti.
    # Premise: rows sharing a parent compete for the same feed. Algebra: the
    # feasible row extents satisfy nu @ n <= parent_moles and n >= 0; min/max
    # of Delta-O @ n give the endpoint shifts. Units are mol O atoms. Sanity:
    # TiO3 and TiO4 cannot each consume the full amount of one TiO2 parent.
    # A missing required parent forces that row's extent to zero, so it cannot
    # create a shared-feed constraint for this inventory.
    active_redox_rows = np.all(
        (redox_nu <= 0.0) | (parent_moles[:, np.newaxis] > 0.0), axis=0
    )
    oxygen_exchange_rows = active_redox_rows & (row_oxygen_delta != 0.0)
    shared_parent = bool(
        np.any(
            np.count_nonzero(redox_nu[:, oxygen_exchange_rows] > 0.0, axis=1)
            > 1
        )
    )
    if shared_parent:
        constraints = {
            "A_ub": redox_nu,
            "b_ub": parent_moles,
            "bounds": (0.0, None),
            "method": "highs",
        }
        minimum = linprog(row_oxygen_delta, **constraints)
        maximum = linprog(-row_oxygen_delta, **constraints)
        if not minimum.success or not maximum.success:
            raise RedoxNumericalError(
                "could not determine shared-parent oxygen inventory limits"
            )
        minimum_extents = minimum.x
        maximum_extents = maximum.x
    else:
        # With disjoint active rows, each objective is separable by row. Its
        # optimum is zero or the limiting parent ratio, selected by Delta-O.
        minimum_extents = np.zeros(len(redox_rows), dtype=np.float64)
        maximum_extents = np.zeros(len(redox_rows), dtype=np.float64)
        for column, delta in enumerate(row_oxygen_delta):
            if delta == 0.0:
                continue
            consumed = np.flatnonzero(redox_nu[:, column] > 0.0)
            if consumed.size == 0:
                continue
            max_extent = min(
                float(parent_moles[index]) / float(redox_nu[index, column])
                for index in consumed
            )
            if delta < 0.0:
                minimum_extents[column] = max_extent
            else:
                maximum_extents[column] = max_extent

    exact_parent_oxygen = sum(
        (
            Fraction(float(parent_moles[index]))
            * Fraction(float(oxygen_parent_counts[index]))
            for index in range(len(parent_moles))
        ),
        Fraction(),
    )
    exact_minimum_change = sum(
        (
            Fraction(float(delta)) * Fraction(float(extent))
            for delta, extent in zip(row_oxygen_delta, minimum_extents)
        ),
        Fraction(),
    )
    exact_maximum_change = sum(
        (
            Fraction(float(delta)) * Fraction(float(extent))
            for delta, extent in zip(row_oxygen_delta, maximum_extents)
        ),
        Fraction(),
    )
    exact_fe_consumption = sum(
        (
            Fraction(float(redox_nu[fe_index, column]))
            * Fraction(float(extent))
            for column, extent in enumerate(minimum_extents)
        ),
        Fraction(),
    )
    # Premise: minimizing extents can lock Fe in a product. Algebra:
    # O_min=O_parent-O_Fe*(n_Fe-nu_Fe@n_min)+DeltaO@n_min. Units are mol O.
    # Sanity: FeO+TiO2->FeTiO+O2 leaves 0.75 FeO and has O_min=0.25.
    exact_minimum = (
        exact_parent_oxygen
        - Fraction(float(parent_moles[fe_index]))
        * Fraction(float(oxygen_parent_counts[fe_index]))
        + Fraction(float(oxygen_parent_counts[fe_index]))
        * exact_fe_consumption
        + exact_minimum_change
    )
    exact_maximum = exact_parent_oxygen + exact_maximum_change
    exact_inventory = Fraction(float(oxygen_inventory))
    return (
        float(exact_inventory - exact_minimum),
        float(exact_maximum - exact_inventory),
        shared_positive_rows,
    )


def _inventory_parent_moles(
    inventory: Mapping[str, float],
    parent_names: Sequence[str],
    redox_pack: RedoxPack,
    *,
    require_oxygen: bool,
) -> tuple[np.ndarray, float | None]:
    if not isinstance(inventory, Mapping):
        raise RedoxInputError("inventory must map element symbols to mol atoms")
    records = _parent_records(redox_pack)
    allowed = set(records) | {"O"}
    element_moles: dict[str, float] = {}
    for element, raw in inventory.items():
        if isinstance(raw, bool) or not isinstance(raw, Real):
            raise RedoxInputError(f"inventory amount for {element!r} must be real")
        try:
            amount = float(raw)
        except OverflowError as exc:
            raise RedoxInputError(
                f"inventory amount for {element!r} is too large to represent"
            ) from exc
        if not math.isfinite(amount) or amount < 0.0:
            raise RedoxInputError(
                f"inventory amount for {element!r} must be finite and non-negative"
            )
        element_moles[element] = amount
    unknown = {
        element
        for element, amount in element_moles.items()
        if element not in allowed and amount > 0.0
    }
    if unknown:
        raise ImccComponentOutsideDomainError(
            f"inventory names unregistered element(s): {sorted(unknown)}"
        )
    if require_oxygen and "O" not in element_moles:
        raise RedoxInputError("closed mode requires total oxygen in mol O atoms")
    oxygen = element_moles.get("O")

    parent_index = {name: index for index, name in enumerate(parent_names)}
    parent_moles = np.zeros(len(parent_names), dtype=np.float64)
    for element, amount in element_moles.items():
        if element == "O" or amount == 0.0:
            continue
        record = records[element]
        parent_name = str(record["parent_oxide"]).removesuffix("(l)")
        if parent_name not in parent_index:
            raise ImccComponentOutsideDomainError(
                f"{element} has no populated liquid parent in this redox core"
            )
        count = float(record["parent_formula_atoms"].get(element, 0.0))
        if count <= 0.0:
            raise RedoxInputError(f"parent formula for {element} has no {element}")
        parent_amount = amount / count
        if parent_amount == 0.0:
            raise RedoxNumericalError(
                f"positive {element} inventory underflows during conversion "
                f"to {parent_name} moles"
            )
        parent_moles[parent_index[parent_name]] += parent_amount

    if not np.any(parent_moles > 0.0):
        raise RedoxNoLiveCoupleError("inventory has no supported liquid parents")
    return parent_moles, oxygen


def _active_inner_once(
    parent_moles: np.ndarray,
    temperature_K: float,
    lambda_value: float,
    base_datapack: Any,
    redox_pack: RedoxPack,
    *,
    fallback_counter: list[int] | None = None,
    exclude_fe_redox: bool = False,
    y_init: np.ndarray | None = None,
    tol: float,
    max_iter: int,
    composition_ln_k: Mapping[str, float] | None = None,
) -> _LiquidState:
    parent_names = _redox_parent_names(redox_pack)
    _require_mqm_candidate_scope(
        parent_names, parent_moles, base_datapack.mqm_candidate
    )
    redox_rows = _redox_complex_rows(redox_pack)
    if exclude_fe_redox:
        fe_parent_names = {
            str(parent["parent_oxide"]).removesuffix("(l)")
            for parent in redox_pack.parents
            if str(parent["element"]) == "Fe"
        }
        redox_rows = tuple(
            row
            for row in redox_rows
            if not any(
                float(amount) > 0.0
                and str(parent).removesuffix("(l)") in fe_parent_names
                for parent, amount in row["nu"].items()
            )
        )
    redox_nu = _redox_complex_stoichiometry(parent_names, redox_rows)
    registered_parent_names = set(parent_names)
    unregistered_parent_indices = tuple(
        index
        for index, name in enumerate(base_datapack.parent_oxides)
        if name not in registered_parent_names
    )
    unregistered_parent_rows = (
        np.any(base_datapack.nu[list(unregistered_parent_indices), :] > 0.0, axis=0)
        if unregistered_parent_indices
        else np.zeros(base_datapack.n_complexes, dtype=bool)
    )
    nu_full = np.column_stack(
        (_redox_parent_stoichiometry(base_datapack, redox_pack), redox_nu)
    )
    lnK_base = np.log(10.0) * (
        base_datapack.A + base_datapack.B / temperature_K
    )
    redox_lnK: list[float] = []
    active_parent_names = {
        parent_names[index]
        for index in np.flatnonzero(parent_moles > 0.0)
    }
    for row in redox_rows:
        if any(
            float(amount) > 0.0
            and str(parent).removesuffix("(l)") not in active_parent_names
            for parent, amount in row["nu"].items()
        ):
            # An inactive association has zero extent and its K is discarded
            # below; do not reject its absent reactants because of its domain.
            redox_lnK.append(0.0)
            continue
        try:
            if row.get("composition_coefficients") is not None or row.get("composition_term") is not None:
                # Supplied by the fixed point from measured melt ratios and
                # mapped to the kernel's formula-unit mass-action basis.
                redox_lnK.append(
                    float((composition_ln_k or {}).get(str(row["complex"]), 0.0))
                )
            else:
                redox_lnK.append(
                    ln_k_prime(
                        redox_pack,
                        row,
                        temperature_K,
                        ln_f_o2=lambda_value,
                        allow_extrapolation=True,
                    )
                )
        except ValueError as exc:
            raise ImccTOutsideDatapackDomainError(
                f"temperature {temperature_K:g} K cannot be evaluated for "
                f"{row['complex']} because species G(T) evaluation failed: {exc}"
            ) from exc
    lnK_full = np.concatenate((lnK_base, np.asarray(redox_lnK, dtype=np.float64)))
    parent_oxygen = _parent_oxygen_counts(parent_names, redox_pack)
    complex_names, complex_oxygen, complex_delta, complex_shift = (
        _complex_oxygen_data(
            base_datapack,
            redox_pack,
            parent_oxygen,
            redox_rows,
            redox_nu,
        )
    )
    basis = float(np.sum(parent_moles))
    active_parent = parent_moles > 0.0
    inactive_complex = np.any(
        (nu_full > 0.0) & (~active_parent[:, None]), axis=0
    ) | np.concatenate(
        (unregistered_parent_rows, np.zeros(len(redox_rows), dtype=bool))
    )
    active_complex = ~inactive_complex
    active_parent_moles = parent_moles[active_parent]
    x_target = active_parent_moles / basis
    underflowed = x_target == 0.0
    if np.any(underflowed):
        # The feed amount remains active even when its normalized fraction is
        # below float64 range. Form its scale as log(n)-log(basis) for the
        # typed refusal; never pass a synthetic zero to the log-space kernel.
        active_indices = np.flatnonzero(active_parent)
        active_index = int(active_indices[int(np.flatnonzero(underflowed)[0])])
        log_fraction = math.log(float(parent_moles[active_index])) - math.log(basis)
        parent_name = parent_names[active_index]
        raise RedoxNumericalError(
            f"positive active parent {parent_name} has an unrepresentable float64 "
            f"mole fraction (ln fraction={log_fraction:g}); it remains in the "
            "active inventory but is outside the normalized solve range"
        )
    if y_init is None:
        internal_log_fractions = np.log(x_target)
        range_limited = np.flatnonzero(internal_log_fractions < -200.0)
        if range_limited.size:
            active_index = int(np.flatnonzero(active_parent)[int(range_limited[0])])
            raise RedoxNumericalError(
                "internal log-fraction seed for positive active parent "
                f"{parent_names[active_index]} has ln fraction "
                f"{internal_log_fractions[int(range_limited[0])]:g}, below "
                "the solver lower bound -200"
            )
    nu = nu_full[active_parent, :][:, active_complex]
    lnK = lnK_full[active_complex]
    S = np.sum(nu, axis=0)
    (
        y,
        g,
        D,
        iterations,
        residual_inf,
        residual_l2,
        total_displacement,
        solver_path,
        continuation_stages,
        inner_fallback_fired,
    ) = solve_active_warm(
        x_target,
        nu,
        lnK,
        S,
        tol,
        max_iter,
        y_init=y_init,
        parent_names=tuple(
            parent_names[index] for index in np.flatnonzero(active_parent)
        ),
        mqm_candidate=base_datapack.mqm_candidate,
        temperature_K=temperature_K,
    )
    if fallback_counter is not None:
        fallback_counter[0] += int(inner_fallback_fired)
    active_names = tuple(
        parent_names[index] for index in np.flatnonzero(active_parent)
    )
    mqm_candidate = base_datapack.mqm_candidate
    if (
        _mqm_candidate_v3_or_later_pair_model_active(
            mqm_candidate, active_names
        )
    ):
        J = _mqm_candidate_reduced_balance_jacobian(
            y,
            g,
            x_target,
            nu,
            lnK,
            S,
            temperature_K,
            active_names,
            mqm_candidate=mqm_candidate,
        )
    elif mqm_candidate is not None and {
        "MgO", "SiO2"
    } <= set(active_names):
        # Preserve the pre-v3 redox Jacobian path for v1/v2.
        J = _mqm_candidate_reduced_balance_jacobian(
            y,
            g,
            x_target,
            nu,
            lnK,
            S,
            temperature_K,
            active_names,
        )
    else:
        _f, _g, _D, J = active_residual_jacobian(y, x_target, nu, lnK, S, np)
    return _LiquidState(
        parent_moles=parent_moles,
        basis=basis,
        active_parent=np.flatnonzero(active_parent),
        active_complex=np.flatnonzero(active_complex),
        complex_names=complex_names,
        complex_oxygen_counts=complex_oxygen,
        complex_oxygen_deltas=complex_delta,
        complex_lambda_shift=complex_shift,
        x_target=x_target,
        nu=nu,
        lnK=lnK,
        S=S,
        y=y,
        g=g,
        D=float(D),
        J=J,
        solver_path=solver_path,
        iterations=iterations,
        residual_inf=float(residual_inf),
        residual_l2=float(residual_l2),
        total_displacement=float(total_displacement),
        continuation_stages=int(continuation_stages),
        inner_fallback_fired=bool(inner_fallback_fired),
    )


def _composition_conditioned_effective_ln_k(
    state: _LiquidState,
    temperature_K: float,
    lambda_value: float,
    base_datapack: Any,
    redox_pack: RedoxPack,
) -> dict[str, float]:
    """Map the source single-cation ratio to the kernel formula-unit K."""
    active_parent_names = {
        _redox_parent_names(redox_pack)[int(index)]
        for index in state.active_parent
    }
    rows = [
        row for row in _redox_complex_rows(redox_pack)
        if (
            _linear_composition_coefficients(row) is not None
            or (
                row.get("composition_term") is not None
                and row["composition_term"].get("kind") == "optical_basicity"
            )
        )
        and any(
            float(amount) > 0.0
            and str(parent).removesuffix("(l)") in active_parent_names
            for parent, amount in row.get("nu", {}).items()
        )
    ]
    if not rows:
        return {}
    species = _state_species(state, base_datapack, redox_pack)[1]
    ledger = _element_moles_by_oxidation_state(
        species, base_datapack, redox_pack, 0.0
    )
    cations = {
        element: math.fsum(
            amount for oxidation, amount in states.items()
            if element != "Fe" or oxidation in {2, 3}
        )
        for element, states in ledger.items()
        if element != "O"
    }
    denominator = math.fsum(cations.values())
    if denominator <= 0.0:
        return {str(row["complex"]): 0.0 for row in rows}
    oxide_fraction = {
        "NaO0.5": cations.get("Na", 0.0) / denominator,
        "MgO": cations.get("Mg", 0.0) / denominator,
        "Fe2+O": ledger.get("Fe", {}).get(2, 0.0) / denominator,
        "AlO1.5": cations.get("Al", 0.0) / denominator,
        "Fe3+O1.5": ledger.get("Fe", {}).get(3, 0.0) / denominator,
        "KO0.5": cations.get("K", 0.0) / denominator,
        "CaO": cations.get("Ca", 0.0) / denominator,
        "TiO2": cations.get("Ti", 0.0) / denominator,
    }
    composition = {
        str(row["complex"]): math.fsum(
            float(coefficient) * oxide_fraction.get(str(oxide), 0.0)
            for oxide, coefficient in (_linear_composition_coefficients(row) or {}).items()
        )
        for row in rows
        if _linear_composition_coefficients(row) is not None
    }
    parent_names = _redox_parent_names(redox_pack)
    active_parent_log_activity = {
        parent_names[int(index)]: float(log_activity)
        for index, log_activity in zip(state.active_parent, state.y)
    }
    cr_parent_name = next((
        str(parent["parent_oxide"]).removesuffix("(l)")
        for parent in redox_pack.parents if str(parent["element"]) == "Cr"
    ), None)
    # Source premise: log10(Cr3+/Cr2+) is specified for single-cation oxides.
    # For the reduction row nu_O2=+1/4, ln(Cr2+/Cr3+)=ln(Kred)-lambda/4,
    # hence ln(Kred)=ln(Cr2+/Cr3+)+lambda/4. The kernel's concentration K'
    # includes the fugacity term, so ln(K')=ln(Kred)-lambda/4=ln(Cr2+/Cr3+).
    # Its formula-unit basis has x(CrO)=K'*x(Cr2O3)^0.5, while atom totals are
    # n(Cr2+)=n(CrO), n(Cr3+)=2*n(Cr2O3). Therefore K'=2*(Cr2+/Cr3+)*sqrt(aCr2O3).
    # All activities and K values are dimensionless; factor 2 counts Cr atoms
    # per Cr2O3 parent formula. For Apollo 14072 at 1673 K and IW-1 this maps
    # the published Apollo 14072 composition (Neal, 2006; NASA Lunar Sample
    # Compendium, Table 1) to Cr2+/sumCr≈0.875.
    qfm_log10 = 8.58 - 25050.0 / temperature_K
    delta_qfm = lambda_value / math.log(10.0) - qfm_log10
    effective_ln_k: dict[str, float] = {}
    for row in rows:
        if _linear_composition_coefficients(row) is None:
            continue
        log10_cr3_cr2 = (
            0.25 * delta_qfm + 3031.0 / temperature_K - 2.26
            + composition[str(row["complex"])]
        )
        log_cr2_cr3 = -math.log(10.0) * log10_cr3_cr2
        parent_log_activity = active_parent_log_activity.get(str(cr_parent_name), 0.0)
        effective_ln_k[str(row["complex"])] = (
            math.log(2.0) + log_cr2_cr3 + 0.5 * parent_log_activity
        )
    optical_basicity = _berry_optical_basicity(ledger)
    for row in rows:
        term = row.get("composition_term")
        if term is None:
            continue
        if term["kind"] == "linear_cation_fractions":
            continue
        if term["kind"] != "optical_basicity":
            raise RedoxNumericalError("unsupported composition-conditioned redox term")
        # Berry eq. 7 gives log K' for the reverse ratio. The reduction row
        # has product TiO1.5 and positive nu_O2=1/4. Its effective ln K'
        # includes -nu*lambda, giving eq. 6's log(Ti3+/Ti4+) = -logK' -
        # 1/4 log fO2. Correct for other Ti(IV)
        # complexes: n(Ti3+)/n(Ti4+) = Krow*n(TiO2 parent)/n(Ti4 total).
        # All ratios and log K terms are dimensionless; the correction is the
        # log of mol Ti divided by mol Ti. With only parent and product Ti,
        # total_ti4/free_tio2 is one and Berry's ratio is recovered directly.
        log_k_prime = (
            float(term["A"])
            + float(term["B_lambda"]) * optical_basicity
            + float(term["C_over_T"]) / temperature_K
        )
        free_tio2 = species.get("TiO2", 0.0)
        total_ti4 = ledger.get("Ti", {}).get(4, 0.0)
        correction = (
            math.log(total_ti4 / free_tio2)
            if free_tio2 > 0.0 and total_ti4 > 0.0
            else 0.0
        )
        effective_ln_k[str(row["complex"])] = (
            -math.log(10.0) * log_k_prime - 0.25 * lambda_value + correction
        )
    return effective_ln_k


def _berry_optical_basicity(
    ledger: Mapping[str, Mapping[int, float]],
) -> float:
    """Evaluate Berry's oxygen-weighted Lambda from current oxide amounts.

    Premise: Berry defines Lambda=sum(Lambda_i*m_i*n_i)/sum(m_i*n_i).
    The ledger stores cation moles, so divide by cations per oxide formula to
    recover m_i before multiplying by oxygen atoms n_i. Lambda_i and n_i are
    dimensionless, leaving mol O in numerator and denominator. Sanity: a
    single-oxide melt returns that oxide's Lambda_i.
    """
    oxide_moles = {
        "Si": math.fsum(ledger.get("Si", {}).values()),
        "Al": math.fsum(ledger.get("Al", {}).values()),
        "Mg": math.fsum(ledger.get("Mg", {}).values()),
        "Ca": math.fsum(ledger.get("Ca", {}).values()),
        "Ti": math.fsum(ledger.get("Ti", {}).values()),
        "Na": math.fsum(ledger.get("Na", {}).values()),
        "K": math.fsum(ledger.get("K", {}).values()),
        "Fe": math.fsum(ledger.get("Fe", {}).get(state, 0.0) for state in (2, 3)),
    }
    # Berry's Lambda is Σ(X_i n_i Λ_i) / Σ(X_i n_i). Since X_i are oxide
    # formula mole fractions, the shared normalization cancels; divide cation
    # moles by cations per formula unit to recover X_i's proportional moles,
    # then multiply each oxide's oxygen count n_i into both sums. The result is
    # mol-O-weighted basicity divided by mol O, so Lambda is dimensionless.
    weighted: list[float] = []
    oxygen: list[float] = []
    for element, cations, oxygens, coefficient in _BERRY_OPTICAL_BASICITY.values():
        formula_moles = oxide_moles[element] / cations
        oxygen_moles = formula_moles * oxygens
        weighted.append(coefficient * oxygen_moles)
        oxygen.append(oxygen_moles)
    denominator = math.fsum(oxygen)
    return math.fsum(weighted) / denominator if denominator > 0.0 else 0.0


# The log-activity solve exponentiates sums with terms of order 60 for
# mole fractions near 1e-25. A rounding error of eps*60 in log activity
# becomes the same relative error in exp(y). Allow two such terms, rounded
# up to 128 eps, in both the scaled residual and the inventory certificate.
_INNER_BALANCE_FLOOR = 128.0 * math.ulp(1.0)


def _active_inner(
    parent_moles: np.ndarray,
    temperature_K: float,
    lambda_value: float,
    base_datapack: Any,
    redox_pack: RedoxPack,
    *,
    fallback_counter: list[int] | None = None,
    exclude_fe_redox: bool = False,
    y_init: np.ndarray | None = None,
    tol: float,
    max_iter: int,
) -> _LiquidState:
    tol = max(tol, _INNER_BALANCE_FLOOR)
    composition_rows = [
        row for row in _redox_complex_rows(redox_pack)
        if (
            _linear_composition_coefficients(row) is not None
            or (
                row.get("composition_term") is not None
                and row["composition_term"].get("kind") == "optical_basicity"
            )
        )
        and not exclude_fe_redox
        and any(
            float(amount) > 0.0
            and parent_moles[_redox_parent_names(redox_pack).index(
                str(parent).removesuffix("(l)")
            )] > 0.0
            for parent, amount in row["nu"].items()
        )
    ]
    if not composition_rows:
        return _active_inner_once(
            parent_moles, temperature_K, lambda_value, base_datapack, redox_pack,
            fallback_counter=fallback_counter, exclude_fe_redox=exclude_fe_redox,
            y_init=y_init, tol=tol, max_iter=max_iter,
        )

    # Composition-conditioned Cr and Ti rows share one mass-action solve.
    # Their effective K values use valence fractions from that same solution.
    # The Cr map slopes measured on trace and closed melts are -0.435 and
    # -0.078. Half-relaxation therefore contracts by |(1+s)/2| = 0.283 and
    # 0.461, but needs 20-32 solves from the initial 7-9 ln(K) gap. Anderson
    # m=1 chooses alpha to minimize ||(1-alpha)r_k + alpha*r_(k-1)||, where
    # r=g(x)-x; alpha=<r_k, r_k-r_(k-1)>/||r_k-r_(k-1)||^2. Mixing g(x_k) and
    # g(x_(k-1)) by these weights preserves the fixed point and, for an affine
    # scalar map, cancels its residual exactly. The smooth Cr map is locally
    # affine, so this secant step accelerates it; half-relaxation remains the
    # safe fallback when the residual difference is degenerate or extrapolates
    # too far. The inner balance certificate is the caller's tolerance (1e-12
    # by default), and its residual noise can reach 5e-13 in the conditioned
    # map. Set the outer stop at 1e-12, above that noise floor, so a valid inner
    # solve can satisfy the fixed-point test instead of oscillating forever.
    applied: dict[str, float] = {str(row["complex"]): 0.0 for row in composition_rows}
    names = tuple(applied)
    previous_residual: tuple[float, ...] | None = None
    previous_desired: dict[str, float] | None = None
    state: _LiquidState | None = None
    for count in range(1, 257):
        state = _active_inner_once(
            parent_moles, temperature_K, lambda_value, base_datapack, redox_pack,
            fallback_counter=fallback_counter, exclude_fe_redox=exclude_fe_redox,
            y_init=y_init if state is None else state.y,
            tol=tol, max_iter=max_iter,
            composition_ln_k=applied,
        )
        desired = _composition_conditioned_effective_ln_k(
            state, temperature_K, lambda_value, base_datapack, redox_pack
        )
        relative_change = max(
            (abs(math.expm1(desired[name] - applied[name]))
             for name in desired),
            default=0.0,
        )
        if relative_change < 1.0e-12:
            return replace(state, composition_redox_iterations=count)
        residual = tuple(desired[name] - applied[name] for name in names)
        if previous_residual is None or previous_desired is None:
            applied = {
                name: 0.5 * (applied[name] + desired[name])
                for name in names
            }
        else:
            residual_delta = tuple(
                current - previous
                for current, previous in zip(residual, previous_residual)
            )
            denominator = math.fsum(value * value for value in residual_delta)
            alpha = (
                math.fsum(current * delta for current, delta in zip(residual, residual_delta))
                / denominator
                if denominator > 1.0e-24
                else math.inf
            )
            if math.isfinite(alpha) and abs(alpha) <= 10.0:
                applied = {
                    name: (1.0 - alpha) * desired[name]
                    + alpha * previous_desired[name]
                    for name in names
                }
            else:
                applied = {
                    name: 0.5 * (applied[name] + desired[name])
                    for name in names
                }
        previous_residual = residual
        previous_desired = desired
    raise RedoxNumericalError("composition-conditioned redox fixed point did not converge")


def _state_species(
    state: _LiquidState,
    base_datapack: Any,
    redox_pack: RedoxPack,
) -> tuple[dict[str, float], dict[str, float], float]:
    parent_names = _redox_parent_names(redox_pack)
    oxygen_parent = _parent_oxygen_counts(parent_names, redox_pack)

    total_species_moles = state.basis / state.D
    parent_amount = np.zeros(len(parent_names), dtype=np.float64)
    parent_amount[state.active_parent] = total_species_moles * np.exp(state.y)
    complex_fraction = np.zeros(len(state.complex_names), dtype=np.float64)
    complex_fraction[state.active_complex] = state.g
    complex_amount = total_species_moles * complex_fraction
    oxygen_moles = float(
        np.dot(parent_amount, oxygen_parent)
        + np.dot(complex_amount, state.complex_oxygen_counts)
    )
    parents = {
        name: float(value) for name, value in zip(parent_names, state.parent_moles)
    }
    species = {
        name: float(value)
        for name, value in zip(
            parent_names + state.complex_names,
            np.concatenate((parent_amount, complex_amount)),
        )
    }
    return parents, species, oxygen_moles


def _fixed_point_oxygen_capacity(
    state: _LiquidState,
    temperature_K: float,
    lambda_value: float,
    base_datapack: Any,
    redox_pack: RedoxPack,
    fallback_counter: list[int],
    tolerance: float,
) -> float:
    """Differentiate oxygen after resolving the composition-conditioned K."""
    step = 2.0e-5
    oxygen_at: list[float] = []
    for shifted_lambda in (lambda_value - step, lambda_value + step):
        shifted_state = _active_inner(
            state.parent_moles,
            temperature_K,
            shifted_lambda,
            base_datapack,
            redox_pack,
            fallback_counter=fallback_counter,
            y_init=state.y,
            tol=tolerance,
            max_iter=300,
        )
        oxygen_at.append(
            _state_species(shifted_state, base_datapack, redox_pack)[2]
        )
    # The outer fixed point recomputes the composition term from Fe2+/Fe3+
    # at each shifted lambda. Thus this central difference includes the total
    # implicit response, including d(composition)/d(lambda) through that split.
    # Oxygen is in mol and lambda is dimensionless, so this is mol O per
    # natural-log fO2. The 2e-5 step keeps truncation error below the solver
    # tolerance while avoiding cancellation at ordinary melt inventories.
    return (oxygen_at[1] - oxygen_at[0]) / (2.0 * step)


def _inferred_redox_oxidation_state(
    formula_atoms: Mapping[str, Any],
    element: str,
    parent_records: Mapping[str, Mapping[str, Any]],
    ferric_fe_units: float,
    ferrous_fe_units: float,
) -> int | None:
    count = float(formula_atoms[element])
    iron_atoms = float(formula_atoms.get("Fe", 0.0))
    other_charge: list[float] = []
    for other, raw_count in formula_atoms.items():
        if other == element:
            continue
        other_count = float(raw_count)
        if other == "O":
            other_charge.append(-2.0 * other_count)
        elif other == "Fe" and iron_atoms > 0.0:
            unassigned = max(0.0, iron_atoms - ferric_fe_units - ferrous_fe_units)
            fe_state = int(parent_records["Fe"]["parent_oxidation_state"])
            other_charge.append(
                3.0 * ferric_fe_units + 2.0 * ferrous_fe_units + fe_state * unassigned
            )
        elif other in parent_records:
            other_charge.append(
                int(parent_records[other]["parent_oxidation_state"]) * other_count
            )
    inferred = -math.fsum(other_charge) / count
    oxidation_state = round(inferred)
    known_states = set(map(int, parent_records[element]["known_oxidation_states"]))
    if (
        oxidation_state in known_states
        and math.isclose(inferred, oxidation_state, rel_tol=0.0, abs_tol=1e-10)
    ):
        return oxidation_state
    return None


def _element_moles_by_oxidation_state(
    species_moles: Mapping[str, float],
    base_datapack: Any,
    redox_pack: RedoxPack,
    metal_moles: float,
) -> Mapping[str, Mapping[int, float]]:
    """Count liquid atoms by registry valence and species-level Fe valence.

    Premise: MELT ``nu`` rows conserve parent formula units, while redox-pack
    species carry explicit Fe valence counts. Algebra: expand each melt
    complex through its parent ``nu`` column, then assign each parent element
    its registered parent state; override Fe with species metadata. Oxygen is
    -2 in these liquid oxides. Units are mol atoms by integer state. Sanity:
    Fe2SiO4 contributes two Fe(II), one Si(IV), and four O(-II) per formula.
    """
    parent_records = _parent_records(redox_pack)
    by_oxide = {
        str(parent["parent_oxide"]).removesuffix("(l)"): parent
        for parent in redox_pack.parents
    }
    thermo_species = redox_pack.content["thermo_species"]
    redox_complex_products = {
        str(row["complex"])
        for row in redox_pack.rows
        if row.get("role") == "complex"
    }
    base_complex_index = {
        str(name): index for index, name in enumerate(base_datapack.reactions)
    }
    totals: dict[str, dict[int, list[float]]] = {}

    def add(element: str, oxidation_state: int, amount: float) -> None:
        if amount > 0.0:
            totals.setdefault(element, {}).setdefault(oxidation_state, []).append(amount)

    for name, raw_amount in species_moles.items():
        amount = float(raw_amount)
        if amount <= 0.0:
            continue
        parent = by_oxide.get(name)
        species_record = thermo_species.get(name)
        if parent is not None:
            species_record = thermo_species.get(
                str(parent["parent_oxide"]), species_record
            )
        if species_record is not None:
            formula_atoms = species_record["formula_atoms"]
        elif name in base_complex_index:
            formula_atoms: dict[str, float] = {}
            complex_index = base_complex_index[name]
            for parent_index, parent_name in enumerate(base_datapack.parent_oxides):
                coefficient = float(base_datapack.nu[parent_index, complex_index])
                if coefficient <= 0.0:
                    continue
                parent_formula = by_oxide[str(parent_name)]["parent_formula_atoms"]
                for element, count in parent_formula.items():
                    formula_atoms[element] = formula_atoms.get(element, 0.0) + (
                        coefficient * float(count)
                    )
        elif parent is not None:
            formula_atoms = parent["parent_formula_atoms"]
        else:
            raise ValueError(f"liquid species {name!r} has no registered formula")

        ferric_units = float(
            species_record.get("ferric_fe_units", 0.0)
            if species_record is not None
            else 0.0
        )
        ferrous_units = float(
            species_record.get("ferrous_fe_units", 0.0)
            if species_record is not None
            else 0.0
        )
        for element, raw_count in formula_atoms.items():
            count = float(raw_count)
            if element == "O":
                add(element, -2, amount * count)
            elif element == "Fe" and species_record is not None and (
                "ferric_fe_units" in species_record
                or "ferrous_fe_units" in species_record
            ):
                add(element, 3, amount * ferric_units)
                add(element, 2, amount * ferrous_units)
                unassigned = max(0.0, count - ferric_units - ferrous_units)
                add(
                    element,
                    int(parent_records[element]["parent_oxidation_state"]),
                    amount * unassigned,
                )
            else:
                oxidation_state = int(
                    parent_records[element]["parent_oxidation_state"]
                )
                if species_record is not None and name in redox_complex_products:
                    inferred = _inferred_redox_oxidation_state(
                        formula_atoms,
                        element,
                        parent_records,
                        ferric_units,
                        ferrous_units,
                    )
                    if inferred is not None:
                        oxidation_state = inferred
                add(
                    element,
                    oxidation_state,
                    amount * count,
                )

    add("Fe", 0, float(metal_moles))
    return MappingProxyType(
        {
            element: MappingProxyType(
                {state: math.fsum(amounts) for state, amounts in states.items()}
            )
            for element, states in totals.items()
        }
    )


def _unmodelled_redox_couples(
    element_moles_by_oxidation_state: Mapping[str, Mapping[int, float]],
    redox_pack: RedoxPack,
) -> tuple[Mapping[str, Any], ...]:
    """Report present elements whose known melt valences lack pack support."""
    parents = _parent_records(redox_pack)
    modelled_states = {
        element: {int(parent["parent_oxidation_state"])}
        for element, parent in parents.items()
    }
    modelled_states.setdefault("Fe", set()).add(0)
    thermo_species = redox_pack.content["thermo_species"]
    for row in redox_pack.rows:
        if row.get("role") != "complex":
            continue
        product = thermo_species[str(row["complex"])]
        formula_atoms = product["formula_atoms"]
        ferric = float(product.get("ferric_fe_units", 0.0))
        ferrous = float(product.get("ferrous_fe_units", 0.0))
        iron_atoms = float(formula_atoms.get("Fe", 0.0))
        if ferric > 0.0:
            modelled_states["Fe"].add(3)
        if ferrous > 0.0:
            modelled_states["Fe"].add(2)

        for element in formula_atoms:
            if element == "O" or element not in parents or element == "Fe":
                continue
            oxidation_state = _inferred_redox_oxidation_state(
                formula_atoms, element, parents, ferric, ferrous
            )
            if oxidation_state is not None:
                modelled_states[element].add(oxidation_state)

    records: list[Mapping[str, Any]] = []
    for parent in redox_pack.parents:
        element = str(parent["element"])
        present = element_moles_by_oxidation_state.get(element)
        if not present or math.fsum(present.values()) <= 0.0:
            continue
        modelled = modelled_states[element]
        unmodelled = sorted(
            set(map(int, parent["known_oxidation_states"])) - modelled
        )
        if unmodelled:
            records.append(
                MappingProxyType(
                    {
                        "element": element,
                        "modelled_states": tuple(sorted(modelled)),
                        "unmodelled_states": tuple(unmodelled),
                    }
                )
            )
    return tuple(records)


def _unmodelled_redox_state_flags(
    records: Sequence[Mapping[str, Any]],
    temperature_K: float,
    lambda_value: float | None,
) -> tuple[str, ...]:
    elevated = temperature_K < 1773.15 or (
        lambda_value is not None and lambda_value >= math.log(1.0e-4)
    )
    flags: list[str] = []
    for record in records:
        element = str(record["element"])
        for state in record["unmodelled_states"]:
            oxidation_state = int(state)
            state_label = (
                f"{oxidation_state}+" if oxidation_state > 0 else str(oxidation_state)
            )
            flag = f"RED: {element}({state_label}) unmodelled"
            if lambda_value is not None:
                flag += f"; ln(fO2/bar)={lambda_value:.6g}"
            if elevated:
                flag += "; ELEVATED"
            flags.append(flag)
    return tuple(flags)


def _oxygen_residual(
    state: _LiquidState,
    species_moles: Mapping[str, float],
    redox_pack: RedoxPack,
    oxygen_inventory: float,
) -> float:
    parent_names = _redox_parent_names(redox_pack)
    oxygen_parent = _parent_oxygen_counts(parent_names, redox_pack)
    return math.fsum(
        [
            float(species_moles.get(name, 0.0)) * float(oxygen_parent[index])
            for index, name in enumerate(parent_names)
        ]
        + [
            float(species_moles.get(name, 0.0))
            * float(state.complex_oxygen_counts[index])
            for index, name in enumerate(state.complex_names)
        ]
        + [-oxygen_inventory]
    )


def _closed_oxygen_deficit_residual(
    state: _LiquidState,
    species_moles: Mapping[str, float],
    redox_pack: RedoxPack,
    target_deficit: float,
) -> float:
    parent_names = _redox_parent_names(redox_pack)
    oxygen_parent = _parent_oxygen_counts(parent_names, redox_pack)
    redox_rows = _redox_complex_rows(redox_pack)
    redox_nu = _redox_complex_stoichiometry(parent_names, redox_rows)
    thermo_species = redox_pack.content["thermo_species"]
    product_oxygen = np.asarray(
        [
            float(thermo_species[str(row["complex"])]["formula_atoms"].get("O", 0.0))
            for row in redox_rows
        ],
        dtype=np.float64,
    )
    oxygen_delta = product_oxygen - oxygen_parent @ redox_nu
    missing_oxygen = []
    for column, delta in enumerate(oxygen_delta):
        consumed = np.flatnonzero(redox_nu[:, column] > 0.0)
        if consumed.size == 0 or any(
            index not in state.active_parent for index in consumed
        ):
            continue
        row_name = str(redox_rows[column]["complex"])
        row_index = state.complex_names.index(row_name)
        local_row = np.flatnonzero(state.active_complex == row_index)
        amount = float(species_moles.get(row_name, 0.0))
        if delta > 0.0:
            other_usage: list[list[float]] = [
                [float(species_moles.get(parent_names[index], 0.0))]
                for index in state.active_parent
            ]
            for local_complex, full_complex in enumerate(state.active_complex):
                if local_row.size and full_complex == row_index:
                    continue
                complex_amount = float(
                    species_moles.get(state.complex_names[full_complex], 0.0)
                )
                for local_parent, parent_index in enumerate(state.active_parent):
                    coefficient = float(state.nu[local_parent, local_complex])
                    if coefficient > 0.0:
                        other_usage[local_parent].append(
                            coefficient * complex_amount
                        )
            available_extents = []
            for parent_index in consumed:
                local_parent = int(
                    np.flatnonzero(state.active_parent == parent_index)[0]
                )
                available_extents.append(
                    math.fsum(other_usage[local_parent])
                    / float(redox_nu[parent_index, column])
                )
            missing_oxygen.append(float(delta) * min(available_extents))
        elif delta < 0.0:
            missing_oxygen.append(-float(delta) * amount)
    # Premise: at parent balance, the unfilled extent of a positive-Delta row
    # is carried by other species consuming its parents; negative-Delta rows
    # are absent at the oxidised endpoint. Algebra: inventory-minus-O is the
    # missing Delta-O extent minus the upper-endpoint deficit. Units are mol O.
    # Sanity: FeO1.5 reduces to 0.5*FeO_equivalents - (1.5*Fe - O_inventory).
    return math.fsum((*missing_oxygen, -target_deficit))


def _response(
    state: _LiquidState,
    base_datapack: Any,
    redox_pack: RedoxPack,
) -> _Response:
    parent_names = _redox_parent_names(redox_pack)
    fe_index = parent_names.index("FeO")
    shift = state.complex_lambda_shift[state.active_complex]
    oxygen_delta = state.complex_oxygen_deltas[state.active_complex]
    M = state.nu - np.outer(state.x_target, state.S - 1.0)
    # Premise: the converged balances satisfy F(y, x, lnK) = 0. For a
    # parameter p, J dy/dp = -F_p; the row-scaled Jacobian is the one used by
    # Newton. On registered-parent activities each row's lambda shift is
    # Delta-O/2, so F_lambda=M@(g*shift). Units: y and lambda are dimensionless.
    # Sanity: FeO1.5 has Delta-O=+0.5 and shift +1/4; Fe3O4 has Delta-O=+1
    # because its FeO1.5 reactants contribute oxygen beyond three FeO parents.
    f_lambda = M @ (state.g * shift)
    try:
        y_lambda = np.linalg.solve(state.J, -f_lambda)
    except np.linalg.LinAlgError as exc:
        raise RedoxNumericalError("singular IMCC Jacobian in dO/dlambda") from exc
    dg_lambda = state.g * (state.nu.T @ y_lambda + shift)
    dD_lambda = float(np.dot(state.S - 1.0, dg_lambda))
    d_complex_lambda = state.basis / state.D * (
        dg_lambda - state.g * dD_lambda / state.D
    )
    capacity = math.fsum(
        float(delta) * float(amount_prime)
        for delta, amount_prime in zip(oxygen_delta, d_complex_lambda)
    )

    if not np.any(state.active_parent == fe_index):
        # The imposed-fO2 oxygen response remains defined without Fe, but the
        # metal and Fe-saturation derivatives do not.
        oxygen_mol = _state_species(state, base_datapack, redox_pack)[2]
        return _Response(
            oxygen_mol=oxygen_mol,
            oxygen_capacity=float(capacity),
            oxygen_derivative_m=0.0,
            lambda_sat_derivative_m=0.0,
            y_lambda=y_lambda,
            y_m=np.zeros_like(y_lambda),
        )

    active_fe = int(np.flatnonzero(state.active_parent == fe_index)[0])
    parent_prime = np.zeros(len(parent_names), dtype=np.float64)
    parent_prime[fe_index] = -1.0
    basis_prime = -1.0
    parent_x = state.parent_moles[state.active_parent] / state.basis
    # From x=n/B and dB/dm=-1, dx/dm=(dn/dm+x)/B. This retains the
    # composition response when Fe leaves the liquid for the ingot.
    x_prime = (parent_prime[state.active_parent] - parent_x * basis_prime) / state.basis
    try:
        y_m = np.linalg.solve(state.J, state.D * x_prime)
    except np.linalg.LinAlgError as exc:
        raise RedoxNumericalError("singular IMCC Jacobian in dO/dm") from exc
    dg_m = state.g * (state.nu.T @ y_m)
    dD_m = float(np.dot(state.S - 1.0, dg_m))
    d_complex_m = state.basis / state.D * (
        dg_m
        + state.g * (basis_prime / state.basis - dD_m / state.D)
    )
    oxygen_parent = _parent_oxygen_counts(parent_names, redox_pack)
    oxygen_derivative_m = -float(oxygen_parent[fe_index]) + math.fsum(
        float(delta) * float(amount_prime)
        for delta, amount_prime in zip(oxygen_delta, d_complex_m)
    )

    # Fe + 1/2 O2 = FeO has ln K = ln(a_FeO) - lambda/2 at a_Fe = 1.
    # Therefore lambda_sat = 2(ln(a_FeO) - ln K); lambda is dimensionless,
    # and the derivative below is per mole Fe removed from the liquid.
    lambda_fe_derivative_m = 2.0 * y_m[active_fe]
    denominator = 1.0 - 2.0 * y_lambda[active_fe]
    if abs(denominator) <= np.finfo(np.float64).eps:
        raise RedoxNumericalError("pure-Fe saturation derivative is singular")
    lambda_prime_sat = lambda_fe_derivative_m / denominator
    oxygen_derivative_m += capacity * lambda_prime_sat
    _parents, _species, oxygen_mol = _state_species(state, base_datapack, redox_pack)
    return _Response(
        oxygen_mol=oxygen_mol,
        oxygen_capacity=float(capacity),
        oxygen_derivative_m=float(oxygen_derivative_m),
        lambda_sat_derivative_m=float(lambda_prime_sat),
        y_lambda=y_lambda,
        y_m=y_m,
    )


def _ln_k_fe(redox_pack: RedoxPack, temperature_K: float) -> float:
    metal_rows = [
        row for row in redox_pack.rows
        if row.get("role") == "parent_reference" and row.get("complex") == "FeO(l)"
    ]
    if len(metal_rows) != 1:
        raise ImccMalformedDatapackError(
            "redox pack must contain exactly one FeO(l) parent reference row"
        )
    try:
        return ln_k_prime(
            redox_pack,
            metal_rows[0],
            temperature_K,
            allow_extrapolation=True,
        )
    except ValueError as exc:
        raise ImccTOutsideDatapackDomainError(
            f"temperature {temperature_K:g} K cannot be evaluated for the Fe "
            f"metal reference row because species G(T) evaluation failed: {exc}"
        ) from exc


@lru_cache(maxsize=1)
def _feo_liquid_reference_rows() -> Mapping[str, Mapping[str, float | str]]:
    """Load the two packaged FeO(l) Gibbs references used by basis checks."""
    rows: dict[str, Mapping[str, float | str]] = {}
    for basis_id, filename in (
        ("DG46-MASSON65", "condensate-default-v1.csv"),
        ("Fe-019", "condensate-feo-janaf-legacy.csv"),
    ):
        source = resources.files("openimcc.data.gas").joinpath(filename)
        with source.open("r", encoding="utf-8", newline="") as handle:
            for record in csv.DictReader(handle):
                if record.get("species_name") == "FeO(l)":
                    rows[basis_id] = MappingProxyType({
                        "species_name": "FeO(l)",
                        **{
                            key: float(record[key])
                            for key in (
                                "dH298_R", "dG_A", "dG_B", "dG_C", "dG_D", "dG_E"
                            )
                        },
                    })
                    break
    if set(rows) != {"DG46-MASSON65", "Fe-019"}:
        raise RedoxInputError(
            "packaged FeO(l) reference data is incomplete; cannot resolve redox basis"
        )
    return MappingProxyType(rows)


def _melt_feo_liquid_basis(
    melt_pack: ImccLoadedDatapack, artifact: str
) -> Mapping[str, str]:
    candidate = melt_pack._feo_liquid_candidate
    if candidate is _FEO_LIQUID_CANDIDATE_ABSENT:
        return MappingProxyType({
            "id": "Fe-019",
            "delta_g_j_mol": "0",
            "relative_to": "JANAF Fe-019",
        })
    if candidate is _NO_FEO_LIQUID_CANDIDATE:
        raise RedoxInputError(
            f"melt pack {artifact} has an unknown FeO(l) basis; "
            "its source declaration was not retained"
        )
    delta_g = (
        candidate.get("delta_g_j_mol")
        if isinstance(candidate, Mapping)
        else None
    )
    if (
        not isinstance(delta_g, str)
        or "".join(delta_g.split()) != "".join(_DG46_FEO_DELTA_G.split())
    ):
        raise RedoxInputError(
            f"melt pack {artifact} has an unknown FeO(l) basis; "
            "its feo_liquid_candidate delta_g_j_mol is missing or unrecognized"
        )
    return MappingProxyType({
        "id": "DG46-MASSON65",
        "delta_g_j_mol": delta_g,
        "relative_to": "JANAF Fe-019",
    })


def _redox_feo_liquid_basis(
    redox_pack: RedoxPack, artifact: str
) -> Mapping[str, str]:
    feo_rows = [
        row for row in redox_pack.rows
        if row.get("role") == "parent_reference" and row.get("complex") == "FeO(l)"
    ]
    if len(feo_rows) != 1:
        raise RedoxInputError(
            f"redox pack {artifact} has an unknown FeO(l) basis: "
            "it must contain exactly one FeO(l) parent_reference row"
        )
    from openimcc.gas import _lamor_gibbs

    try:
        reference_rows = _feo_liquid_reference_rows()
        matching: list[str] = []
        for basis_id, reference_row in reference_rows.items():
            agrees = True
            for temperature in _FEO_BASIS_CHECK_TEMPERATURES_K:
                redox_gibbs = species_gibbs_j_mol(
                    redox_pack, "FeO(l)", temperature, allow_extrapolation=True
                )
                reference_gibbs = _lamor_gibbs(temperature, reference_row)
                # Both functions return J/mol. Compare at three points; 1 J/mol
                # is above evaluation roundoff and far below the standard-state
                # separation (over 1 kJ/mol throughout this check interval).
                if abs(redox_gibbs - reference_gibbs) > _FEO_BASIS_TOLERANCE_J_MOL:
                    agrees = False
                    break
            if agrees:
                matching.append(basis_id)
    except (OSError, TypeError, ValueError, KeyError, ArithmeticError) as exc:
        raise RedoxInputError(
            f"redox pack {artifact} has an unknown FeO(l) basis; "
            f"its standard Gibbs energy could not be checked: {type(exc).__name__}"
        ) from exc
    if len(matching) != 1:
        raise RedoxInputError(
            f"redox pack {artifact} has an unknown FeO(l) basis; its FeO(l) "
            "Gibbs values do not uniquely match the packaged DG46-MASSON65 "
            "or JANAF Fe-019 references"
        )
    basis_id = matching[0]
    return MappingProxyType({
        "id": basis_id,
        "delta_g_j_mol": _DG46_FEO_DELTA_G if basis_id == "DG46-MASSON65" else "0",
        "relative_to": "JANAF Fe-019",
    })


def _resolve_feo_liquid_basis(
    melt_pack: ImccLoadedDatapack,
    melt_artifact: str,
    redox_pack: RedoxPack,
    redox_artifact: str,
) -> Mapping[str, str]:
    melt_basis = _melt_feo_liquid_basis(melt_pack, melt_artifact)
    redox_basis = _redox_feo_liquid_basis(redox_pack, redox_artifact)
    if melt_basis["id"] != redox_basis["id"]:
        raise RedoxInputError(
            f"melt pack {melt_artifact} uses FeO(l) basis {melt_basis['id']}, "
            f"but redox pack {redox_artifact} uses FeO(l) basis "
            f"{redox_basis['id']}"
        )
    return redox_basis


def _saturation_state(
    parent_moles: np.ndarray,
    temperature_K: float,
    base_datapack: Any,
    redox_pack: RedoxPack,
    ln_k_fe: float,
    *,
    fallback_counter: list[int],
    initial_lambda: float | None,
    y_init: np.ndarray | None,
    tol: float,
    max_iter: int,
) -> tuple[float, _LiquidState]:
    fe_index = _redox_parent_names(redox_pack).index("FeO")
    active_parent = parent_moles > 0.0
    active_parent_indices = np.flatnonzero(active_parent)
    parent_total = float(np.sum(parent_moles))
    reduced_seed = np.log(parent_moles[active_parent] / parent_total)
    try:
        # The full-state Fe activity includes ferric Fe; reset that coordinate
        # to its reduced-state ideal fraction while keeping the other warm starts.
        if y_init is not None and y_init.shape == reduced_seed.shape:
            reduced_seed = y_init.copy()
        reduced_fe_seed = int(
            np.flatnonzero(active_parent_indices == fe_index)[0]
        )
        reduced_seed[reduced_fe_seed] = math.log(
            float(parent_moles[fe_index]) / parent_total
        )
        reduced = _active_inner(
            parent_moles,
            temperature_K,
            0.0,
            base_datapack,
            redox_pack,
            fallback_counter=fallback_counter,
            exclude_fe_redox=True,
            y_init=reduced_seed,
            tol=tol,
            max_iter=max_iter,
        )
        reduced_fe = int(np.flatnonzero(reduced.active_parent == fe_index)[0])
    except (IndexError, ValueError) as exc:
        raise RedoxNumericalError(
            "ferric-free Fe saturation solve failed"
        ) from exc
    lambda_reduced = 2.0 * (float(reduced.y[reduced_fe]) - ln_k_fe)
    lower = lambda_reduced
    lower_state = _active_inner(
        parent_moles,
        temperature_K,
        lower,
        base_datapack,
        redox_pack,
        fallback_counter=fallback_counter,
        y_init=reduced.y,
        tol=tol,
        max_iter=max_iter,
    )
    lower_fe = int(np.flatnonzero(lower_state.active_parent == fe_index)[0])
    lower_s = lower - 2.0 * (float(lower_state.y[lower_fe]) - ln_k_fe)
    step = 1.0
    for _ in range(64):
        if lower_s < 0.0:
            break
        lower -= step
        step *= 2.0
        lower_state = _active_inner(
            parent_moles,
            temperature_K,
            lower,
            base_datapack,
            redox_pack,
            fallback_counter=fallback_counter,
            y_init=lower_state.y,
            tol=tol,
            max_iter=max_iter,
        )
        lower_fe = int(np.flatnonzero(lower_state.active_parent == fe_index)[0])
        lower_s = lower - 2.0 * (float(lower_state.y[lower_fe]) - ln_k_fe)
    if lower_s >= 0.0:
        raise RedoxNumericalError("could not bracket the reduced Fe saturation limit")

    # Since a_FeO <= 1, lambda <= -2 ln K for pure Fe + 1/2 O2 = FeO.
    upper = -2.0 * ln_k_fe
    upper_state = _active_inner(
        parent_moles,
        temperature_K,
        upper,
        base_datapack,
        redox_pack,
        fallback_counter=fallback_counter,
        y_init=lower_state.y,
        tol=tol,
        max_iter=max_iter,
    )
    upper_fe = int(np.flatnonzero(upper_state.active_parent == fe_index)[0])
    upper_s = upper - 2.0 * (float(upper_state.y[upper_fe]) - ln_k_fe)
    if upper_s < 0.0:
        raise RedoxNumericalError("FeO activity violated its thermodynamic upper bound")

    lam = (
        min(max(initial_lambda, lower), upper)
        if initial_lambda is not None
        else (lower + upper) / 2.0
    )
    state_seed = y_init if y_init is not None else lower_state.y
    for _ in range(80):
        state = _active_inner(
            parent_moles,
            temperature_K,
            lam,
            base_datapack,
            redox_pack,
            fallback_counter=fallback_counter,
            y_init=state_seed,
            tol=tol,
            max_iter=max_iter,
        )
        fe_local = int(np.flatnonzero(state.active_parent == fe_index)[0])
        saturation_residual = lam - 2.0 * (float(state.y[fe_local]) - ln_k_fe)
        if abs(saturation_residual) <= max(1.0e-12, tol):
            return lam, state
        if saturation_residual < 0.0:
            lower = lam
        else:
            upper = lam
        response = _response(state, base_datapack, redox_pack)
        saturation_derivative = 1.0 - 2.0 * response.y_lambda[fe_local]
        candidate = lam - saturation_residual / saturation_derivative
        if not lower < candidate < upper:
            candidate = (lower + upper) / 2.0
        state_seed = state.y
        lam = candidate
        if upper - lower <= max(1.0e-12, tol):
            final_lam = (lower + upper) / 2.0
            final_state = _active_inner(
                parent_moles,
                temperature_K,
                final_lam,
                base_datapack,
                redox_pack,
                fallback_counter=fallback_counter,
                y_init=state_seed,
                tol=tol,
                max_iter=max_iter,
            )
            return final_lam, final_state
    raise RedoxNumericalError("pure-Fe saturation solve did not converge")


def _last_resort_ideal_parents(
    base_datapack: Any,
    state: _LiquidState,
    redox_pack: RedoxPack,
) -> tuple[str, ...]:
    base_parents = set(base_datapack.parent_oxides)
    sourced_parents = {
        str(row["complex"]).removesuffix("(l)")
        for row in redox_pack.rows
        if row.get("role") == "parent_reference"
    }
    return tuple(
        str(parent["element"])
        for index, parent in enumerate(redox_pack.parents)
        if index in state.active_parent
        and str(parent["parent_oxide"]).removesuffix("(l)") not in base_parents
        and str(parent["parent_oxide"]).removesuffix("(l)") not in sourced_parents
    )


def _make_flags(
    temperature_K: float,
    base_datapack: Any,
    state: _LiquidState,
    redox_pack: RedoxPack,
    capacity: float,
    capacity_tolerance: float,
    active_redox_rows: Sequence[Mapping[str, Any]],
    element_moles_by_oxidation_state: Mapping[str, Mapping[int, float]],
) -> tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...], tuple[str, ...]]:
    flags: list[str] = ["liquid_only_model"]
    violated_axes: list[str] = []
    dependency_axes: list[str] = []
    for index in state.active_complex:
        if index >= len(base_datapack.domains):
            continue
        low, high = base_datapack.domains[index]
        if temperature_K < low or temperature_K > high:
            violated_axes.append("temperature_K")
            flags.append(
                f"temperature extrapolation for {base_datapack.reactions[index]}"
            )
    unassociated = _last_resort_ideal_parents(
        base_datapack, state, redox_pack
    )
    if unassociated:
        dependency_axes.append("redox_association")
        flags.append(
            "RED: unassociated liquid parents without published IMCC rows "
            "(last_resort_ideal_parents): "
            + ", ".join(unassociated)
        )
    # Only rows that took part in the solve report their provenance range
    # flags; an inactive row (its parent absent) says nothing about this melt.
    for row in active_redox_rows:
        row_name = str(row["complex"])
        if row_name == "Zn2SiO4(l)":
            violated_axes.append("ZnO_activity_calibration")
        for flag in row["range_flags"]:
            flags.append(f"{row_name}: {flag}")
    conditioned_rows = [
        row for row in active_redox_rows
        if row.get("composition_coefficients") is not None
        or row.get("composition_term") is not None
    ]
    optical_basicity_rows = [
        row for row in conditioned_rows
        if (row.get("composition_term") or {}).get("kind") == "optical_basicity"
    ]
    if conditioned_rows:
        supported = {"Si", "Mg", "Fe", "Ca", "Al", "Ti", "Na", "K", "Cr"}
        cation_totals = {
            element: math.fsum(
                amount for state, amount in states.items()
                if element != "Fe" or state in {2, 3}
            )
            for element, states in element_moles_by_oxidation_state.items()
            if element != "O"
        }
        total_cations = math.fsum(cation_totals.values())
        if optical_basicity_rows and cation_totals.get("Cr", 0.0) > 0.0:
            dependency_axes.append("redox_composition_model")
            flags.append(
                "RED: Cr-bearing melt is outside the candidate optical-basicity "
                "basis (Cr2O3 coefficient is not sourced)"
            )
        outside = [
            element for element, amount in cation_totals.items()
            if element not in supported and amount > 0.0
        ] if total_cations > 0.0 else []
        if outside:
            violated_axes.append("major_cation_composition")
            has_cr_row = any(_linear_composition_coefficients(row) is not None for row in conditioned_rows)
            label = (
                "Cr composition outside demonstrated CMAS/basaltic range; "
                if has_cr_row
                else "composition outside demonstrated candidate range; "
            )
            flags.append(
                "RED: " + label + "unsupported major cations="
                + ",".join(sorted(outside))
            )
    for row in optical_basicity_rows:
        term = row["composition_term"]
        lambda_value = _berry_optical_basicity(element_moles_by_oxidation_state)
        low_lambda, high_lambda = map(float, term["lambda_range"])
        if not low_lambda <= lambda_value <= high_lambda:
            violated_axes.append("major_cation_composition")
            flags.append(
                "RED: optical_basicity_outside_calibrated_range "
                f"row={row['complex']} lambda={lambda_value:.6g} "
                f"range=[{low_lambda:g},{high_lambda:g}]"
            )
    ti_rows = [row for row in active_redox_rows
               if row.get("complex") == "TiO1.5(l)-effective"]
    if ti_rows:
        lambda_value = _berry_optical_basicity(element_moles_by_oxidation_state)
        low_lambda, high_lambda = map(
            float, ti_rows[0]["composition_term"]["lambda_range"]
        )
        if not low_lambda <= lambda_value <= high_lambda:
            violated_axes.append("major_cation_composition")
            flags.append(
                "RED: Ti candidate outside Berry anchor Lambda "
                f"[{low_lambda:g},{high_lambda:g}]; "
                "Tranell held-out titrations (73 points) under-predict by a median "
                "0.5246 dex (maximum absolute residual 1.3300 dex) at "
                "7-52 wt% TiO2."
            )
        ti_parent = next((i for i, parent in enumerate(redox_pack.parents)
                          if parent["element"] == "Ti"), None)
        if ti_parent is not None:
            parent_mass = [math.fsum(
                float(count) * MOLAR_MASS_G_MOL[element]
                for element, count in parent["parent_formula_atoms"].items()
            ) for parent in redox_pack.parents]
            total_mass = math.fsum(
                float(state.parent_moles[i]) * parent_mass[i]
                for i in range(len(redox_pack.parents))
            )
            ti_wt = (float(state.parent_moles[ti_parent]) *
                     parent_mass[ti_parent] /
                     total_mass * 100.0) if total_mass else 0.0
            if ti_wt > 1.03:
                violated_axes.append("major_cation_composition")
                flags.append(
                    "RED: TiO2 exceeds Berry anchor content (~1.03 wt%); "
                    "Tranell held-out titrations (73 points) under-predict by a median 0.5246 dex "
                    "(maximum absolute residual 1.3300 dex) "
                    "at 7-52 wt% TiO2."
                )
        if not 1673.0 <= temperature_K <= 1674.0:
            violated_axes.append("temperature_K")
            flags.append(
                "RED: Ti candidate temperature outside Berry calibration band "
                "1673-1674 K; Tranell held-out titrations (73 points) under-predict by "
                "a median 0.5246 dex (maximum absolute residual 1.3300 dex) at 7-52 wt% TiO2."
            )
    extrapolated_redox_rows: list[str] = []
    for row in active_redox_rows:
        row_name = str(row["complex"])
        low, high = map(float, row["T_domain_K"])
        if temperature_K < low or temperature_K > high:
            violated_axes.append("temperature_K")
            extrapolated_redox_rows.append(row_name)
            flags.append(
                "RED: redox_row_temperature_extrapolation "
                f"row={row_name} temperature_K={temperature_K:.17g}"
            )
    if capacity <= capacity_tolerance:
        dependency_axes.append("oxygen_buffering")
        flags.append("redox_poorly_buffered")
    return (
        tuple(dict.fromkeys(flags)),
        tuple(extrapolated_redox_rows),
        tuple(dict.fromkeys(violated_axes)),
        tuple(dict.fromkeys(dependency_axes)),
    )


def _assemble_result(
    *,
    mode: Literal["closed", "imposed"],
    temperature_K: float,
    lambda_value: float,
    lambda_sat: float,
    state: _LiquidState,
    metal_moles: float,
    oxygen_inventory: float | None,
    base_datapack: Any,
    loaded_datapack: ImccLoadedDatapack,
    redox_pack: RedoxPack,
    oxygen_parent_counts: np.ndarray,
    tolerance: float,
    fallback_counter: list[int],
    feo_liquid_basis: Mapping[str, str],
    pack_standard_notices: tuple[PackStandardNotice, ...] = (),
) -> RedoxResult:
    parent_values, species_values, oxygen_mol = _state_species(
        state, base_datapack, redox_pack
    )
    element_moles_by_oxidation_state = _element_moles_by_oxidation_state(
        species_values, base_datapack, redox_pack, metal_moles
    )
    fe_valence_moles = element_moles_by_oxidation_state.get("Fe", {})
    ferric_fe_mol = float(fe_valence_moles.get(3, 0.0))
    ferrous_fe_mol = float(fe_valence_moles.get(2, 0.0))
    cr_valence_moles = element_moles_by_oxidation_state.get("Cr", {})
    chromous_cr_mol = float(cr_valence_moles.get(2, 0.0))
    chromic_cr_mol = float(cr_valence_moles.get(3, 0.0))
    ti_valence_moles = element_moles_by_oxidation_state.get("Ti", {})
    titanous_ti_mol = float(ti_valence_moles.get(3, 0.0))
    titanic_ti_mol = float(ti_valence_moles.get(4, 0.0))
    unmodelled_redox_couples = _unmodelled_redox_couples(
        element_moles_by_oxidation_state, redox_pack
    )
    response = _response(state, base_datapack, redox_pack)
    oxygen_capacity = response.oxygen_capacity
    if state.composition_redox_iterations > 0:
        oxygen_capacity = _fixed_point_oxygen_capacity(
            state,
            temperature_K,
            lambda_value,
            base_datapack,
            redox_pack,
            fallback_counter,
            tolerance,
        )
    if metal_moles > 0.0:
        # Along the buffered branch, m is the independent coordinate: C is
        # (dO/dm)/(d(lambda_sat)/dm). A zero lambda slope is an invariant
        # segment, so oxygen changes at fixed lambda and its capacity is +inf.
        slope = response.lambda_sat_derivative_m
        if abs(slope) <= np.finfo(np.float64).eps:
            oxygen_capacity = (
                math.inf
                if abs(response.oxygen_derivative_m) > np.finfo(np.float64).eps
                else 0.0
            )
        else:
            oxygen_capacity = response.oxygen_derivative_m / slope
    parent_names = _redox_parent_names(redox_pack)
    fe_index = parent_names.index("FeO")
    last_resort_ideal_parents = _last_resort_ideal_parents(
        base_datapack, state, redox_pack
    )
    non_fe_oxygen = math.fsum(
        float(state.parent_moles[index]) * float(oxygen_parent_counts[index])
        for index in range(len(parent_names))
        if index != fe_index
    )
    baseline_oxygen = math.fsum(
        (
            non_fe_oxygen,
            (float(state.parent_moles[fe_index]) + metal_moles)
            * float(oxygen_parent_counts[fe_index]),
        )
    )
    residual = None
    if oxygen_inventory is not None:
        species_oxygen_terms = [
            float(species_values[name]) * float(oxygen_parent_counts[index])
            for index, name in enumerate(parent_names)
        ]
        species_oxygen_terms.extend(
            float(species_values[name]) * float(state.complex_oxygen_counts[index])
            for index, name in enumerate(state.complex_names)
        )
        residual = math.fsum((*species_oxygen_terms, -oxygen_inventory))
    oxygen_scale = oxygen_mol if oxygen_inventory is None else oxygen_inventory
    active_parent_names = {parent_names[index] for index in state.active_parent}
    active_redox_rows = []
    for row in redox_pack.rows:
        if row.get("role") == "parent_reference":
            product = str(row["complex"]).removesuffix("(l)")
            is_active = product in active_parent_names
        else:
            is_active = all(
                float(amount) <= 0.0
                or str(parent).removesuffix("(l)") in active_parent_names
                for parent, amount in row.get("nu", {}).items()
            )
        if is_active:
            active_redox_rows.append(row)
    flags, extrapolated_redox_rows, violated_axes, dependency_axes = _make_flags(
        temperature_K,
        base_datapack,
        state,
        redox_pack,
        oxygen_capacity,
        tolerance * max(abs(oxygen_scale), 1.0),
        active_redox_rows,
        element_moles_by_oxidation_state,
    )
    if unmodelled_redox_couples:
        flags = (*flags, "RED: unmodelled_redox_couples")
    if base_datapack.mqm_candidate is not None:
        flags = (
            *flags,
            "mqm-candidate: " + base_datapack.mqm_candidate.source_citation,
        )
    if last_resort_ideal_parents:
        dependency_axes = tuple(dict.fromkeys(
            (*dependency_axes, "redox_association")
        ))
    active_log_activity = {
        parent_names[index]: float(value)
        for index, value in zip(state.active_parent, state.y)
    }
    # These are declared evidence windows, not a method-imposed solve limit.
    active_lows = [
        float(base_datapack.domains[index][0])
        for index in state.active_complex
        if index < len(base_datapack.domains)
    ]
    active_highs = [
        float(base_datapack.domains[index][1])
        for index in state.active_complex
        if index < len(base_datapack.domains)
    ]
    active_lows.extend(float(row["T_domain_K"][0]) for row in active_redox_rows)
    active_highs.extend(float(row["T_domain_K"][1]) for row in active_redox_rows)
    band_intersection = (
        max(active_lows, default=temperature_K),
        min(active_highs, default=temperature_K),
    )
    active_fraction_by_index = {
        int(complex_index): float(state.g[position])
        for position, complex_index in enumerate(state.active_complex)
        if complex_index < len(base_datapack.reactions)
    }
    base_complex_mole_fractions = tuple(
        active_fraction_by_index.get(index, 0.0)
        for index in range(len(base_datapack.reactions))
    )
    parent_activities = {
        parent_names[index]: float(math.exp(value))
        for index, value in zip(state.active_parent, state.y)
    }
    mqm_candidate = base_datapack.mqm_candidate
    if (
        _mqm_candidate_v3_or_later_pair_model_active(
            mqm_candidate, active_parent_names
        )
    ):
        parent_free_moles = np.zeros(len(parent_names), dtype=float)
        parent_free_moles[state.active_parent] = np.exp(state.y)
        pool_moles, mapping = _mqm_candidate_pool_moles_from_parents(
            parent_free_moles, parent_names, mqm_candidate
        )
        _g, pool_mu, _hessian, _equivalent, _enthalpy = (
            _mqm_multicomponent_pool_state(
                pool_moles, temperature_K, mqm_candidate, with_hessian=False
            )
        )
        _basis_gibbs, basis_mu, _basis_hessian = (
            _mqm_candidate_component_basis_correction(
                pool_moles, mqm_candidate, temperature_K
            )
        )
        for parent_index, activity_factor in (
            _mqm_candidate_parent_activity_factors(
                pool_mu, basis_mu, mapping, temperature_K
            )
        ):
            if parent_free_moles[parent_index] <= 0.0:
                continue
            parent_activities[parent_names[parent_index]] *= activity_factor
    elif mqm_candidate is not None and {"MgO", "SiO2"} <= active_parent_names:
        mg_index = int(np.flatnonzero(state.active_parent == parent_names.index("MgO"))[0])
        si_index = int(np.flatnonzero(state.active_parent == parent_names.index("SiO2"))[0])
        _g, mu_mgo, mu_sio2, _gpp, _pool_y = _mqm_free_pool_state(
            math.exp(float(state.y[mg_index])),
            math.exp(float(state.y[si_index])),
            temperature_K,
        )
        parent_activities["MgO"] *= math.exp(
            mu_mgo / (_R_J_MOL_K * temperature_K)
        )
        parent_activities["SiO2"] *= math.exp(
            mu_sio2 / (_R_J_MOL_K * temperature_K)
        )

    result = RedoxResult(
        temperature_K=temperature_K,
        mode=mode,
        lambda_ln_f_o2=float(lambda_value),
        lambda_sat=float(lambda_sat),
        parent_moles=MappingProxyType(parent_values),
        parent_activity=MappingProxyType(parent_activities),
        species_moles=MappingProxyType(species_values),
        element_moles_by_oxidation_state=element_moles_by_oxidation_state,
        ferric_fe_mol=ferric_fe_mol,
        ferrous_fe_mol=ferrous_fe_mol,
        chromous_cr_mol=chromous_cr_mol,
        chromic_cr_mol=chromic_cr_mol,
        cr_oxygen_capacity_mol=0.5 * chromous_cr_mol,
        titanous_ti_mol=titanous_ti_mol,
        titanic_ti_mol=titanic_ti_mol,
        ti_oxygen_capacity_mol=0.5 * titanous_ti_mol,
        composition_redox_iterations=state.composition_redox_iterations,
        unmodelled_redox_couples=unmodelled_redox_couples,
        redox_pack_digest=redox_pack.canonical_digest,
        melt_pack_binding_digest=getattr(base_datapack, "binding_digest", None),
        feo_liquid_basis=feo_liquid_basis,
        oxygen_inventory_mol=oxygen_inventory,
        oxygen_mol=float(oxygen_mol),
        oxygen_residual_mol=None if residual is None else float(residual),
        oxygen_uptake_mol=float(oxygen_mol - baseline_oxygen),
        oxygen_capacity_mol_per_ln_f_o2=float(oxygen_capacity),
        metal_moles=float(metal_moles),
        metal_buffered=metal_moles > 0.0,
        endpoint_status="point",
        flags=flags,
        last_resort_ideal_parents=last_resort_ideal_parents,
        extrapolated_redox_rows=extrapolated_redox_rows,
        violated_axes=violated_axes,
        dependency_axes=dependency_axes,
        active_row_band_intersection_K=band_intersection,
        solver_path=state.solver_path,
        fallback_fired=fallback_counter[0] > 0,
        warm_start=tuple(active_log_activity.values()),
        pack_row_participation=_pack_row_participation(
            base_datapack,
            parent_values,
            base_complex_mole_fractions,
            loaded_datapack._inactive_row_details,
        ),
        _pack_standard_notices=pack_standard_notices,
    )
    return result


def _evaluate_redox_with_packs(
    inventory: Mapping[str, float],
    T_K: float,
    mode: Literal["closed", "imposed"],
    lambda_imposed: float | None = None,
    warm_start: Sequence[float] | None = None,
    *,
    tol: float = 1.0e-12,
    max_iter: int = 100,
    melt_pack: ImccLoadedDatapack | None = None,
    redox_pack_path: str | Path | None = None,
    loaded_redox_pack: RedoxPack | None = None,
    melt_pack_path: str | Path | None = None,
    strict_pack_standards: bool = False,
    standards_profile: str | Profile | None = None,
) -> tuple[RedoxResult, _LiquidState]:
    """Solve an imposed- or closed-oxygen Fe liquid equilibrium.

    ``inventory`` contains elemental moles, with oxygen counted as mol O
    atoms. Closed mode fixes all of them. Imposed mode fixes the non-oxygen
    element totals and ``lambda_imposed``, then predicts oxygen and metal.
    Input oxygen is ignored except on a genuinely invariant buffered segment,
    where it selects the metal extent. Elsewhere metal extent satisfies Fe
    saturation at the imposed lambda.
    A Fe-free closed inventory without an active oxygen-changing couple raises
    ``RedoxNoLiveCoupleError`` because its oxygen fugacity is not identifiable.
    ``lambda_imposed`` is ``ln(fO2 / 1 bar)``. Pressure is not an independent
    input once oxygen fugacity has been supplied through lambda.
    ``tol`` is a positive, dimensionless relative tolerance for each active
    parent balance in the liquid solve. The warm solver checks
    ``||f / X||_inf`` and certifies each parent with ``f_i / (D*X_i)``. Closed
    mode also scales its oxygen-extent tolerance by ``tol`` and the distance
    to the nearest feasible oxygen endpoint. Imposed-mode lambda endpoint and
    saturation checks scale with ``tol`` and retain an ULP allowance at the
    compared endpoints.
    ``redox_pack_path`` selects a validated alternative redox component; when
    omitted, the packaged default is used. Relative paths resolve from the
    process working directory. ``melt_pack`` selects an already-loaded melt
    datapack, while ``melt_pack_path`` selects one by path; when both are
    omitted, the packaged default is used. The selected melt-pack binding
    digest is returned on ``RedoxResult``.
    """
    if any(
        not is_declared_real_scalar(value, allow_numeric_str=True)
        for value in (T_K, tol, max_iter)
    ):
        raise RedoxInputError(
            "temperature, tolerance, and iteration limit must be numeric and not boolean"
        )
    try:
        temperature = float(T_K)
        tolerance = float(tol)
        iterations = int(max_iter)
    except (TypeError, ValueError, OverflowError) as exc:
        raise RedoxInputError("temperature, tolerance, and iteration limit must be numeric") from exc
    if not math.isfinite(temperature) or temperature <= 0.0:
        raise RedoxInputError("temperature must be finite and positive Kelvin")
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise RedoxInputError("tol must be positive and finite")
    if iterations <= 0:
        raise RedoxInputError("max_iter must be positive")
    if mode not in {"closed", "imposed"}:
        raise RedoxInputError("mode must be 'closed' or 'imposed'")
    if mode == "imposed":
        if lambda_imposed is None:
            raise RedoxInputError("imposed mode requires lambda_imposed")
        if not is_declared_real_scalar(lambda_imposed, allow_numeric_str=True):
            raise RedoxInputError("lambda_imposed must be finite and not boolean")
        try:
            lambda_value = float(lambda_imposed)
        except (TypeError, ValueError, OverflowError) as exc:
            raise RedoxInputError("lambda_imposed must be finite") from exc
        if not math.isfinite(lambda_value):
            raise RedoxInputError("lambda_imposed must be finite")
    elif lambda_imposed is not None:
        raise RedoxInputError("closed mode determines lambda and rejects lambda_imposed")

    if melt_pack is not None and melt_pack_path is not None:
        raise RedoxInputError("melt_pack and melt_pack_path are mutually exclusive")
    if melt_pack is not None:
        loaded = melt_pack
    elif melt_pack_path is None:
        loaded = _load_default_datapack()
    else:
        try:
            loaded = load_datapack(melt_pack_path)
        except OSError as exc:
            raise _unreadable_pack(
                Path(melt_pack_path), exc, description="melt datapack"
            ) from exc
    if any(term.active for term in loaded.excess_gibbs_terms):
        raise RedoxExcessGibbsUnsupportedError(
            "redox evaluation does not support melt packs with active "
            "excess-Gibbs terms"
        )
    base_datapack = loaded.kernel_datapack
    if base_datapack.binding_digest is None:
        raise ImccUnprovenDatapackError(
            "raw ImccDatapack has no proven identity; load a frozen JSON pack "
            "with load_datapack() or apply explicit non-published provenance "
            "with label_research_datapack()"
        )
    if loaded_redox_pack is not None:
        redox_pack = loaded_redox_pack
    elif redox_pack_path is None:
        redox_pack = _load_default_redox_pack()
    else:
        try:
            redox_pack = load_redox_pack(redox_pack_path)
        except OSError as exc:
            raise _unreadable_pack(
                Path(redox_pack_path), exc, description="redox datapack"
            ) from exc
    melt_artifact = (
        Path(melt_pack_path).name
        if melt_pack_path is not None
        else loaded.version
        if melt_pack is not None
        else _DEFAULT_DATAPACK_PATH.name
    )
    profile_redox_path = getattr(standards_profile, "redox_pack_path", None)
    redox_artifact = (
        Path(redox_pack_path).name
        if redox_pack_path is not None
        else Path(profile_redox_path).name
        if profile_redox_path is not None
        else redox_pack.version
        if loaded_redox_pack is not None
        else _DEFAULT_REDOX_PACK_PATH.name
    )
    feo_liquid_basis = _resolve_feo_liquid_basis(
        loaded, melt_artifact, redox_pack, redox_artifact
    )
    standard_records = _cached_check_pack_standards(
        loaded,
        standards_profile,
        redox_pack=redox_pack,
    )
    _raise_for_strict_pack_standards(standard_records, strict_pack_standards)
    standard_notices = _pack_standard_notices(standard_records)
    parent_names = _redox_parent_names(redox_pack)
    fe_index = parent_names.index("FeO")
    oxygen_parent_counts = _parent_oxygen_counts(parent_names, redox_pack)
    parent_moles, oxygen_inventory = _inventory_parent_moles(
        inventory,
        parent_names,
        redox_pack,
        require_oxygen=mode == "closed",
    )
    _require_mqm_candidate_scope(
        parent_names, parent_moles, base_datapack.mqm_candidate
    )
    if warm_start is None:
        y_seed = None
    else:
        try:
            y_seed = np.asarray(warm_start, dtype=np.float64)
        except (TypeError, ValueError, OverflowError) as exc:
            raise RedoxInputError("warm_start must contain finite numeric log activities") from exc
        if y_seed.ndim != 1:
            raise RedoxInputError("warm_start must be a one-dimensional log-activity vector")
        if not np.all(np.isfinite(y_seed)):
            raise RedoxInputError("warm_start must contain finite numeric log activities")
        if y_seed.shape != (int(np.count_nonzero(parent_moles)),):
            raise RedoxInputError(
                "warm_start length must match the positive parent set"
            )
    fallback_counter = [0]
    total_fe = float(parent_moles[fe_index])
    if total_fe == 0.0:
        oxygen_redox_elements = _active_oxygen_changing_elements(
            parent_moles, redox_pack
        )
        if oxygen_redox_elements and mode != "imposed":
            names = ", ".join(oxygen_redox_elements)
            raise RedoxInputError(
                f"Fe-free inventory with an oxygen-changing redox reaction "
                f"for {names} requires an imposed oxygen fugacity"
            )
        solve_lambda = lambda_value if mode == "imposed" else 0.0
        if mode == "closed":
            stoichiometric_oxygen = math.fsum(
                float(amount) * float(oxygen_count)
                for amount, oxygen_count in zip(
                    parent_moles, oxygen_parent_counts
                )
            )
            oxygen_residual = stoichiometric_oxygen - float(oxygen_inventory)
            if abs(oxygen_residual) > tolerance * max(
                abs(stoichiometric_oxygen), 1.0
            ):
                raise RedoxEndpointError(
                    "closed oxygen inventory does not match parent-oxide "
                    "stoichiometry without an oxygen-changing redox reaction",
                    endpoint="closed_oxygen_mismatch_without_redox_couple",
                    flags=("closed_oxygen_mismatch_without_redox_couple",),
                    oxygen_residual_mol=oxygen_residual,
                )
            if not oxygen_redox_elements:
                raise RedoxNoLiveCoupleError(
                    "closed Fe-free inventory cannot determine oxygen fugacity "
                    "without an active oxygen-changing redox couple"
                )
        state = _active_inner(
            parent_moles,
            temperature,
            solve_lambda,
            base_datapack,
            redox_pack,
            fallback_counter=fallback_counter,
            y_init=y_seed,
            tol=tolerance,
            max_iter=iterations,
        )
        result = _assemble_result(
            mode=mode,
            temperature_K=temperature,
            lambda_value=solve_lambda,
            lambda_sat=0.0,
            state=state,
            metal_moles=0.0,
            oxygen_inventory=oxygen_inventory,
            base_datapack=base_datapack,
            loaded_datapack=loaded,
            redox_pack=redox_pack,
            oxygen_parent_counts=oxygen_parent_counts,
            tolerance=tolerance,
            fallback_counter=fallback_counter,
            pack_standard_notices=standard_notices,
            feo_liquid_basis=feo_liquid_basis,
        )
        state_flags = _unmodelled_redox_state_flags(
            result.unmodelled_redox_couples,
            temperature,
            solve_lambda if mode == "imposed" else None,
        )
        flags = (*result.flags, *state_flags)
        if not oxygen_redox_elements:
            flags = (*flags, "RED: no_modelled_redox_couple")
        result = replace(result, flags=flags)
        return result, state
    ln_k_fe = _ln_k_fe(redox_pack, temperature)

    if mode == "imposed":
        state = _active_inner(
            parent_moles,
            temperature,
            lambda_value,
            base_datapack,
            redox_pack,
            fallback_counter=fallback_counter,
            y_init=y_seed,
            tol=tolerance,
            max_iter=iterations,
        )
        lambda_sat, sat_state = _saturation_state(
            parent_moles,
            temperature,
            base_datapack,
            redox_pack,
            ln_k_fe,
            fallback_counter=fallback_counter,
            initial_lambda=None,
            y_init=state.y,
            tol=tolerance,
            max_iter=iterations,
        )
        sat_response = _response(sat_state, base_datapack, redox_pack)
        invariant_segment = (
            abs(sat_response.lambda_sat_derivative_m)
            <= np.finfo(np.float64).eps
        )
        lambda_tolerance = max(
            10.0 * tolerance, 8.0 * math.ulp(lambda_sat)
        )

        def lambda_gap_tolerance(multiplier: float, *endpoints: float) -> float:
            # At the default tol, the previous 1e-10 and 1e-9 cutoffs were
            # 100*tol and 1000*tol. Scaling those ratios keeps default branch
            # decisions while making stricter caller tolerances effective;
            # eight ULPs of the compared endpoints preserve representable-edge
            # behavior when rounding is larger than the requested tolerance.
            ulp_scale = max(math.ulp(endpoint) for endpoint in endpoints)
            return max(multiplier * tolerance, 8.0 * ulp_scale)

        near_lambda_tolerance = lambda_gap_tolerance(100.0, lambda_sat)
        below_invariant_bound = (
            invariant_segment and lambda_value < lambda_sat - lambda_tolerance
        )
        at_invariant_bound = (
            invariant_segment
            and abs(lambda_value - lambda_sat) <= lambda_tolerance
        )
        if below_invariant_bound:
            raise RedoxEndpointError(
                "imposed oxygen fugacity is below the buffered saturation range",
                endpoint="lambda_below_dissolved_fe_saturation_range",
                flags=("lambda_below_dissolved_fe_saturation_range",),
                lambda_bound=lambda_sat,
            )
        buffered = lambda_value < lambda_sat - (
            lambda_tolerance
            if invariant_segment
            else near_lambda_tolerance
        )
        if at_invariant_bound and oxygen_inventory is None:
            raise RedoxEndpointError(
                "imposed lambda is on a buffered invariant segment; oxygen inventory is required to select metal extent",
                endpoint="imposed_invariant_requires_oxygen",
                flags=("imposed_invariant_requires_oxygen",),
                lambda_bound=lambda_sat,
            )
        if (
            invariant_segment
            and oxygen_inventory is not None
            and at_invariant_bound
        ):
            # On a buffered invariant segment lambda does not identify m;
            # the supplied oxygen inventory selects its Fe-metal extent.
            metal_low = 0.0
            metal_high = float(np.nextafter(total_fe, 0.0))

            def imposed_state_at_m(metal_amount: float) -> _LiquidState:
                amounts = parent_moles.copy()
                amounts[fe_index] = total_fe - metal_amount
                return _active_inner(
                    amounts,
                    temperature,
                    lambda_value,
                    base_datapack,
                    redox_pack,
                    fallback_counter=fallback_counter,
                    y_init=state.y,
                    tol=tolerance,
                    max_iter=iterations,
                )

            low_state = imposed_state_at_m(metal_low)
            high_state = imposed_state_at_m(metal_high)
            low_species = _state_species(low_state, base_datapack, redox_pack)[1]
            high_species = _state_species(high_state, base_datapack, redox_pack)[1]
            low_residual = _oxygen_residual(
                low_state, low_species, redox_pack, oxygen_inventory
            )
            high_residual = _oxygen_residual(
                high_state, high_species, redox_pack, oxygen_inventory
            )
            if low_residual * high_residual > 0.0:
                raise RedoxEndpointError(
                    "imposed oxygen inventory is outside the buffered extent range",
                    endpoint="imposed_inventory_inconsistent",
                    flags=("imposed_inventory_inconsistent",),
                    oxygen_residual_mol=min(abs(low_residual), abs(high_residual)),
                )
            if low_residual == 0.0:
                metal, buffered_state = metal_low, low_state
            elif high_residual == 0.0:
                metal, buffered_state = metal_high, high_state
            else:
                buffered_state = low_state
                metal = 0.0
                for _ in range(64):
                    metal = metal_low + (metal_high - metal_low) / 2.0
                    if not metal_low < metal < metal_high:
                        low_error = abs(low_residual)
                        high_error = abs(high_residual)
                        if low_error <= high_error:
                            metal, buffered_state = metal_low, low_state
                        else:
                            metal, buffered_state = metal_high, high_state
                        break
                    buffered_state = imposed_state_at_m(metal)
                    buffered_species = _state_species(
                        buffered_state, base_datapack, redox_pack
                    )[1]
                    residual = _oxygen_residual(
                        buffered_state, buffered_species, redox_pack,
                        oxygen_inventory,
                    )
                    oxygen_extent_tolerance = max(
                        tolerance * abs(oxygen_inventory), math.ulp(metal)
                    )
                    if abs(residual) <= oxygen_extent_tolerance:
                        break
                    if residual > 0.0:
                        metal_low = metal
                        low_residual, low_state = residual, buffered_state
                    else:
                        metal_high = metal
                        high_residual, high_state = residual, buffered_state
                else:
                    raise RedoxNumericalError("imposed oxygen extent did not converge")
            buffered_parents = parent_moles.copy()
            buffered_parents[fe_index] = total_fe - metal
            buffered_lambda, buffered_state = _saturation_state(
                buffered_parents,
                temperature,
                base_datapack,
                redox_pack,
                ln_k_fe,
                fallback_counter=fallback_counter,
                initial_lambda=lambda_value,
                y_init=buffered_state.y,
                tol=tolerance,
                max_iter=iterations,
            )
            if abs(buffered_lambda - lambda_value) > lambda_gap_tolerance(
                1000.0, buffered_lambda, lambda_value
            ):
                if lambda_value >= lambda_sat - near_lambda_tolerance:
                    result = _assemble_result(
                        mode="imposed",
                        temperature_K=temperature,
                        lambda_value=lambda_value,
                        lambda_sat=lambda_sat,
                        state=state,
                        metal_moles=0.0,
                        oxygen_inventory=oxygen_inventory,
                        base_datapack=base_datapack,
                        loaded_datapack=loaded,
                        redox_pack=redox_pack,
                        oxygen_parent_counts=oxygen_parent_counts,
                        tolerance=tolerance,
                        fallback_counter=fallback_counter,
                        pack_standard_notices=standard_notices,
                        feo_liquid_basis=feo_liquid_basis,
                    )
                    return result, state
                raise RedoxEndpointError(
                    "imposed oxygen inventory is inconsistent with Fe saturation",
                    endpoint="imposed_inventory_inconsistent",
                    flags=("imposed_inventory_inconsistent",),
                    lambda_bound=buffered_lambda,
                )
            result = _assemble_result(
                mode="imposed",
                temperature_K=temperature,
                lambda_value=lambda_value,
                lambda_sat=buffered_lambda,
                state=buffered_state,
                metal_moles=metal,
                oxygen_inventory=oxygen_inventory,
                base_datapack=base_datapack,
                loaded_datapack=loaded,
                redox_pack=redox_pack,
                oxygen_parent_counts=oxygen_parent_counts,
                tolerance=tolerance,
                fallback_counter=fallback_counter,
                pack_standard_notices=standard_notices,
                feo_liquid_basis=feo_liquid_basis,
            )
            return result, buffered_state
        if buffered:
            metal_low = 0.0
            metal_high = float(np.nextafter(total_fe, 0.0))
            high_parents = parent_moles.copy()
            high_parents[fe_index] = total_fe - metal_high
            high_lambda, high_state = _saturation_state(
                high_parents,
                temperature,
                base_datapack,
                redox_pack,
                ln_k_fe,
                fallback_counter=fallback_counter,
                initial_lambda=lambda_value,
                y_init=sat_state.y,
                tol=tolerance,
                max_iter=iterations,
            )
            if high_lambda > lambda_value + lambda_gap_tolerance(
                1000.0, high_lambda, lambda_value
            ):
                raise RedoxEndpointError(
                    "imposed oxygen fugacity is below the buffered saturation range",
                    endpoint="lambda_below_dissolved_fe_saturation_range",
                    flags=("lambda_below_dissolved_fe_saturation_range",),
                    lambda_bound=high_lambda,
                )
            buffered_state = high_state
            metal = metal_high
            for _ in range(64):
                metal = (metal_low + metal_high) / 2.0
                candidate_parents = parent_moles.copy()
                candidate_parents[fe_index] = total_fe - metal
                candidate_lambda, candidate_state = _saturation_state(
                    candidate_parents,
                    temperature,
                    base_datapack,
                    redox_pack,
                    ln_k_fe,
                    fallback_counter=fallback_counter,
                    initial_lambda=lambda_value,
                    y_init=buffered_state.y,
                    tol=tolerance,
                    max_iter=iterations,
                )
                buffered_state = candidate_state
                residual = candidate_lambda - lambda_value
                if abs(residual) <= lambda_gap_tolerance(
                    100.0, candidate_lambda, lambda_value
                ):
                    break
                if residual > 0.0:
                    metal_low = metal
                else:
                    metal_high = metal
            else:
                raise RedoxNumericalError("imposed saturation extent did not converge")
            result = _assemble_result(
                mode="imposed",
                temperature_K=temperature,
                lambda_value=lambda_value,
                lambda_sat=candidate_lambda,
                state=buffered_state,
                metal_moles=metal,
                oxygen_inventory=oxygen_inventory,
                base_datapack=base_datapack,
                loaded_datapack=loaded,
                redox_pack=redox_pack,
                oxygen_parent_counts=oxygen_parent_counts,
                tolerance=tolerance,
                fallback_counter=fallback_counter,
                pack_standard_notices=standard_notices,
                feo_liquid_basis=feo_liquid_basis,
            )
            return result, buffered_state
        if lambda_value < lambda_sat - near_lambda_tolerance:
            raise RedoxEndpointError(
                "imposed oxygen fugacity is below the pure-Fe saturation bound, "
                "and no oxygen inventory fixes the metal extent",
                endpoint="lambda_below_dissolved_fe_saturation_range",
                flags=("lambda_below_dissolved_fe_saturation_range",),
                lambda_bound=lambda_sat,
            )
        result = _assemble_result(
            mode="imposed",
            temperature_K=temperature,
            lambda_value=lambda_value,
            lambda_sat=lambda_sat,
            state=state,
            metal_moles=0.0,
            oxygen_inventory=oxygen_inventory,
            base_datapack=base_datapack,
            loaded_datapack=loaded,
            redox_pack=redox_pack,
            oxygen_parent_counts=oxygen_parent_counts,
            tolerance=tolerance,
            fallback_counter=fallback_counter,
            pack_standard_notices=standard_notices,
            feo_liquid_basis=feo_liquid_basis,
        )
        return result, state

    if oxygen_inventory is None:
        raise RedoxNumericalError(
            "closed redox evaluation requires an oxygen inventory"
        )
    target_surplus, target_deficit, shared_positive_rows = _oxygen_inventory_targets(
        parent_moles,
        oxygen_parent_counts,
        fe_index,
        oxygen_inventory,
        redox_pack,
    )
    if target_surplus < 0.0:
        raise RedoxEndpointError(
            "oxygen inventory is below the fully reduced liquid limit",
            endpoint="reductant_exceeds_reducible_oxygen",
            flags=("reductant_exceeds_reducible_oxygen",),
            oxygen_residual_mol=-target_surplus,
        )
    if target_surplus == 0.0:
        raise RedoxNoLiveCoupleError(
            "the oxygen inventory is at the fully reduced limit; no finite Fe redox couple remains"
        )

    # Each endpoint starts from parent formula oxygen. Shared-parent rows use
    # the joint extent constraints above; disjoint rows can each reach their
    # individual limiting extent. The reduced endpoint removes only unreacted
    # Fe parent oxygen after those minimizing extents.
    if target_deficit <= 0.0:
        excess = -target_deficit
        raise RedoxEndpointError(
            "oxygen inventory is at or above the fully oxidised liquid limit",
            endpoint="fully_oxidised_inventory_limit",
            flags=("fully_oxidised_inventory_limit",),
            oxygen_residual_mol=excess,
        )
    endpoint_distance = min(
        target_surplus,
        target_deficit,
    )
    oxygen_tolerance = tolerance * endpoint_distance
    # A relative balance error e on the limiting pool d contributes about
    # e*d mol O to its deficit (d includes the O stoichiometry). But the
    # full ledger also sums parent errors sum_i O_i * delta_n_i, in mol O.
    # Even roundoff there scales with total O, independent of d. For d=1e-10
    # mol O against 1 mol O, 1e-22 mol is meaningful for a separately summed
    # deficit, well below one ledger ULP. Keep that deficit test where
    # available and allow 16 ULPs on the ledger, including shared rows.
    ledger_tolerance = max(
        oxygen_tolerance,
        16.0 * math.ulp(max(abs(oxygen_inventory), 1.0)),
    )

    # Retain the higher precision near an endpoint without scaling the
    # dimensionless parent certificate down with the oxygen distance.
    inner_tolerance = (
        _INNER_BALANCE_FLOOR
        if endpoint_distance <= 1.0e-8 * max(abs(oxygen_inventory), 1.0)
        else tolerance
    )
    oxidised_state = _active_inner(
        parent_moles,
        temperature,
        0.0,
        base_datapack,
        redox_pack,
        fallback_counter=fallback_counter,
        y_init=y_seed,
        tol=tolerance,
        max_iter=iterations,
    )
    oxidised_species = _state_species(
        oxidised_state, base_datapack, redox_pack
    )[1]
    if shared_positive_rows:
        # Independent row deficits double-count capacity when same-sign rows
        # compete for a feed parent; use the reported speciated oxygen ledger.
        oxidised_residual = -_oxygen_residual(
            oxidised_state, oxidised_species, redox_pack, oxygen_inventory
        )
    else:
        oxidised_residual = _closed_oxygen_deficit_residual(
            oxidised_state, oxidised_species, redox_pack, target_deficit
        )
    oxidised_acceptance_tolerance = (
        ledger_tolerance if shared_positive_rows else oxygen_tolerance
    )
    if abs(oxidised_residual) <= oxidised_acceptance_tolerance:
        oxidised_ledger_residual = _oxygen_residual(
            oxidised_state, oxidised_species, redox_pack, oxygen_inventory
        )
        if abs(oxidised_ledger_residual) <= ledger_tolerance:
            lambda_sat, sat_state = _saturation_state(
                parent_moles,
                temperature,
                base_datapack,
                redox_pack,
                ln_k_fe,
                fallback_counter=fallback_counter,
                initial_lambda=None,
                y_init=oxidised_state.y,
                tol=tolerance,
                max_iter=iterations,
            )
            result = _assemble_result(
                mode="closed",
                temperature_K=temperature,
                lambda_value=0.0,
                lambda_sat=lambda_sat,
                state=oxidised_state,
                metal_moles=0.0,
                oxygen_inventory=oxygen_inventory,
                base_datapack=base_datapack,
                loaded_datapack=loaded,
                redox_pack=redox_pack,
                oxygen_parent_counts=oxygen_parent_counts,
                tolerance=tolerance,
                fallback_counter=fallback_counter,
                pack_standard_notices=standard_notices,
                feo_liquid_basis=feo_liquid_basis,
            )
            return result, oxidised_state

    lambda_sat_zero, sat_state = _saturation_state(
        parent_moles,
        temperature,
        base_datapack,
        redox_pack,
        ln_k_fe,
        fallback_counter=fallback_counter,
        initial_lambda=None,
        y_init=oxidised_state.y,
        tol=tolerance,
        max_iter=iterations,
    )
    sat_species = _state_species(sat_state, base_datapack, redox_pack)[1]
    sat_residual = _oxygen_residual(
        sat_state, sat_species, redox_pack, oxygen_inventory
    )
    if sat_residual <= 0.0:
        lower = lambda_sat_zero
        upper = 0.0
        upper_state = oxidised_state
        upper_residual = oxidised_residual
        step = 1.0
        for _ in range(64):
            if upper_residual <= 0.0:
                break
            upper += step
            step *= 2.0
            upper_state = _active_inner(
                parent_moles,
                temperature,
                upper,
                base_datapack,
                redox_pack,
                fallback_counter=fallback_counter,
                y_init=upper_state.y,
                tol=inner_tolerance,
                max_iter=iterations,
            )
            upper_species = _state_species(
                upper_state, base_datapack, redox_pack
            )[1]
            if shared_positive_rows:
                upper_residual = -_oxygen_residual(
                    upper_state, upper_species, redox_pack, oxygen_inventory
                )
            else:
                upper_residual = _closed_oxygen_deficit_residual(
                    upper_state, upper_species, redox_pack, target_deficit
                )
        if upper_residual > 0.0:
            raise RedoxNumericalError("could not bracket the fully oxidised inventory limit")
        lower_residual = -sat_residual
        lam = lower + (upper - lower) * (
            lower_residual / (lower_residual - upper_residual)
        )
        state_seed = sat_state.y
        for inner_solves in range(1, 81):
            state = _active_inner(
                parent_moles,
                temperature,
                lam,
                base_datapack,
                redox_pack,
                fallback_counter=fallback_counter,
                y_init=state_seed,
                tol=inner_tolerance,
                max_iter=iterations,
            )
            state_species = _state_species(state, base_datapack, redox_pack)[1]
            if shared_positive_rows:
                residual = -_oxygen_residual(
                    state, state_species, redox_pack, oxygen_inventory
                )
            else:
                residual = _closed_oxygen_deficit_residual(
                    state, state_species, redox_pack, target_deficit
                )
            residual_tolerance = (
                ledger_tolerance if shared_positive_rows else oxygen_tolerance
            )
            if abs(residual) <= residual_tolerance:
                ledger_residual = _oxygen_residual(
                    state, state_species, redox_pack, oxygen_inventory
                )
                if abs(ledger_residual) > ledger_tolerance:
                    state = _active_inner(
                        parent_moles,
                        temperature,
                        lam,
                        base_datapack,
                        redox_pack,
                        fallback_counter=fallback_counter,
                        tol=min(inner_tolerance, tolerance * 0.01),
                        max_iter=iterations,
                    )
                    state_species = _state_species(
                        state, base_datapack, redox_pack
                    )[1]
                    ledger_residual = _oxygen_residual(
                        state, state_species, redox_pack, oxygen_inventory
                    )
                if abs(ledger_residual) <= ledger_tolerance:
                    result = _assemble_result(
                        mode="closed",
                        temperature_K=temperature,
                        lambda_value=lam,
                        lambda_sat=lambda_sat_zero,
                        state=state,
                        metal_moles=0.0,
                        oxygen_inventory=oxygen_inventory,
                        base_datapack=base_datapack,
                        loaded_datapack=loaded,
                        redox_pack=redox_pack,
                        oxygen_parent_counts=oxygen_parent_counts,
                        tolerance=tolerance,
                        fallback_counter=fallback_counter,
                        pack_standard_notices=standard_notices,
                        feo_liquid_basis=feo_liquid_basis,
                    )
                    return result, state
                response = _response(state, base_datapack, redox_pack)
                candidate = (
                    lam - ledger_residual / response.oxygen_capacity
                    if response.oxygen_capacity > 0.0
                    and math.isfinite(response.oxygen_capacity)
                    else math.nan
                )
                if not lower < candidate < upper:
                    candidate = (lower + upper) / 2.0
                state_seed = state.y
                lam = candidate
                continue
            response = _response(state, base_datapack, redox_pack)
            if residual > 0.0:
                lower = lam
                lower_residual = residual
            else:
                upper = lam
                upper_residual = residual
            candidate = (
                lam + residual / response.oxygen_capacity
                if response.oxygen_capacity > 0.0
                and math.isfinite(response.oxygen_capacity)
                else math.nan
            )
            if not lower < candidate < upper:
                candidate = (lower + upper) / 2.0
            state_seed = state.y
            lam = candidate
        raise RedoxNumericalError("closed oxygen root did not converge")

    # Saturated branch: solve O(lambda_sat(m), m) = O_inventory.  At fixed m,
    # implicit differentiation gives dy/dlambda and dy/dm from the same inner
    # Jacobian; the saturation equation then supplies d(lambda_sat)/dm.
    metal_low = 0.0
    residual_low = sat_residual
    metal_high = float(np.nextafter(total_fe, 0.0))
    parent_moles[fe_index] = total_fe - metal_high
    (
        _lambda_sat_high,
        high_state,
    ) = _saturation_state(
        parent_moles,
        temperature,
        base_datapack,
        redox_pack,
        ln_k_fe,
        fallback_counter=fallback_counter,
        initial_lambda=lambda_sat_zero,
        y_init=sat_state.y,
        tol=tolerance,
        max_iter=iterations,
    )
    high_species = _state_species(high_state, base_datapack, redox_pack)[1]
    residual_high = _oxygen_residual(
        high_state, high_species, redox_pack, oxygen_inventory
    )
    parent_moles[fe_index] = total_fe
    all_metal_resolution = max(
        oxygen_tolerance,
        math.ulp(max(abs(oxygen_inventory), 1.0)),
    )
    # Premise: a positive endpoint gap below one oxygen ULP is not resolvable
    # at the last representable metal amount. Algebra: compare the speciated
    # gap with max(outer tolerance, ULP(O)); units are mol O. Sanity: a
    # subnormal Fe-only oxygen feed remains a representable buffered result.
    if residual_high >= all_metal_resolution:
        raise RedoxEndpointError(
            "oxygen inventory is below the all-metal endpoint",
            endpoint="reductant_exceeds_reducible_oxygen",
            flags=("reductant_exceeds_reducible_oxygen",),
            oxygen_residual_mol=residual_high,
        )
    # The stoichiometric surplus sets only the first trial. Endpoint
    # classification and subsequent bracket updates use speciated residuals;
    # retaining this seed preserves the Fe-only closed-solve pins.
    metal = total_fe * residual_low / (residual_low + target_surplus)
    metal = min(max(metal, metal_low), metal_high)
    lam = lambda_sat_zero
    state_seed = sat_state.y
    for outer_iteration in range(1, 81):
        parent_moles[fe_index] = total_fe - metal
        lam, state = _saturation_state(
            parent_moles,
            temperature,
            base_datapack,
            redox_pack,
            ln_k_fe,
            fallback_counter=fallback_counter,
            initial_lambda=lam,
            y_init=state_seed,
            tol=tolerance,
            max_iter=iterations,
        )
        response = _response(state, base_datapack, redox_pack)
        state_species = _state_species(state, base_datapack, redox_pack)[1]
        residual = _oxygen_residual(
            state, state_species, redox_pack, oxygen_inventory
        )
        derivative = response.oxygen_derivative_m
        # Premise: both metal amount and the reported oxygen ledger are
        # float64. Algebra: one metal ULP moves oxygen by dO/dm*ulp(m), while
        # the ledger itself resolves only to an oxygen ULP. Units are mol O;
        # this floor matters only when the requested root is less representable.
        representable_tolerance = max(
            abs(derivative) * math.ulp(metal),
            math.ulp(max(abs(oxygen_inventory), 1.0)),
        )
        if abs(residual) <= max(oxygen_tolerance, representable_tolerance):
            result = _assemble_result(
                mode="closed",
                temperature_K=temperature,
                lambda_value=lam,
                lambda_sat=lam,
                state=state,
                metal_moles=metal,
                oxygen_inventory=oxygen_inventory,
                base_datapack=base_datapack,
                loaded_datapack=loaded,
                redox_pack=redox_pack,
                oxygen_parent_counts=oxygen_parent_counts,
                tolerance=tolerance,
                fallback_counter=fallback_counter,
                pack_standard_notices=standard_notices,
                feo_liquid_basis=feo_liquid_basis,
            )
            return result, state
        if residual > 0.0:
            metal_low = metal
            residual_low = residual
        else:
            metal_high = metal
            residual_high = residual
        candidate = metal - residual / derivative if derivative != 0.0 else math.nan
        if not (
            math.isfinite(candidate)
            and metal_low < candidate < metal_high
            and 0.0 < candidate < total_fe
        ):
            candidate = (metal_low + metal_high) / 2.0
        metal = candidate
        state_seed = state.y
    raise RedoxNumericalError("pure-Fe metal amount root did not converge")


def evaluate_redox(
    inventory: Mapping[str, float],
    T_K: float,
    mode: Literal["closed", "imposed"],
    lambda_imposed: float | None = None,
    warm_start: Sequence[float] | None = None,
    *,
    tol: float = 1.0e-12,
    max_iter: int = 100,
    melt_pack: ImccLoadedDatapack | None = None,
    redox_pack_path: str | Path | None = None,
    melt_pack_path: str | Path | None = None,
    profile: str | Profile | None = None,
    strict_pack_standards: bool = False,
) -> RedoxResult:
    """Solve redox using explicit pack paths or one named data profile.

    Fe-free closed inventories without an active oxygen-changing couple raise
    ``RedoxNoLiveCoupleError`` because their oxygen fugacity is undefined.
    ``strict_pack_standards`` refuses known liquid-standard mismatches and
    missing declarations before solving; unresolved references remain notices.
    In the S/P extension, ``parent_activity["P2O5"]`` is reported on the
    half-P4O10(cr) crystal proxy. Convert it before using it as gas
    ``a(P2O5)`` on the pure-liquid standard.
    """
    if profile is None:
        result, _state = _evaluate_redox_with_packs(
            inventory,
            T_K,
            mode,
            lambda_imposed,
            warm_start,
            tol=tol,
            max_iter=max_iter,
            melt_pack=melt_pack,
            redox_pack_path=redox_pack_path,
            melt_pack_path=melt_pack_path,
            strict_pack_standards=strict_pack_standards,
        )
    else:
        from openimcc.profiles import (
            ProfileConflictError,
            ProfileRedoxUnavailableError,
            _resolve_profile,
        )

        if melt_pack is not None:
            raise ProfileConflictError(
                "profile cannot be combined with an explicit loaded melt pack"
            )
        if redox_pack_path is not None or melt_pack_path is not None:
            raise ProfileConflictError(
                "profile cannot be combined with explicit redox or melt pack paths"
            )
        selected = _resolve_profile(profile)
        if selected.redox_pack_path is None:
            raise ProfileRedoxUnavailableError(
                "the SF04 publication has no redox model; use "
                "profile='openimcc' or pass explicit packs"
            )
        try:
            selected_redox_pack = selected.redox_pack
        except OSError as exc:
            raise _unreadable_pack(
                selected.redox_pack_path, exc, description="redox datapack"
            ) from exc
        result, _state = _evaluate_redox_with_packs(
            inventory,
            T_K,
            mode,
            lambda_imposed,
            warm_start,
            tol=tol,
            max_iter=max_iter,
            melt_pack=selected.melt_pack,
            loaded_redox_pack=selected_redox_pack,
            strict_pack_standards=strict_pack_standards,
            standards_profile=selected,
        )
        result = replace(result, profile=selected.name)

    receipt = build_calculation_receipt(
        request={
            "inventory": inventory,
            "T_K": T_K,
            "mode": mode,
            "lambda_imposed": lambda_imposed,
            "warm_start": warm_start,
            "profile": getattr(profile, "name", profile),
            "options": {
                "tol": tol,
                "max_iter": max_iter,
                "strict_pack_standards": strict_pack_standards,
                "redox_pack_path": redox_pack_path,
                "melt_pack_path": melt_pack_path,
            },
        },
        data_digests={
            "melt": result.melt_pack_binding_digest,
            "redox": result.redox_pack_digest,
        },
        solver={"tol": tol, "max_iter": max_iter},
    )
    return replace(result, receipt=receipt)
