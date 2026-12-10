"""Opt-in sulfur solubility and sulfide-liquid saturation estimates.

This layer does not change the default melt or gas calculations. Capacities
are reported on the wt% S scale used by Boulliung and Wood; fugacities are
base-10 relative to the package's 1-bar gas standard.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Mapping

from openimcc._constants import MOLAR_MASS_G_MOL, R_J_MOL_K as _R
from openimcc.activity_fragments import load_activity_fragment
from openimcc.kernel import (
    ImccComponentOutsideDomainError,
    ImccRefusal,
    PackRowParticipation,
)
from openimcc.model import (
    ImccLoadedDatapack,
    evaluate,
    load_datapack,
)
from openimcc.scalar_boundary import is_declared_real_scalar

_LN10 = math.log(10.0)
_LOG10_MAX_FLOAT = math.log10(float.fromhex("0x1.fffffffffffffp+1023"))


# Forward notices by their source family and score metadata, never by prose.
_MELT_NOTICE_FORWARD_CODES = {
    ("excess-gibbs-candidate", "scored"): "excess-gibbs-candidate",
    ("excess-gibbs-calibration-range", "scored"): "excess-gibbs-calibration-range",
    ("alkali-bias", "scored"): "alkali-bias",
    ("alkali-bias", "unscored"): "alkali-bias-unscored",
    ("na2o-activity-bias", "scored"): "na2o-activity-bias",
    ("na2o-activity-bias", "unscored"): "na2o-activity-bias-unscored",
    ("k-al-over-sequestration", "unscored"): (
        "k-al-over-sequestration-unscored"
    ),
    ("cao-sio2-activity-bias", "scored"): "cao-sio2-activity-bias",
    ("cao-sio2-activity-bias", "unscored"): "cao-sio2-activity-bias-unscored",
    ("cao-tio2-activity-bias", "scored"): "cao-tio2-activity-bias",
    ("cao-tio2-activity-bias", "unscored"): "cao-tio2-activity-bias-unscored",
    ("multicomponent-activity-pattern", "scored"): "multicomponent-activity-pattern",
    ("multicomponent-activity-pattern", "unscored"): (
        "multicomponent-activity-pattern-unscored"
    ),
    ("melt-composition-envelope", "scored"): "melt-composition-envelope",
    ("melt-composition-envelope", "unscored"): (
        "melt-composition-envelope-unscored"
    ),
    ("anorthite-row-sensitivity", "scored"): (
        "anorthite-row-sensitivity"
    ),
    ("anorthite-row-sensitivity", "unscored"): (
        "anorthite-row-sensitivity-unscored"
    ),
}


def _melt_notice_forward_code(notice: str) -> str | None:
    return _MELT_NOTICE_FORWARD_CODES.get(
        (getattr(notice, "family", None), getattr(notice, "score", None))
    )

# cations per formula, oxygen atoms per formula, and cation symbol.
_OXIDES: dict[str, tuple[int, int, str]] = {
    "SiO2": (1, 2, "Si"),
    "TiO2": (1, 2, "Ti"),
    "Al2O3": (2, 3, "Al"),
    "FeO": (1, 1, "Fe"),
    "FeOeq": (1, 1, "Fe"),
    "MnO": (1, 1, "Mn"),
    "MgO": (1, 1, "Mg"),
    "CaO": (1, 1, "Ca"),
    "Na2O": (2, 1, "Na"),
    "K2O": (2, 1, "K"),
    "P2O5": (2, 5, "P"),
    "Cr2O3": (2, 3, "Cr"),
    "NiO": (1, 1, "Ni"),
    "CoO": (1, 1, "Co"),
}


@dataclass(frozen=True)
class SulfurNotice:
    """A typed model-domain, assumption, or limitation notice."""

    code: str
    message: str
    model: str | None = None
    axis: str | None = None
    value: float | None = None
    calibrated_interval: tuple[float, float] | None = None
    distance_beyond_interval: float | None = None
    distance_unit: str | None = None


class SulfurLawRefusal(ImccComponentOutsideDomainError):
    """Typed refusal when a sulfur capacity law has non-finite output."""

    code = "sulfur_law_unrepresentable"

    def __init__(self, row_id: str, axis: str, reason: str) -> None:
        self.row_id = row_id
        self.violated_axes = (axis,)
        self.reason = reason
        super().__init__(
            f"{self.code}: sulfur row {row_id} refused; violated axis: {axis}; {reason}"
        )


@dataclass(frozen=True)
class SulfurComparisonBand:
    """Separate O'Neill and Mavrogenes comparison predictions."""

    sulfide_capacity_log10_ppm: float | None
    sulfide_s2_ppm: float | None
    sulfate_s6_ppm: float | None


@dataclass(frozen=True)
class SulfurResult:
    """Sulfur result; fields are ``None`` when an input or model is absent."""

    temperature_K: float
    total_pressure_bar: float
    log10_fO2: float | None
    log10_fS2: float | None
    oxygen_source: str
    log10_sulfide_capacity_wt_percent: float | None
    log10_sulfate_capacity_wt_percent: float | None
    capacity_predicted_total_s_ppm: float | None
    dissolved_s2_minus_ppm: float | None
    dissolved_s6_plus_ppm: float | None
    dissolved_total_s_ppm: float | None
    dissolved_total_s_mol_per_mol_melt: float | None
    scss_smythe_2017_ppm: float | None
    scss_oneill_2021_ppm: float | None
    sulfide_liquid_x_fes: float | None
    saturation_state: str | None
    excess_s_ppm: float | None
    excess_s_mol_per_mol_melt: float | None
    comparison_band: SulfurComparisonBand
    notices: tuple[SulfurNotice, ...]
    pack_row_participation: tuple[PackRowParticipation, ...] = ()


def _notice(
    code: str,
    message: str,
    *,
    model: str | None = None,
    axis: str | None = None,
    value: float | None = None,
    interval: tuple[float, float] | None = None,
    distance: float | None = None,
    distance_unit: str | None = None,
) -> SulfurNotice:
    return SulfurNotice(
        code, message, model, axis, value, interval, distance, distance_unit
    )

def _normalise_composition(
    composition_wt_percent: Mapping[str, float],
) -> tuple[dict[str, float], dict[str, float], float, set[str]]:
    amounts: dict[str, float] = {}
    masses: dict[str, float] = {}
    mass_terms: dict[str, list[float]] = {}
    positive_components: set[str] = set()
    for raw_name, raw_value in composition_wt_percent.items():
        if raw_name not in _OXIDES:
            raise ValueError(f"unsupported oxide component {raw_name!r}")
        if not is_declared_real_scalar(raw_value, allow_numeric_str=True):
            raise ValueError(f"invalid wt% for {raw_name}")
        try:
            value = float(raw_value)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError(f"invalid wt% for {raw_name}") from exc
        if not math.isfinite(value) or value < 0.0:
            raise ValueError(f"wt% for {raw_name} must be finite and nonnegative")
        name = "FeO" if raw_name == "FeOeq" else raw_name
        if value > 0.0:
            positive_components.add(name)
        mass_name = "FeO" if raw_name == "FeOeq" else raw_name
        mass = MOLAR_MASS_G_MOL[mass_name]
        masses[name] = masses.get(name, 0.0) + value
        mass_terms.setdefault(name, []).append(value)
        amounts[name] = amounts.get(name, 0.0) + value / mass
    total_moles = math.fsum(amounts.values())
    try:
        total_mass = math.fsum(masses.values())
    except OverflowError:
        total_mass = math.inf
    if total_moles <= 0.0:
        raise ValueError("composition must contain positive total oxide wt%")
    formula_moles = {name: value / total_moles for name, value in amounts.items()}
    if math.isfinite(total_mass):
        if total_mass <= 0.0:
            raise ValueError("composition must contain positive total oxide wt%")
        oxide_wt = {
            name: value / total_mass * 100.0 for name, value in masses.items()
        }
        mean_molar_mass = total_mass / total_moles
    else:
        # Only the composition ratios matter here. Scale masses before summing
        # so a finite set of large inputs can still be normalized.
        scale = max(value for terms in mass_terms.values() for value in terms)
        scaled_masses = {
            name: math.fsum(value / scale for value in terms)
            for name, terms in mass_terms.items()
        }
        scaled_total_mass = math.fsum(scaled_masses.values())
        scaled_total_moles = math.fsum(
            (value / scale) / MOLAR_MASS_G_MOL[name]
            for name, terms in mass_terms.items()
            for value in terms
        )
        oxide_wt = {
            name: value / scaled_total_mass * 100.0
            for name, value in scaled_masses.items()
        }
        mean_molar_mass = scaled_total_mass / scaled_total_moles
    return formula_moles, oxide_wt, mean_molar_mass, positive_components


def _fractions(
    formula_moles: Mapping[str, float],
) -> tuple[dict[str, float], dict[str, float]]:
    oxygen_units = math.fsum(
        n * _OXIDES[name][1] for name, n in formula_moles.items()
    )
    cation_total = math.fsum(
        n * _OXIDES[name][0] for name, n in formula_moles.items()
    )
    one_oxygen: dict[str, float] = {}
    cations: dict[str, float] = {}
    for name, n in formula_moles.items():
        count, oxygen, symbol = _OXIDES[name]
        one_oxygen[name] = one_oxygen.get(name, 0.0) + n * oxygen / oxygen_units
        cations[symbol] = cations.get(symbol, 0.0) + n * count / cation_total
    return one_oxygen, cations


def _log10_sum(log_values: tuple[float, ...]) -> float:
    largest = max(log_values)
    if largest == -math.inf:
        return -math.inf
    return largest + math.log10(math.fsum(10.0 ** (value - largest) for value in log_values))


def _capacity_logs(
    one_oxygen: Mapping[str, float],
    T_K: float,
) -> tuple[float, float]:
    rows = load_activity_fragment("S")["rows"]
    assert isinstance(rows, dict)
    sulfide_fit = rows["sulfide_capacity_eq_7"]["row"]
    sulfate_fit = rows["sulfate_capacity_eq_9"]["row"]

    # Both published fits use single-oxygen-basis oxide fractions and return
    # log10 capacity in wt% S. Terms divided by T carry kelvin units.
    log_cs2 = float(sulfide_fit["intercept"]) + (
        math.fsum(
            float(coefficient) * one_oxygen.get(component, 0.0)
            for component, coefficient in sulfide_fit["terms_K"].items()
        )
        + float(sulfide_fit["constant_K"])
    ) / T_K
    log_cs6 = float(sulfate_fit["intercept"]) + (
        math.fsum(
            float(coefficient) * one_oxygen.get(component, 0.0)
            for component, coefficient in sulfate_fit["terms_K"].items()
        )
        + float(sulfate_fit["constant_K"])
    ) / T_K
    if not math.isfinite(log_cs2):
        raise SulfurLawRefusal(
            "sulfide_capacity_eq_7", "temperature_K",
            "Boulliung-Wood 2023 sulfide capacity is not finite",
        )
    if not math.isfinite(log_cs6):
        raise SulfurLawRefusal(
            "sulfate_capacity_eq_9", "temperature_K",
            "Boulliung-Wood 2023 sulfate capacity is not finite",
        )
    return log_cs2, log_cs6


def _sulfur_split(
    log_cs2: float,
    log_cs6: float,
    log_fO2: float,
    log_fS2: float,
) -> tuple[float, float, float]:
    # Fincham–Richardson capacity definitions give log(S6/S2) =
    # log(C6/C2) + 2 log(fO2). Split in log space to avoid overflow.
    log_s2_wt = log_cs2 + 0.5 * (log_fS2 - log_fO2)
    log_s6_wt = log_cs6 + 0.5 * log_fS2 + 1.5 * log_fO2
    total_log_ppm = _log10_sum((log_s2_wt + 4.0, log_s6_wt + 4.0))
    total_ppm = 10.0**total_log_ppm
    if total_ppm == 0.0 and total_log_ppm != -math.inf:
        raise OverflowError("sulfur concentration underflows floating-point range")
    log_ratio = log_cs6 - log_cs2 + 2.0 * log_fO2
    if log_ratio > 300.0:
        fraction_s6 = 1.0
    elif log_ratio < -300.0:
        fraction_s6 = 0.0
    else:
        fraction_s6 = 1.0 / (1.0 + 10.0 ** (-log_ratio))
    return total_ppm * (1.0 - fraction_s6), total_ppm * fraction_s6, total_ppm


def _above_log_ceiling(value: float, log_ceiling: float) -> bool:
    if value <= 0.0 or log_ceiling >= _LOG10_MAX_FLOAT:
        return False
    return value > 10.0**log_ceiling


def _log_fso3(
    log_fO2: float,
    log_fS2: float,
    T_K: float,
    gas_datapack: object,
) -> float:
    from openimcc.gas import species_thermo

    g_s2 = species_thermo("S2", "g", T_K, gas_datapack).G_J_mol
    g_o2 = species_thermo("O2", "g", T_K, gas_datapack).G_J_mol
    g_so3 = species_thermo("SO3", "g", T_K, gas_datapack).G_J_mol
    delta_g = 2.0 * g_so3 - g_s2 - 3.0 * g_o2
    log_k = -delta_g / (_R * T_K * _LN10)
    # S2 + 3 O2 = 2 SO3, so each SO3 fugacity has one half the reaction
    # quotient exponent. All gas fugacities use the same 1-bar standard.
    return 0.5 * (log_k + log_fS2 + 3.0 * log_fO2)


def _scss_smythe(
    cations: Mapping[str, float],
    T_K: float,
    pressure_bar: float,
    x_fes: float,
    ideal_a_feo: float,
) -> float:
    # Smythe et al. (2017), Eq. 11 and Table 2, ideal ΔG° column. The
    # composition fractions are single-cation fractions; P is in GPa and
    # SCSS is in ppm S. The Fe-Si cross term is the printed XSi*XFe term.
    p_gpa = pressure_bar * 1.0e-4
    ln_scss = (
        -14683.0 / T_K
        + 8.03
        - 265.80 * p_gpa / T_K
        + (
            16430.0 * cations.get("Ti", 0.0)
            + 9295.0 * cations.get("Al", 0.0)
            + 13767.0 * cations.get("Mg", 0.0)
            + 19893.0 * cations.get("Ca", 0.0)
            - 7080.0 * cations.get("Fe", 0.0)
            + 14197.0 * cations.get("Na", 0.0)
            + 10189.0 * cations.get("H", 0.0)
            + 117827.0 * cations.get("Si", 0.0) * cations.get("Fe", 0.0)
        ) / T_K
        + math.log(x_fes)
        - math.log(ideal_a_feo)
    )
    return math.exp(ln_scss)


def _melt_activities(
    formula_moles: Mapping[str, float],
    T_K: float,
    pack: ImccLoadedDatapack | object | None,
) -> tuple[object | None, float | None, str | None]:
    active_pack = load_datapack() if pack is None else pack
    parents = set(active_pack.parent_oxides)
    composition = {
        name: n for name, n in formula_moles.items()
        if name in parents and n > 0.0
    }
    try:
        result = evaluate(
            composition,
            T_K,
            active_pack,
            basis_type="mol",
            allow_extrapolation=True,
            allow_out_of_envelope=True,
        )
        return result, result.activity("FeO"), None
    except (ImccRefusal, ValueError, ArithmeticError) as exc:
        return None, None, f"{type(exc).__name__}: {exc}"


def _gas_activity_map(melt_result: object | None, log_fS2: float | None) -> dict[str, float]:
    activities: dict[str, float] = {}
    if melt_result is not None:
        for name in melt_result.parent_oxides:
            value = melt_result.activity(name)
            if value > 0.0:
                activities[name] = value
    if log_fS2 is not None:
        activities["S2"] = 10.0**log_fS2
    return activities


def _out_of_range(
    notices: list[SulfurNotice],
    *,
    code: str,
    model: str,
    axis: str,
    value: float,
    lower: float,
    upper: float,
    unit: str,
) -> None:
    if value < lower:
        distance = lower - value
    elif value > upper:
        distance = value - upper
    else:
        return
    notices.append(_notice(
        code,
        f"{model} is outside its {axis} calibration interval",
        model=model,
        axis=axis,
        value=value,
        interval=(lower, upper),
        distance=distance,
        distance_unit=unit,
    ))


def evaluate_sulfur(
    composition_wt_percent: Mapping[str, float],
    T_K: float,
    *,
    log10_fO2: float | None = None,
    log10_fS2: float | None = None,
    total_s_ppm: float | None = None,
    total_s_mol_per_mol_melt: float | None = None,
    total_pressure_bar: float | None = None,
    melt_pack: ImccLoadedDatapack | object | None = None,
    gas_datapack: object | None = None,
    fe3_fraction: float | None = None,
    sulfide_liquid_composition: Mapping[str, float] | None = None,
) -> SulfurResult:
    """Estimate dissolved sulfur and FeS-matte saturation for one melt.

    Exactly one of ``log10_fS2``, ``total_s_ppm`` and
    ``total_s_mol_per_mol_melt`` is required for sulfur numbers. If it is not
    supplied (or more than one is supplied), the result carries a typed notice
    and leaves sulfur outputs empty. ``log10_fO2=None`` invokes openimcc's
    existing intrinsic gas oxygen-balance root. ``log10_fS2=None`` in a
    total-sulfur call analytically inverts the two capacity equations. The
    SCSS cap is then applied to dissolved S2- only.

    ``composition_wt_percent`` gives oxide weight percentages. Sulfur ppm is
    relative to melt mass; mol/mol is sulfur atoms per mole of oxide formula
    units. ``sulfide_liquid_composition`` gives Fe, Ni, Cu, S, and optional P
    and C mole fractions; it must sum to one. Smythe's FeS activity is
    approximated as Fe/(Fe+Ni+Cu), and metal-rich liquids are flagged.
    """
    if not is_declared_real_scalar(T_K, allow_numeric_str=True):
        raise ValueError("temperature must be finite and positive")
    T = float(T_K)
    pressure_assumed = total_pressure_bar is None
    if pressure_assumed is False and not is_declared_real_scalar(
        total_pressure_bar, allow_numeric_str=True
    ):
        raise ValueError("total pressure must be finite and positive")
    pressure = 1.0 if pressure_assumed else float(total_pressure_bar)
    if not math.isfinite(T) or T <= 0.0:
        raise ValueError("temperature must be finite and positive")
    if not math.isfinite(pressure) or pressure <= 0.0:
        raise ValueError("total pressure must be finite and positive")
    for name, value in (("log10_fO2", log10_fO2), ("log10_fS2", log10_fS2)):
        if value is not None and not is_declared_real_scalar(
            value, allow_numeric_str=True
        ):
            raise ValueError(f"{name} must be finite and within [-300, 300]")
        if value is not None and (not math.isfinite(float(value)) or abs(float(value)) > 300):
            raise ValueError(f"{name} must be finite and within [-300, 300]")
    if fe3_fraction is not None and not is_declared_real_scalar(
        fe3_fraction, allow_numeric_str=True
    ):
        raise ValueError("fe3_fraction must be between 0 and 1")
    if fe3_fraction is not None and (
        not math.isfinite(float(fe3_fraction)) or not 0.0 <= float(fe3_fraction) <= 1.0
    ):
        raise ValueError("fe3_fraction must be between 0 and 1")
    for name, value in (
        ("total_s_ppm", total_s_ppm),
        ("total_s_mol_per_mol_melt", total_s_mol_per_mol_melt),
    ):
        if value is not None and not is_declared_real_scalar(
            value, allow_numeric_str=True
        ):
            raise ValueError(f"{name} must be numeric")

    (
        formula_moles,
        oxide_wt,
        mean_molar_mass,
        positive_components,
    ) = _normalise_composition(composition_wt_percent)
    one_oxygen, cations = _fractions(formula_moles)
    # These capacity fits use the requested full composition, independent of
    # which oxides the melt pack can represent.
    log_cs2, log_cs6 = _capacity_logs(one_oxygen, T)
    notices: list[SulfurNotice] = []
    if pressure_assumed:
        notices.append(_notice(
            "pressure-assumed-calibration-depends",
            "total_pressure_bar was not declared; 1 bar is used for the calculation, "
            "so pressure-calibration validity DEPENDS on total_pressure_bar",
            model="Boulliung-Wood-2023-capacities-and-Smythe-2017-SCSS",
            axis="total_pressure_bar", value=pressure, interval=(1.0, 1.0),
        ))
    _out_of_range(
        notices, code="capacity-temperature-outside-calibration",
        model="Boulliung-Wood-2023-Eq-7-and-Eq-9", axis="temperature_K", value=T,
        lower=1473.0, upper=1773.0, unit="K",
    )
    for model, bounds in (
        ("Boulliung-Wood-2023-Eq-7", {
            "SiO2": (39.9, 61.6), "FeO": (0.0, 16.9), "CaO": (4.1, 22.3),
            "TiO2": (0.0, 8.34), "Na2O": (0.13, 7.77),
        }),
        ("Boulliung-Wood-2023-Eq-9", {
            "SiO2": (39.9, 73.2), "FeO": (0.0, 16.9), "CaO": (1.0, 22.3),
            "TiO2": (0.0, 8.34), "Na2O": (0.0, 7.77), "K2O": (0.0, 8.6),
            "MgO": (0.3, 17.4), "MnO": (0.0, 2.45), "Al2O3": (10.9, 22.9),
        }),
    ):
        for oxide, (lo, hi) in bounds.items():
            _out_of_range(
                notices, code="capacity-composition-outside-calibration",
                model=model, axis=f"{oxide}_wt_percent", value=oxide_wt.get(oxide, 0.0),
                lower=lo, upper=hi, unit="wt%",
            )
    for oxide in ("P2O5", "Cr2O3", "NiO", "CoO"):
        value = oxide_wt.get(oxide, 0.0)
        if value > 0.0:
            notices.append(_notice(
                "capacity-composition-component-outside-calibration",
                f"{oxide} is not represented in the Boulliung-Wood 2023 capacity fits",
                model="Boulliung-Wood-2023-Eq-7-and-Eq-9", axis=f"{oxide}_wt_percent",
                value=value, interval=(0.0, 0.0), distance=value,
                distance_unit="wt%",
            ))
    _out_of_range(
        notices, code="scss-temperature-outside-calibration",
        model="Smythe-2017-Eq-11", axis="temperature_K", value=T,
        lower=1423.0, upper=2433.0, unit="K",
    )
    _out_of_range(
        notices, code="scss-composition-outside-calibration",
        model="Smythe-2017-Eq-11", axis="FeO_wt_percent",
        value=oxide_wt.get("FeO", 0.0), lower=0.3, upper=40.1, unit="wt%",
    )
    if pressure < 1.0:
        decades = math.log10(1.0 / pressure)
        for model in ("Boulliung-Wood-2023-capacities", "Smythe-2017-SCSS"):
            notices.append(_notice(
                "pressure-below-calibration", "model calibrated at atmospheric pressure",
                model=model, axis="total_pressure_bar", value=pressure,
                interval=(1.0, 1.0), distance=decades, distance_unit="decades below 1 bar",
            ))
    elif pressure > 1.0:
        notices.append(_notice(
            "capacity-pressure-outside-calibration",
            "Boulliung-Wood 2023 capacities were calibrated at atmospheric pressure",
            model="Boulliung-Wood-2023-capacities", axis="total_pressure_bar", value=pressure,
            interval=(1.0, 1.0), distance=math.log10(pressure),
            distance_unit="decades above 1 bar",
        ))
    if pressure > 240000.0:
        notices.append(_notice(
            "scss-pressure-outside-calibration", "Smythe SCSS data extend to 24 GPa",
            model="Smythe-2017-Eq-11", axis="total_pressure_bar", value=pressure,
            interval=(1.0, 240000.0), distance=pressure - 240000.0,
            distance_unit="bar above 24 GPa",
        ))

    if sulfide_liquid_composition is None:
        active_sulfide_liquid = {"Fe": 0.5, "S": 0.5}
    else:
        active_sulfide_liquid = {}
        for key, value in sulfide_liquid_composition.items():
            if not is_declared_real_scalar(value, allow_numeric_str=True):
                raise ValueError(
                    "sulfide liquid composition values must be numeric"
                )
            active_sulfide_liquid[str(key)] = float(value)
    if sulfide_liquid_composition is None:
        notices.append(_notice(
            "default-pure-FeS-matte", "sulfide-liquid composition defaults to stoichiometric FeS",
            model="Smythe-2017-Eq-11",
        ))
    allowed_sulfide_liquid = {"Fe", "Ni", "Cu", "S", "P", "C"}
    if not active_sulfide_liquid or set(active_sulfide_liquid) - allowed_sulfide_liquid:
        raise ValueError("sulfide-liquid composition must use Fe, Ni, Cu, S, and optionally P and C")
    if any(not math.isfinite(v) or v < 0.0 for v in active_sulfide_liquid.values()):
        raise ValueError("sulfide-liquid mole fractions must be finite and nonnegative")
    liquid_total = math.fsum(active_sulfide_liquid.values())
    if not math.isclose(liquid_total, 1.0, rel_tol=0.0, abs_tol=1.0e-6):
        raise ValueError("sulfide-liquid mole fractions must sum to one")
    metal_total = math.fsum(active_sulfide_liquid.get(name, 0.0) for name in ("Fe", "Ni", "Cu"))
    x_fes = active_sulfide_liquid.get("Fe", 0.0) / metal_total if metal_total > 0.0 else 0.0
    stoichiometric_s = active_sulfide_liquid.get("Fe", 0.0) + active_sulfide_liquid.get("Ni", 0.0) + 0.5 * active_sulfide_liquid.get("Cu", 0.0)
    if stoichiometric_s > 0.0:
        s_to_stoichiometric_matte = active_sulfide_liquid.get("S", 0.0) / stoichiometric_s
        if s_to_stoichiometric_matte < 1.0:
            notices.append(_notice(
                "metal-rich-sulfide-liquid-outside-smythe-calibration",
                "sulfur-poor metal-rich liquid is outside the FeS-NiS-CuS0.5 matte calibration; aFeS still uses Fe/(Fe+Ni+Cu)",
                model="Smythe-2017-Eq-11", axis="matte_S_to_stoichiometric_sulfide_ratio",
                value=s_to_stoichiometric_matte, interval=(1.0, 1.0),
                distance=1.0 - s_to_stoichiometric_matte,
                distance_unit="ratio below stoichiometric matte",
            ))
    for element in ("P", "C"):
        value = active_sulfide_liquid.get(element, 0.0)
        if value > 0.0:
            notices.append(_notice(
                "sulfide-liquid-component-outside-smythe-calibration",
                f"{element} is outside the FeS-NiS-CuS0.5 matte calibration and is omitted from aFeS",
                model="Smythe-2017-Eq-11", axis=f"matte_{element}_mole_fraction",
                value=value, interval=(0.0, 0.0), distance=value,
                distance_unit="mole fraction",
            ))
    if x_fes <= 0.0:
        notices.append(_notice(
            "sulfide-liquid-has-no-Fe", "Smythe SCSS requires a positive FeS component",
            model="Smythe-2017-Eq-11",
        ))
    elif any(active_sulfide_liquid.get(name, 0.0) > 0.0 for name in ("Ni", "Cu")):
        notices.append(_notice(
            "ideal-matte-activity", "non-ideal matte interactions are not included; aFeS is XFeS",
            model="Smythe-2017-Eq-11",
        ))

    melt_result, a_feo, melt_error = _melt_activities(formula_moles, T, melt_pack)
    if melt_error is not None:
        notices.append(_notice(
            "melt-activity-unavailable",
            "openimcc could not evaluate FeO activity: " + melt_error,
            model="openimcc-melt-pack", axis="FeO_activity",
        ))
    elif melt_result is not None:
        for melt_notice in melt_result.labels.notices:
            code = _melt_notice_forward_code(melt_notice)
            if code is not None:
                notices.append(_notice(
                    code, melt_notice, model="openimcc-melt-pack",
                ))
    supported_moles = set(melt_result.parent_oxides) if melt_result is not None else set()
    omitted = sorted(
        name for name in positive_components if name not in supported_moles
    )
    if omitted:
        notices.append(_notice(
            "oxide-omitted-from-melt-pack",
            "the supplied melt pack does not represent: " + ", ".join(omitted),
            model="openimcc-melt-pack", axis="oxide_composition",
        ))
    omitted_from_successful_solve = bool(omitted) and melt_result is not None
    if omitted_from_successful_solve and melt_error is None:
        notices.append(_notice(
            "melt-activity-unavailable",
            "openimcc could not evaluate FeO activity for the full composition because the melt solve omitted: "
            + ", ".join(omitted),
            model="openimcc-melt-pack", axis="FeO_activity",
        ))

    scss = None
    oneill2021_scss = None
    ideal_a_feo = cations.get("Fe", 0.0)
    if x_fes > 0.0 and ideal_a_feo > 0.0:
        # Smythe et al. (2017), Eq. 11/Table 2, uses its ideal single-cation
        # FeO activity assumption in the regression. The openimcc activity is
        # reserved for the independent O'Neill thermodynamic cross-check.
        try:
            scss = _scss_smythe(cations, T, pressure, x_fes, ideal_a_feo)
        except OverflowError:
            scss = None
        if scss is not None and (not math.isfinite(scss) or scss <= 0.0):
            scss = None
        if scss is None:
            notices.append(_notice(
                "scss-unavailable",
                "Smythe SCSS is outside the representable floating-point range",
                model="Smythe-2017-Eq-11", axis="scss_ppm",
            ))
        # Smythe uses the full-composition cation fractions; only O'Neill
        # requires the melt-pack FeO activity.
        if (
            melt_pack is not None and a_feo is not None and a_feo > 0.0
            and not omitted_from_successful_solve
        ):
            # Premise: O'Neill (2021), Eq. (10.43), gives ln[S]SCSS =
            # ΔG°FeO-FeS/(RT) + ln(CS2) - ln(aFeO) + ln(aFeS); the sulfur
            # capacity comes from Boulliung & Wood (2023), Eq. 7. The 1-bar
            # thermodynamic term and pressure coefficient follow Smythe et al.
            # (2017), Eq. 12; ideal matte activity gives aFeS = XFeS.
            # Algebra: +4 converts log10(wt% S) capacity to log10(ppm S);
            # add the log activities and ΔG°/RT terms, then exponentiate.
            # Units: T is K; 269.40 has units K/GPa and pressure*1e-4 is GPa.
            # Log terms use the ppm-normalized concentration convention, so the
            # exponent is dimensionless and the result is ppm S.
            # Sanity: the negative pressure term lowers SCSS as pressure rises.
            try:
                c2_ppm = 10.0 ** (log_cs2 + 4.0)
            except OverflowError:
                # Preserve the direct multiply-then-log path in its domain;
                # only use the log identity when the intermediate C2 value
                # cannot be represented.
                ln_c2_ppm = (log_cs2 + 4.0) * _LN10
            else:
                ln_c2_ppm = (
                    math.log(c2_ppm)
                    if c2_ppm > 0.0
                    else (log_cs2 + 4.0) * _LN10
                )
            try:
                ln_delta_g_over_rt = 14695.0 / T - 9.656 + 1.02 * math.log(T)
                oneill2021_scss = math.exp(
                    ln_delta_g_over_rt + ln_c2_ppm
                    + math.log(x_fes) - math.log(a_feo)
                    - 269.40 * (pressure * 1.0e-4) / T
                )
                if not math.isfinite(oneill2021_scss) or oneill2021_scss <= 0.0:
                    raise ValueError("O'Neill SCSS is not finite and positive")
            except (OverflowError, ValueError) as exc:
                oneill2021_scss = None
                notices.append(_notice(
                    "oneill-scss-unavailable",
                    "O'Neill 2021 SCSS is outside the finite positive float range: "
                    + f"{type(exc).__name__}: {exc}",
                    model="ONeill-2021-Eq-10.43",
                    axis="scss_ppm",
                ))
    else:
        notices.append(_notice(
            "scss-unavailable", "SCSS requires positive FeO mole fraction and FeS in the matte",
            model="Smythe-2017-Eq-11", axis="aFeO_or_XFeS",
        ))

    supplied_s = sum(v is not None for v in (
        log10_fS2, total_s_ppm, total_s_mol_per_mol_melt
    ))
    log_fs2 = None if log10_fS2 is None else float(log10_fS2)
    if total_s_ppm is not None and total_s_mol_per_mol_melt is not None:
        notices.append(_notice(
            "sulfur-input-conflict", "supply total sulfur in only one unit",
            axis="sulfur_input",
        ))
        supplied_s = 2
    elif supplied_s == 0:
        notices.append(_notice(
            "sulfur-input-missing", "supply log10_fS2 or one total sulfur value; no S numbers returned",
            axis="sulfur_input",
        ))
    elif supplied_s > 1:
        notices.append(_notice(
            "sulfur-input-conflict", "supply exactly one of log10_fS2 or total sulfur",
            axis="sulfur_input",
        ))

    input_total_ppm: float | None = None
    if total_s_ppm is not None:
        input_total_ppm = float(total_s_ppm)
    elif total_s_mol_per_mol_melt is not None:
        input_mol = float(total_s_mol_per_mol_melt)
        if not math.isfinite(input_mol) or input_mol < 0.0:
            raise ValueError("total_s_mol_per_mol_melt must be finite and nonnegative")
        input_total_ppm = (
            input_mol * MOLAR_MASS_G_MOL["S"] / mean_molar_mass * 1.0e6
        )
    if input_total_ppm is not None and (
        not math.isfinite(input_total_ppm) or input_total_ppm < 0.0
    ):
        raise ValueError("total sulfur must be finite and nonnegative")

    oxygen_source = "caller-supplied"
    if log10_fO2 is None:
        oxygen_source = "openimcc-intrinsic-oxygen-balance"
    log_fo2 = None if log10_fO2 is None else float(log10_fO2)
    sulfur_fields_available = supplied_s == 1
    if log_fo2 is None:
        try:
            if omitted_from_successful_solve:
                raise ValueError(
                    "intrinsic oxygen balance requires melt activities for the full composition"
                )
            from openimcc.gas import (
                evaluate_gas_oxygen_balance,
                load_gas_datapack,
            )

            gas_pack = load_gas_datapack() if gas_datapack is None else gas_datapack
            if log_fo2 is None and log_fs2 is not None:
                activities = _gas_activity_map(melt_result, log_fs2)
                p_o2, _gas_result, _diagnostics = evaluate_gas_oxygen_balance(
                    activities, T, gas_pack, allow_extrapolation=True,
                )
                log_fo2 = math.log10(p_o2)
            elif log_fo2 is None and sulfur_fields_available:
                # For a total-S input, invert fS2 at each openimcc oxygen root.
                # The outer scalar root enforces the supplied melt inventory;
                # each inner evaluation is the existing gas oxygen-balance path.
                target_ppm = input_total_ppm or 0.0
                target_wt = target_ppm / 1.0e4
                if target_ppm == 0.0:
                    log_fs2 = -300.0
                    activities = _gas_activity_map(melt_result, None)
                    p_o2, _gas_result, _diagnostics = evaluate_gas_oxygen_balance(
                        activities, T, gas_pack, allow_extrapolation=True,
                    )
                    log_fo2 = math.log10(p_o2)
                else:
                    from scipy.optimize import brentq

                    target_log_ppm = math.log10(target_ppm)

                    def at_log_fs2(candidate: float) -> tuple[float, float]:
                        activities = _gas_activity_map(melt_result, candidate)
                        p_o2, _gas_result, _diagnostics = evaluate_gas_oxygen_balance(
                            activities, T, gas_pack, allow_extrapolation=True,
                        )
                        candidate_fo2 = math.log10(p_o2)
                        l2 = log_cs2 + 0.5 * (candidate - candidate_fo2)
                        l6 = log_cs6 + 0.5 * candidate + 1.5 * candidate_fo2
                        candidate_log_ppm = _log10_sum((l2 + 4.0, l6 + 4.0))
                        if target_wt == 0.0:
                            return candidate_log_ppm - target_log_ppm, candidate_fo2
                        try:
                            candidate_ppm = 10.0**candidate_log_ppm
                        except OverflowError:
                            return 1.0, candidate_fo2
                        return candidate_ppm - target_ppm, candidate_fo2

                    nodes = (-50.0, -35.0, -25.0, -15.0, -10.0, -5.0, 0.0, 5.0)
                    prior_x = nodes[0]
                    prior_y, _ = at_log_fs2(prior_x)
                    bracket = None
                    for candidate in nodes[1:]:
                        value, _ = at_log_fs2(candidate)
                        if prior_y == 0.0 or prior_y * value < 0.0:
                            bracket = (prior_x, candidate)
                            break
                        prior_x, prior_y = candidate, value
                    if bracket is None:
                        raise ValueError("total sulfur is not bracketed by the oxygen-balance model")
                    log_fs2 = brentq(lambda x: at_log_fs2(x)[0], *bracket, xtol=1.0e-8)
                    _residual, log_fo2 = at_log_fs2(log_fs2)
                    if scss is not None:
                        # The all-dissolved root is valid only below S_max.
                        # Once it is above that limit, saturation fixes fS2 as
                        # a function of fO2. Re-solve the gas oxygen balance
                        # on that relation so the returned fugacity pair
                        # satisfies both equations. The capacity ratio and
                        # therefore S_max still depend on the resulting fO2.
                        log_ratio = log_cs6 - log_cs2 + 2.0 * log_fo2
                        log_scss = math.log10(scss)
                        log_max_total_ppm = _log10_sum((
                            log_scss, log_scss + log_ratio,
                        ))
                        if _above_log_ceiling(target_ppm, log_max_total_ppm):
                            def oxygen_residual_at_saturation(
                                candidate_fo2: float,
                            ) -> float:
                                candidate_fs2 = candidate_fo2 + 2.0 * (
                                    log_scss - 4.0 - log_cs2
                                )
                                activities = _gas_activity_map(
                                    melt_result, candidate_fs2,
                                )
                                p_o2, _gas_result, _diagnostics = (
                                    evaluate_gas_oxygen_balance(
                                        activities, T, gas_pack,
                                        allow_extrapolation=True,
                                    )
                                )
                                return candidate_fo2 - math.log10(p_o2)

                            prior_x = nodes[0]
                            prior_y = oxygen_residual_at_saturation(prior_x)
                            bracket = None
                            for candidate in nodes[1:]:
                                value = oxygen_residual_at_saturation(candidate)
                                if prior_y == 0.0 or prior_y * value < 0.0:
                                    bracket = (prior_x, candidate)
                                    break
                                prior_x, prior_y = candidate, value
                            if bracket is None:
                                raise ValueError(
                                    "saturated sulfur fugacity has no bracketed "
                                    "oxygen-balance root"
                                )
                            log_fo2 = brentq(
                                oxygen_residual_at_saturation,
                                *bracket,
                                xtol=1.0e-10,
                            )
                            log_fs2 = log_fo2 + 2.0 * (
                                log_scss - 4.0 - log_cs2
                            )
            elif log_fo2 is None:
                # Even when sulfur input is absent or conflicting, honor the
                # optional-fO2 contract and expose the intrinsic oxygen root.
                activities = _gas_activity_map(melt_result, None)
                p_o2, _gas_result, _diagnostics = evaluate_gas_oxygen_balance(
                    activities, T, gas_pack, allow_extrapolation=True,
                )
                log_fo2 = math.log10(p_o2)
        except (ImccRefusal, ValueError, ArithmeticError, RuntimeError) as exc:
            notices.append(_notice(
                "oxygen-balance-unavailable",
                "openimcc could not determine the requested gas state: "
                + f"{type(exc).__name__}: {exc}",
                model="openimcc-gas-oxygen-balance", axis="log10_fO2",
            ))
            if log10_fO2 is None:
                log_fo2 = None

    if log_fo2 is None and log10_fO2 is not None:
        log_fo2 = float(log10_fO2)

    if log_fo2 is not None and log_fs2 is None and sulfur_fields_available:
        # The two capacity concentrations are both proportional to sqrt(fS2).
        # Sum their coefficients, then solve the total-S equation in closed form.
        target_ppm = input_total_ppm or 0.0
        if target_ppm == 0.0:
            log_fs2 = -300.0
        else:
            log_a2 = log_cs2 - 0.5 * log_fo2
            log_a6 = log_cs6 + 1.5 * log_fo2
            log_a = _log10_sum((log_a2, log_a6))
            target_wt = target_ppm / 1.0e4
            log_target_wt = (
                math.log10(target_wt)
                if target_wt > 0.0
                else math.log10(target_ppm) - 4.0
            )
            log_fs2 = 2.0 * (log_target_wt - log_a)

    if (
        log10_fS2 is None
        and input_total_ppm is not None
        and sulfur_fields_available
        and log_fs2 is not None
    ):
        notices.append(_notice(
            "imcc_sulfur_parent_domain_notice",
            "S2 activity is derived from total sulfur and fO2 using the Boulliung-Wood 2023 Eq. 7 and Eq. 9 capacity fits; calibrated for dry silicate melts at 1473-1773 K and 1 atm. See capacity temperature, pressure, composition, and component notices for departures from the fitted domain.",
            model="Boulliung-Wood-2023-Eq-7-and-Eq-9",
            axis="temperature_K", value=T, interval=(1473.0, 1773.0),
        ))

    dissolved_s2 = dissolved_s6 = predicted_total = dissolved_total = None
    capacity_predicted_s2 = capacity_predicted_s6 = None
    dissolved_mol = excess_ppm = excess_s_mol = None
    saturation_state = None
    sulfur_prediction_available = True
    if sulfur_fields_available and log_fo2 is not None and log_fs2 is not None:
        try:
            capacity_predicted_s2, capacity_predicted_s6, predicted_total = _sulfur_split(
                log_cs2, log_cs6, log_fo2, log_fs2,
            )
        except OverflowError as exc:
            sulfur_prediction_available = False
            notices.append(_notice(
                "sulfur-capacity-unavailable",
                "openimcc could not represent the dissolved sulfur capacity: "
                + f"{type(exc).__name__}: {exc}",
                model="Boulliung-Wood-capacities",
                axis="capacity_predicted_total_S_ppm",
            ))
        if sulfur_prediction_available:
            dissolved_s2, dissolved_s6 = capacity_predicted_s2, capacity_predicted_s6
        if input_total_ppm is not None and sulfur_prediction_available:
            if scss is not None:
                # The capacity ratio r = S6+/S2- = (C6/C2) fO2^2 is
                # independent of fS2. At any fugacity total dissolved S is
                # S2-(1+r), so SCSS sets the maximum dissolved inventory to
                # S_max = SCSS(1+r). Above S_max, set fS2 to the value that
                # gives S2-=SCSS; this also gives S6+=r*SCSS and makes the
                # returned fugacity regenerate both reported species.
                log_ratio = log_cs6 - log_cs2 + 2.0 * log_fo2
                log_scss = math.log10(scss)
                log_max_total_ppm = _log10_sum((
                    log_scss, log_scss + log_ratio,
                ))
                if _above_log_ceiling(input_total_ppm, log_max_total_ppm):
                    max_total_ppm = 10.0**log_max_total_ppm
                    log_fs2 = log_fo2 + 2.0 * (log_scss - 4.0 - log_cs2)
                    capacity_predicted_s2, capacity_predicted_s6, predicted_total = _sulfur_split(
                        log_cs2, log_cs6, log_fo2, log_fs2,
                    )
                    dissolved_s2, dissolved_s6 = capacity_predicted_s2, capacity_predicted_s6
                    excess_ppm = input_total_ppm - max_total_ppm
                    saturation_state = "saturated"
                else:
                    excess_ppm = 0.0
                    saturation_state = "undersaturated"
            # Without an SCSS estimate, the capacity inversion is the only
            # available inventory model and no saturation/excess is inferred.
        elif scss is not None and sulfur_prediction_available:
            # A caller-supplied fS2 is a capacity prediction rather than a
            # closed inventory. SCSS caps only its predicted S2-; any S2-
            # capacity above that limit is a sulfide-liquid overrun.
            if dissolved_s2 >= scss:
                excess_ppm = dissolved_s2 - scss
                dissolved_s2 = scss
                saturation_state = "saturated"
            else:
                excess_ppm = 0.0
                saturation_state = "undersaturated"
        if sulfur_prediction_available:
            dissolved_total = dissolved_s2 + dissolved_s6
            dissolved_mol = (
                dissolved_total * 1.0e-6 * mean_molar_mass
                / MOLAR_MASS_G_MOL["S"]
            )
            excess_s_mol = (
                (excess_ppm or 0.0) * 1.0e-6 * mean_molar_mass
                / MOLAR_MASS_G_MOL["S"]
            )
        if sulfur_prediction_available and excess_ppm and excess_ppm > 0.0:
            notices.append(_notice(
                "sulfur-excess-reported-to-sulfide-liquid",
                "sulfur above the S2- SCSS-limited dissolved inventory is assigned to the caller's sulfide-liquid composition",
                model="Smythe-2017-SCSS", axis="excess_s_ppm", value=excess_ppm,
            ))
        if (
            sulfur_prediction_available and scss is not None
            and dissolved_s6 > dissolved_s2
        ):
            notices.append(_notice(
                "sulfate-saturation-and-so2-degassing-not-modelled",
                "dissolved S6+ exceeds S2-; sulfate saturation (including anhydrite) and SO2 degassing are not modelled",
                model="Boulliung-Wood-2023-Eq-9", axis="dissolved_S6_to_S2_ratio",
                value=dissolved_s6 / dissolved_s2 if dissolved_s2 > 0.0 else math.inf,
            ))
        if (
            log10_fS2 is not None and input_total_ppm is None
            and excess_ppm and excess_ppm > 0.0
        ):
            notices.append(_notice(
                "matte-excess-is-capacity-overrun",
                "with caller-supplied fS2, sulfide excess is the S2- capacity prediction above SCSS, not a bulk-inventory balance",
                model="Boulliung-Wood-2023-Eq-7-plus-Smythe-2017-SCSS",
            ))
        for model, value, maximum in (
            ("Boulliung-Wood-2023-Eq-7", capacity_predicted_s2, 3500.0),
            ("Boulliung-Wood-2023-Eq-9", capacity_predicted_s6, 4090.0),
        ):
            if value is not None and value > maximum:
                notices.append(_notice(
                    "capacity-prediction-above-calibrated-maximum",
                    f"unconstrained capacity-predicted dissolved sulfur exceeds the largest reported {model} calibration value; SCSS is applied separately",
                    model=model, axis="capacity_predicted_S_ppm", value=value,
                    interval=(0.0, maximum), distance=value - maximum, distance_unit="ppm",
                ))

    comparison_sulfide_capacity = None
    comparison_s2 = None
    comparison_s6 = None
    if log_fo2 is not None and log_fs2 is not None:
        # O'Neill & Mavrogenes (2002) sulfide-capacity form at 1400 C. The
        # published basis is cation fractions and ppm S; Smythe et al. (2017),
        # Eq. 12/Table 2 supplies the printed A_M values. Do not extrapolate
        # this one-temperature comparison model to other process temperatures.
        if abs(T - 1673.0) <= 0.5:
            coeff = {
                "Si": -27561.0, "Ti": -11220.0, "Al": -18450.0,
                "Mg": -13970.0, "Ca": -7831.0, "Fe": -34274.0,
                "Na": -13247.0, "K": -29015.0, "H": -17495.0,
            }
            ln_c = 9.087 + math.fsum(coeff[k] * cations.get(k, 0.0) for k in coeff) / T
            ln_c += 116568.0 * cations.get("Si", 0.0) * cations.get("Fe", 0.0) / T
            comparison_sulfide_capacity = ln_c / _LN10
            comparison_s2 = math.exp(ln_c + 0.5 * _LN10 * (log_fs2 - log_fo2))
        else:
            notices.append(_notice(
                "om2002-temperature-outside-calibration",
                "the O'Neill and Mavrogenes sulfide comparison is limited to 1400 C",
                model="ONeill-Mavrogenes-2002", axis="temperature_K", value=T,
                interval=(1673.0, 1673.0), distance=abs(T - 1673.0), distance_unit="K",
            ))
        _out_of_range(
            notices, code="om2022-temperature-outside-calibration",
            model="ONeill-Mavrogenes-2022", axis="temperature_K", value=T,
            lower=1473.0, upper=1773.0, unit="K",
        )
        try:
            from openimcc.gas import load_gas_datapack

            gas_pack = load_gas_datapack() if gas_datapack is None else gas_datapack
            log_so3 = _log_fso3(log_fo2, log_fs2, T, gas_pack)
            cations_om = dict(cations)
            fe2_fraction = 1.0 if fe3_fraction is None else 1.0 - float(fe3_fraction)
            cations_om["Fe"] = cations_om.get("Fe", 0.0) * fe2_fraction
            if fe3_fraction is None:
                notices.append(_notice(
                    "om2022-fe3-assumed-zero",
                    "O'Neill and Mavrogenes (2022) sulfate capacity assumes all iron is Fe2+ unless fe3_fraction is supplied",
                    model="ONeill-Mavrogenes-2022", axis="Fe3_fraction", value=0.0,
                    interval=(0.0, 1.0),
                ))
            ln_c6 = -8.02 + (
                21100.0 + 44000.0 * cations_om.get("Na", 0.0)
                + 18700.0 * cations_om.get("Mg", 0.0)
                + 4300.0 * cations_om.get("Al", 0.0)
                + 44200.0 * cations_om.get("K", 0.0)
                + 35600.0 * cations_om.get("Ca", 0.0)
                + 12600.0 * cations_om.get("Mn", 0.0)
                + 16500.0 * cations_om.get("Fe", 0.0)
            ) / T
            comparison_s6 = math.exp(ln_c6 + _LN10 * log_so3)
            if not math.isfinite(comparison_s6) or comparison_s6 <= 0.0:
                comparison_s6 = None
                raise ValueError(
                    "O'Neill and Mavrogenes sulfate comparison is outside the "
                    "finite positive float range"
                )
        except (ImccRefusal, ValueError, ArithmeticError) as exc:
            comparison_s6 = None
            notices.append(_notice(
                "om2022-comparison-unavailable",
                "could not calculate the O'Neill and Mavrogenes sulfate comparison: "
                + f"{type(exc).__name__}: {exc}",
                model="ONeill-Mavrogenes-2022", axis="fSO3",
            ))

    if fe3_fraction is not None:
        notices.append(_notice(
            "fe3-fraction-only-affects-comparison",
            "fe3_fraction is used only by the O'Neill and Mavrogenes (2022) sulfate comparison",
            model="ONeill-Mavrogenes-2022", axis="Fe3_fraction", value=float(fe3_fraction),
        ))
    notices.extend((
        _notice(
            "metal-silicate-partition-not-modelled",
            "metal-silicate sulfur partitioning is not modelled; sulfide-saturated "
            "excess is assigned to the caller's Fe-Ni-S-P-C liquid without calculating its composition",
        ),
        _notice("cos-h2s-not-in-gas-tables", "COS and H2S gas species are not in the openimcc gas tables"),
    ))
    if log10_fS2 is not None:
        notices.append(_notice(
            "reduced-gas-fugacity-is-caller-input",
            "reduced-gas coupling is represented only through caller-supplied fS2",
        ))

    return SulfurResult(
        T, pressure, log_fo2, log_fs2, oxygen_source,
        log_cs2 if sulfur_fields_available else None,
        log_cs6 if sulfur_fields_available else None,
        predicted_total,
        dissolved_s2, dissolved_s6, dissolved_total, dissolved_mol,
        scss if sulfur_fields_available else None,
        oneill2021_scss if sulfur_fields_available else None,
        x_fes if sulfur_fields_available else None,
        saturation_state,
        excess_ppm, excess_s_mol,
        SulfurComparisonBand(
            comparison_sulfide_capacity if sulfur_fields_available else None,
            comparison_s2 if sulfur_fields_available else None,
            comparison_s6 if sulfur_fields_available else None,
        ),
        tuple(notices),
        pack_row_participation=(
            tuple(getattr(melt_result, "pack_row_participation", ()))
            if melt_result is not None
            else ()
        ),
    )
