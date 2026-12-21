"""Typed authority records for liquid-oxide reference standards."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from functools import lru_cache
from types import MappingProxyType
from typing import TYPE_CHECKING, Literal, Mapping

from openimcc._frozen import _reject_reinitialization

if TYPE_CHECKING:
    from openimcc.profiles import Profile


class LiquidReferenceAuthority(str, Enum):
    CERTIFIED = "certified"
    CORROBORATED_CALCULATION = "corroborated_calculation"
    EXTRAPOLATED = "extrapolated"


@dataclass(frozen=True)
class EvidenceReference:
    author: str
    year: int
    basis: str
    composition_scope: Mapping[str, tuple[float, float]] | None = None
    doi: tuple[str, ...] | None = None
    locator: str | None = None

    def __post_init__(self) -> None:
        if self.composition_scope is not None:
            object.__setattr__(self, "composition_scope", MappingProxyType(dict(self.composition_scope)))


@_reject_reinitialization
@dataclass(frozen=True)
class AuthorityWindow:
    authority: LiquidReferenceAuthority
    T_K: tuple[float, float]
    band_value: float | None
    band_unit: str | None
    evidence_ref: tuple[EvidenceReference, ...]

    def __post_init__(self) -> None:
        if not isinstance(self.authority, LiquidReferenceAuthority):
            raise ValueError(f"unknown liquid-reference authority: {self.authority!r}")
        low, high = self.T_K
        if low < 0 or high < low:
            raise ValueError("invalid authority temperature window")
        if (self.band_value is None) != (self.band_unit is None):
            raise ValueError("band value and unit must both be present or both absent")
        if self.band_value is not None and self.band_value < 0:
            raise ValueError("uncertainty band must be non-negative")


@_reject_reinitialization
@dataclass(frozen=True)
class LiquidReferenceRecord:
    species: str
    authority: LiquidReferenceAuthority
    certified_T_K: tuple[float, float] | None
    band_value: float | None
    band_unit: str | None
    evidence_ref: tuple[EvidenceReference, ...]
    source_ids: tuple[str, ...]
    additional_windows: tuple[AuthorityWindow, ...] = ()

    def __post_init__(self) -> None:
        if not isinstance(self.authority, LiquidReferenceAuthority):
            raise ValueError(f"unknown liquid-reference authority: {self.authority!r}")
        if (self.band_value is None) != (self.band_unit is None):
            raise ValueError("band value and unit must both be present or both absent")
        if self.certified_T_K is not None:
            low, high = self.certified_T_K
            if low < 0 or high < low:
                raise ValueError("invalid certified temperature window")
        if self.band_value is not None and self.band_value < 0:
            raise ValueError("uncertainty band must be non-negative")
        windows = sorted(
            ([self.certified_T_K] if self.certified_T_K is not None else [])
            + [window.T_K for window in self.additional_windows]
        )
        for previous, current in zip(windows, windows[1:]):
            if current[0] < previous[1]:
                raise ValueError("authority temperature windows overlap")


@dataclass(frozen=True)
class CertificationStatus:
    species: str
    authority: LiquidReferenceAuthority
    certified_T_K: tuple[float, float] | None
    band_value: float | None
    band_unit: str | None
    evidence_ref: tuple[EvidenceReference, ...]
    composition_scope: Mapping[str, tuple[float, float]] | None
    scope_applied: bool
    reason: str
    in_composition_scope: bool | None = None

    def __post_init__(self) -> None:
        if self.composition_scope is not None:
            object.__setattr__(self, "composition_scope", MappingProxyType(dict(self.composition_scope)))


@dataclass(frozen=True)
class FeOLiquidStandard:
    """The FeO(l) standard selected by a profile and its source identity."""

    standard_id: str
    source_citations: tuple[EvidenceReference, ...]
    certified_T_K: tuple[float, float]
    condensate_table_digest: str


@dataclass(frozen=True)
class FeOLiquidStandardOffset:
    """A profile-minus-Fe-019 FeO(l) Gibbs offset and its authority label."""

    value_J_per_mol: float
    authority: Literal["anchored", "extrapolated"]


def _e(
    author: str,
    year: int,
    basis: str,
    scope=None,
    *,
    doi: tuple[str, ...] | None = None,
    locator: str | None = None,
) -> EvidenceReference:
    return EvidenceReference(author, year, basis, scope, doi, locator)


_RECORDS = (
    # Window bands multiply the largest Gibbs departure (kJ/mol) by the
    # worst Si3 pressure sensitivity (0.0688 dex/kJ): 0.627 * 0.0688 =
    # 0.0431 dex, rounded to 0.05 for 1200-1500 K; 0.748 * 0.0688 =
    # 0.0515 dex, rounded to 0.06 for 1800-3000 K. The lower extension uses
    # the 2.6 kJ/mol stress cap: 2.6 * 0.0688 = 0.179 dex, rounded to 0.18;
    # this is a stress bound, not a confidence interval. pO2 sensitivity is
    # smaller than the Si3 worst case. The measured amorphous-silica enthalpy
    # window begins conservatively above the 1480 K glass transition.
    LiquidReferenceRecord("SiO2(l)", LiquidReferenceAuthority.CERTIFIED, (1500, 1800), None, None,
        (_e("Richet, Bottinga, Denielou, Petitet & Tequi", 1982, "drop-calorimetry relative enthalpy of amorphous silica on the liquid side above its glass transition; agrees with the reference within 0.001 kJ/mol from 1500-1800 K", doi=('10.1016/0016-7037(82)90383-0',)),
         _e("Richet, Bottinga & Tequi", 1984, "measured SiO2 partial-molar Cp of 81.37 J/mol/K in sodium-silicate liquids by drop calorimetry from 900-1800 K; this is not pure-liquid SiO2 Cp", doi=('10.1111/j.1151-2916.1984.tb19155.x',))),
        source_ids=("SiO2-RBT84-CANDIDATE",),
        additional_windows=(AuthorityWindow(LiquidReferenceAuthority.CORROBORATED_CALCULATION, (1200, 1500), 0.05,
            "dex log10 pressure", (
                _e("Connolly", 2016, "metastable-liquid thermodynamic function within 0.627 kJ/mol of the reference from 1200-1500 K; calculated corroboration below the glass transition, not measurement", doi=('10.1002/2016JE005059',)),
            )),
         AuthorityWindow(LiquidReferenceAuthority.CORROBORATED_CALCULATION, (1800, 3000), 0.06,
            "dex log10 pressure", (
                _e("Connolly", 2016, "metastable-liquid thermodynamic function; calculated corroboration only, not measurement", doi=('10.1002/2016JE005059',)),
                _e("Gurvich (1991), as transcribed in NASA Glenn CEA", 2002, "liquid function agrees with the reference within 0.748 kJ/mol from 1800-3000 K; NASA/TP-2002-211556", locator='NASA/TP-2002-211556'),
            )),
         AuthorityWindow(LiquidReferenceAuthority.EXTRAPOLATED, (900, 1200), 0.18,
            "dex log10 pressure", (
                _e("JANAF O-038 and Connolly", 2016, "below the packaged row and outside Connolly's temperature range; ±0.18 dex is the 2.6 kJ/mol stress cap propagated at 0.0688 dex/kJ, not a confidence interval", doi=('10.18434/T42S31', '10.1002/2016JE005059'), locator="O-038"),
            )))),
    LiquidReferenceRecord("K2O(l)", LiquidReferenceAuthority.CERTIFIED, (1259, 1765), 0.13, "dex pO2",
        (_e("Plante", 1979, "measured potassium pressures; residual about -0.13 dex at 25-40 wt% K2O; about -0.38 dex at 12-20 wt% K2O", {"K2O_wt_pct": (25, 40)}, doi=('10.6028/NBS.SP.561v1',), locator="NBS Special Publication 561/1, pp. 265–281"),),
        source_ids=("K-012",),
        additional_windows=(AuthorityWindow(LiquidReferenceAuthority.EXTRAPOLATED, (1765, 2473), 0.33,
            "dex log10 pK", (
                _e("Plante", 1979, "measured potassium pressures; residual about -0.13 dex at 25-40 wt% K2O; about -0.38 dex at 12-20 wt% K2O", {"K2O_wt_pct": (25, 40)}, doi=('10.6028/NBS.SP.561v1',), locator="NBS Special Publication 561/1, pp. 265–281"),
                _e("McBride, Zehe & Gordon", 2002, "NASA Glenn CEA K2O(L) direct liquid card in NASA Glenn coefficients for calculating thermodynamic properties of individual species, NASA/TP-2002-211556, Appendix D; the card cites Gurvich (1982), so this is one Gurvich assessment route", locator="NASA/TP-2002-211556"),
                _e("Gurvich, Veyts, Medvedev et al.", 1982, "Thermodynamic properties of individual substances, 3rd ed., Vol. IV, Book 1 p. 377 and Book 2 p. 406, Moscow: Nauka; direct liquid assessment also transcribed in NASA Glenn CEA", locator="Vol. IV, Book 1 p. 377; Book 2 p. 406"),
                _e("Lamoreaux & Hildenbrand", 1984, "High-temperature vaporization behavior of oxides. I. Alkali metal binary oxides, Journal of Physical and Chemical Reference Data 13(1), 151–173, Table 2 p. 154; independent direct K2O(l) comparison. compilation bridge from NASA Glenn/Gurvich and LH84; envelope_dex=-0.15/+0.33 log10 pK is a source/construction spread, not a confidence interval or validated accuracy bound", doi=("10.1063/1.555706",), locator="Table 2 p. 154"),
            )),)),
    LiquidReferenceRecord("CaO(l)", LiquidReferenceAuthority.CERTIFIED, (1323, 2473), 0.07, "dex pO2",
        (_e("Alvares, Deffrennes, Pisch & Jakse", 2020, "molecular-dynamics calculation of melting and fusion enthalpy; corroborated by independent calculation, not measured; within 2.6 kJ/mol; no measured fusion datum exists", doi=('10.1063/1.5141841',)), _e("Menescardi, Ceresoli & Belmonte", 2024, "molecular-dynamics calculation of melting and fusion enthalpy; corroborated by independent calculation, not measured; within 2.6 kJ/mol; no measured fusion datum exists", doi=('10.1021/acs.jpcc.4c04752',))),
        source_ids=("Ca-028",)),
    # JANAF Mg-009 prints ±16.7 kJ/mol for fusion enthalpy and Tm=3105 K.
    # At 1323 K, δG=δΔH(1−T/Tm)=±9.58 kJ/mol (±9584 J/mol); for
    # MgO(l)=Mg(g)+½O2, Δlog10 pO2=2δG/(RT ln 10)=±0.757 dex, using
    # R=8.31446261815324 J mol⁻¹ K⁻¹. Store the outward-rounded cold-edge value
    # across the reviewed window; it is not a confidence interval, and no
    # band applies beyond that window.
    LiquidReferenceRecord("MgO(l)", LiquidReferenceAuthority.EXTRAPOLATED, None, None, None,
        (_e("JANAF Mg-009", 1998, "assumes fusion entropy; no primary pure-liquid fusion calorimetry or liquid-Cp series was found. DFT, molecular-dynamics, binary-liquidus and CALPHAD fusion values are listed conflicts and do not set a band", doi=('10.18434/T42S31',), locator="Mg-009"),),
        source_ids=("Mg-009",),
        additional_windows=(AuthorityWindow(LiquidReferenceAuthority.EXTRAPOLATED, (1323, 2473), 0.76,
            "dex pO2", (
                _e("JANAF Mg-009", 1998, "printed ±16.7 kJ/mol fusion-enthalpy uncertainty; δG=δΔH(1−T/Tm) with Tm=3105 K gives a ±0.76 dex pO2 cold-edge band on 1323–2473 K, not a confidence interval", doi=('10.18434/T42S31',), locator="Mg-009"),
            )),)),
    LiquidReferenceRecord("FeO(l)", LiquidReferenceAuthority.CERTIFIED, (1649.15, 1766.15), None, None,
        (_e("Darken & Gurry via Masson", 1965, "measured FeO liquid activity range", doi=('10.1021/ja01209a030', '10.1098/rspa.1965.0176')), _e("Hashimoto", 1983, "run 17c3-2 at 1973 K: free-evaporation residue retains 27.92 wt% FeO versus about 14 wt% predicted; kinetics included", locator='run 17c3-2')),
        source_ids=("DG46-MASSON65",)),
    # Premise: anchor each measured Cp continuation to shipped G at Tm=2327 K,
    # then compare G(T)=H-T*S with the shipped branch. For constant dCp,
    # dG=dCp[(T-Tm)-T ln(T/Tm)]; for Paradis' dCp=a+b(T-Tm),
    # dH=a(T-Tm)+b(T-Tm)^2/2 and dS=a ln(T/Tm)+b[(T-Tm)-Tm ln(T/Tm)].
    # Cp is J mol^-1 K^-1, b is J mol^-1 K^-2, and dG is J mol^-1
    # (divide by 1000 for kJ mol^-1); both forms give dG=0 at Tm.
    # Bands: max |dG| over each window times the worst row sensitivity,
    # 0.016616 dex per kJ/mol (Al2 pressure). Certified 2327-3000 K: the
    # Crochetet Cp continuation reaches 2.126 kJ/mol at 3000 K, and
    # 2.126 * 0.016616 = 0.0353 dex, rounded up to 0.036. Corroborated
    # 1801-2327 K: Paradis is the widest, at 2.550 kJ/mol at 1801 K, and
    # 2.550 * 0.016616 = 0.0424 dex, rounded up to 0.05. The Paradis 2.6 kJ/mol
    # root is at 1796.2 K; 1801 K is a conservative inclusive edge. Hallstedt's
    # independent liquid is +1.45 kJ/mol at 1800 K, inside both bounds.
    # Low-window envelope: 9.84 kJ/mol * 0.0166 dex/kJ (Al2) = 0.164 dex,
    # rounded up to 0.17; the corresponding worst pO2 band is 0.109 dex.
    # Above Crochetet's measured Cp endpoint, its continuation differs by at
    # most 2.13 kJ/mol through 3000 K; 2.13 * 0.016616 = 0.0354 dex,
    # rounded up to 0.036 for calculated corroboration.
    LiquidReferenceRecord("Al2O3(l)", LiquidReferenceAuthority.CERTIFIED, (2327, 2873), 0.036, "dex log10 pressure",
        (_e("JANAF Al-100/Al-101", 1998, "liquid from the 2327 K melting point; liquid enthalpy fit from 2500 K", doi=('10.18434/T42S31',), locator="Al-100/Al-101"),
         _e("Crochetet et al.", 2026, "aerodynamic-levitation drop calorimetry measured liquid Cp 168.6 +/- 9.6 J/mol/K over 2327-2873 K", doi=('10.1016/j.oceram.2026.101029',))),
        source_ids=("Al-100",),
        additional_windows=(AuthorityWindow(LiquidReferenceAuthority.CORROBORATED_CALCULATION, (1801, 2327), 0.05,
            "dex log10 pressure", (
                _e("Hallstedt", 1992, "independent CALPHAD liquid Al2O3 Gibbs energy that does not reuse the reference liquid Cp; within 1.5 kJ/mol of the reference at 1800-2327 K; corroborated by independent calculation, not measured", doi=('10.1111/j.1151-2916.1992.tb04216.x',)),
                _e("Paradis, Ishikawa, Saita & Yoda", 2004, "electrostatic levitation; liquid Cp estimated over 2120-2450 K assuming a constant hemispherical emissivity of 0.8, with a calculated fusion enthalpy of 109.0 kJ/mol; continued below 2120 K it stays within 2.6 kJ/mol of the reference down to 1801 K", doi=('10.1143/JJAP.43.1496',)),
                _e("Crochetet et al.", 2026, "liquid Cp measured above the melting point, continued below it, stays within 1.6 kJ/mol of the reference down to 1801 K", doi=('10.1016/j.oceram.2026.101029',)),
            )),
         AuthorityWindow(LiquidReferenceAuthority.CORROBORATED_CALCULATION, (2873, 3000), 0.036,
            "dex log10 pressure", (
                _e("JANAF Al-100/Al-101", 1998, "assessed liquid fit continued above the measured heat-capacity range", doi=('10.18434/T42S31',), locator="Al-100/Al-101"),
                _e("Crochetet et al.", 2026, "measured liquid Cp continued above 2873 K; calculated continuation differs from the reference by at most 2.13 kJ/mol through 3000 K", doi=('10.1016/j.oceram.2026.101029',)),
            )),
         AuthorityWindow(LiquidReferenceAuthority.EXTRAPOLATED, (1323, 1801), 0.17,
            "dex log10 pressure", (
                _e("Hallstedt", 1992, "CALPHAD liquid continued below its fitted range; the low-temperature continuations spread by up to 9.84 kJ/mol at 1323 K, so this band is a model envelope, not corroboration", doi=('10.1111/j.1151-2916.1992.tb04216.x',)),
                _e("Paradis, Ishikawa, Saita & Yoda", 2004, "measured-range Cp continued far below 2120 K; part of the model envelope", doi=('10.1143/JJAP.43.1496',)),
                _e("Crochetet et al.", 2026, "measured-range Cp continued far below 2327 K; part of the model envelope", doi=('10.1016/j.oceram.2026.101029',)),
                _e("Gurvich via NASA Glenn CEA", 2002, "liquid card from 2327 K continued downward; part of the model envelope; NASA/TP-2002-211556", locator='NASA/TP-2002-211556'),
            )),)),
    LiquidReferenceRecord("TiO2(l)", LiquidReferenceAuthority.EXTRAPOLATED, None, None, None,
        (_e("JANAF O-044", 1998, "estimated end-to-end: assumed fusion entropy 7.5 cal/mol/K by analogy with V2O4 and estimated liquid Cp 8 cal per g-atom; no measured pure-liquid data", doi=('10.18434/T42S31',), locator="O-044"),),
        source_ids=("O-044",),
        additional_windows=(AuthorityWindow(LiquidReferenceAuthority.EXTRAPOLATED, (2185, 2473), 0.11,
            "dex log10 pressure", (
                _e("Gurvich via NASA Glenn CEA", 2002, "versus JANAF O-044, the one-sided positive residual is +4.28 to +4.44 kJ/mol (+0.094 to +0.102 dex log10 pressure) on 2185–2473 K; part of a cross-assessment envelope, not a measurement or confidence interval; NASA/TP-2002-211556", locator='NASA/TP-2002-211556'),
                _e("Li & Ishigaki (Barin-derived)", 2002, "liquid Gibbs line differs from JANAF O-044 by +2.13 kJ/mol at 2185 K to −0.98 kJ/mol at 2473 K; included in the cross-assessment envelope, not a measurement", doi=('10.1016/S0022-0248(02)01438-0',)),
            )),)),
    # With no active Na2O sensitivity rows, use the stoichiometric stress
    # bound at 1300 K: q=1000/(R*T*ln(10))=0.04018 dex/kJ, so pO2 is at
    # most 2q*2.6=0.2089 dex; round outward to 0.21 (not a confidence band).
    LiquidReferenceRecord("Na2O(l)", LiquidReferenceAuthority.CORROBORATED_CALCULATION, (1405.2, 2473), 0.21, "dex log10 pressure",
        (_e("Richet, Bottinga & Tequi", 1984, "Na2O partial-molar Cp of 100.6 J/mol/K derived from sodium-silicate liquids, not pure-liquid Cp; measured only through 1800 K; continued from the fusion anchor over 1405.2-1800 K, it agrees with the reference within 0.21 kJ/mol; the 1800-2473 K corroboration rests on the Gurvich function, not on this measurement; calculated corroboration", doi=('10.1111/j.1151-2916.1984.tb19155.x',)),
         _e("Gurvich via NASA Glenn CEA", 2002, "assessed liquid Cp continuation agrees with the reference within 1.52 kJ/mol through 2473 K; calculated corroboration, not a measurement; NASA/TP-2002-211556", locator='NASA/TP-2002-211556'),
         _e("Chase", 1998, "JANAF Na-013 assessed liquid function and 1405.2 K fusion anchor; the table is not a measured pure-liquid Cp interval", doi=('10.18434/T42S31',), locator="Na-013"),
         _e("Smith et al.", 2017, "reports measured pure-Na2O fusion enthalpy 47.7 +/- 2.5 kJ/mol and melting point 1405.2 +/- 4 K", doi=('10.1016/j.jct.2017.04.003',))),
        source_ids=("Na2O-RBT84-CANDIDATE",),
        additional_windows=(AuthorityWindow(LiquidReferenceAuthority.EXTRAPOLATED, (1300, 1405.2), 0.21,
            "dex log10 pressure", (
                _e("JANAF Na-013", 1998, "supercooled liquid continuation below the measured 1405.2 K melting point; 0.21 dex is the stoichiometric 2.6 kJ/mol stress bound, not a confidence interval", doi=('10.18434/T42S31',), locator="Na-013"),
                _e("Smith et al.", 2017, "reports the pure-sample 1405.2 K melting point and 47.7 +/- 2.5 kJ/mol fusion enthalpy; no pure-liquid Cp interval is measured", doi=('10.1016/j.jct.2017.04.003',)),
            )),)),
)
_BY_SPECIES = MappingProxyType({record.species: record for record in _RECORDS})


def liquid_reference_records() -> tuple[LiquidReferenceRecord, ...]:
    """Return the immutable liquid-reference authority records."""
    return _RECORDS


def _contains(bounds: tuple[float, float] | None, T_K: float) -> bool:
    return bounds is not None and bounds[0] <= T_K <= bounds[1]


def liquid_reference_authority(
    species: str,
    T_K: float,
    composition: Mapping[str, float] | None = None,
    *,
    selected_source_id: str | None = None,
) -> CertificationStatus | None:
    """Resolve row-specific authority at T; window endpoints are inclusive.

    When a selected source id is supplied, authority is returned only for rows
    against which its evidence was assessed. A different source row has no
    authority claim from this record.
    """
    record = _BY_SPECIES.get(species)
    if record is None:
        raise KeyError(f"no liquid-reference authority record for {species!r}")
    if (
        selected_source_id is not None
        and selected_source_id not in record.source_ids
    ):
        return None
    authority = record.authority
    band_value, band_unit, evidence_ref = record.band_value, record.band_unit, record.evidence_ref
    reason = "source authority applies"
    active_window = None
    if not _contains(record.certified_T_K, T_K):
        active_window = next(
            (window for window in record.additional_windows if _contains(window.T_K, T_K)),
            None,
        )
    if active_window is not None:
        authority, band_value, band_unit, evidence_ref = (
            active_window.authority, active_window.band_value,
            active_window.band_unit, active_window.evidence_ref,
        )
    active_T_K = active_window.T_K if active_window else record.certified_T_K
    scope = evidence_ref[0].composition_scope if evidence_ref else None
    in_window = _contains(active_T_K, T_K)
    scope_applied = False
    in_composition_scope = None
    if authority is not LiquidReferenceAuthority.EXTRAPOLATED and not in_window:
        # A window's band applies only inside that window.
        authority, reason = LiquidReferenceAuthority.EXTRAPOLATED, "outside certified temperature window"
        band_value = band_unit = None
    elif scope and composition is not None:
        scope_applied = True
        key, (low, high) = next(iter(scope.items()))
        value = composition.get(key)
        in_composition_scope = value is not None and low <= value <= high
        if not in_composition_scope:
            reason = "outside evidence composition scope; scored with notice"
    elif scope:
        reason = "temperature window applies; composition scope not evaluated"
    return CertificationStatus(record.species, authority, active_T_K,
        band_value, band_unit, evidence_ref, scope,
        scope_applied, reason, in_composition_scope)


@lru_cache(maxsize=2)
def _load_named_feo_profile(name: str):
    from openimcc.profiles import load_profile

    return load_profile(name)


def _resolve_feo_profile(profile: str | Profile | None):
    from openimcc.profiles import Profile, _resolve_profile

    if profile is None:
        return _load_named_feo_profile("openimcc")
    if isinstance(profile, str):
        return _load_named_feo_profile(profile)
    if isinstance(profile, Profile):
        return _resolve_profile(profile)
    return _resolve_profile(profile)


def _feo_profile_standard_data(profile: str | Profile | None):
    from openimcc.gas import species_thermo

    selected = _resolve_feo_profile(profile)
    # 1700 K is inside the existing FeO(l) authority window and both shipped
    # profiles' table coverage. The runtime provenance resolver supplies the
    # actual source-table id for this profile's selected FeO(l) row.
    thermo = species_thermo("FeO", "l", 1700.0, datapack=selected.gas_datapack)
    standard_id = thermo.source_table_id or thermo.source_row_id
    authority_record = _BY_SPECIES["FeO(l)"]
    if standard_id == "DG46-MASSON65":
        citations = authority_record.evidence_ref
    elif standard_id == "Fe-019":
        citations = (
            _e(
                "Chase",
                1998,
                "NIST-JANAF Thermochemical Tables, 4th edition, Fe-019",
                doi=("10.18434/T42S31",),
                locator="Fe-019",
            ),
        )
    else:
        raise ValueError(f"unsupported FeO(l) standard id: {standard_id!r}")
    digest = selected.gas_datapack.condensate_table_digest
    if not isinstance(digest, str):
        raise ValueError("selected profile has no condensate-table digest")
    if authority_record.certified_T_K is None:
        raise ValueError("FeO(l) authority record has no certified window")
    return selected, standard_id, citations, authority_record, digest


def feo_liquid_standard(profile: str | Profile | None = None) -> FeOLiquidStandard:
    """Declare the selected FeO(l) standard for a profile.

    ``standard_id`` is the source-table id used by the runtime row. The source
    citations identify that row; ``certified_T_K`` is copied from the existing
    FeO(l) authority record. ``condensate_table_digest`` is the identity of the
    exact condensate table used by the corresponding offset calculation and
    by a result evaluated with the same profile.
    """
    _, standard_id, citations, authority_record, digest = _feo_profile_standard_data(profile)
    return FeOLiquidStandard(
        standard_id=standard_id,
        source_citations=citations,
        certified_T_K=authority_record.certified_T_K,
        condensate_table_digest=digest,
    )


def feo_liquid_standard_offset(
    T_K: float, profile: str | Profile | None = None
) -> FeOLiquidStandardOffset:
    """Return G°(FeO,l | profile) − G°(FeO,l | JANAF Fe-019) in J/mol.

    Both terms are the runtime apparent standard Gibbs energy ``G_J_mol`` in
    J/mol from :func:`openimcc.gas.species_thermo`, evaluated from the selected
    profile's shipped condensate row and the shipped Fe-019 row. This is
    ``1000 * H_app_kJ_mol - T * S_J_molK``; the factor of 1000 converts the
    enthalpy to J/mol before subtraction. The same stoichiometric FeO(l)
    quantity and elemental reference are used on both
    sides, so their difference is also the difference in formation Gibbs
    energy; it is never a pasted anchor or an independently fitted function.

    The ``authority`` label is ``"anchored"`` on the inclusive FeO(l)
    certified window and ``"extrapolated"`` outside it. The Gibbs offset stays
    defined wherever both runtime rows are defined.
    """
    import math

    from openimcc.gas import species_thermo

    selected, _, _, authority_record, _ = _feo_profile_standard_data(profile)
    reference = _load_named_feo_profile("published")
    profile_G = species_thermo(
        "FeO", "l", T_K, datapack=selected.gas_datapack
    ).G_J_mol
    janaf_G = species_thermo(
        "FeO", "l", T_K, datapack=reference.gas_datapack
    ).G_J_mol
    # Since the formula is identical on both sides, common elemental
    # reference terms cancel. The subtraction order is profile minus Fe-019;
    # it therefore matches the scorer's positive-sign chemical-potential
    # conversion from a(profile) to a(Fe-019).
    value = profile_G - janaf_G
    low, high = authority_record.certified_T_K
    authority: Literal["anchored", "extrapolated"] = (
        "anchored" if low <= T_K <= high else "extrapolated"
    )
    if not math.isfinite(value):
        raise ValueError(f"FeO(l) Gibbs offset is not finite at T={T_K!r} K")
    return FeOLiquidStandardOffset(value_J_per_mol=float(value), authority=authority)


@dataclass(frozen=True)
class ParentLiquidStandard:
    """Pack declaration with its verbatim citation and profile table digest."""

    standard_id: str
    source_citations: tuple[str, ...]
    certified_T_K: tuple[float, float] | None
    condensate_table_digest: str


@dataclass(frozen=True)
class ParentLiquidStandardOffset:
    """Declared minus JANAF Gibbs energy per mole of parent oxide."""

    value_J_per_mol: float
    authority: Literal["identity", "anchored", "extrapolated"]
    janaf_table_id: str


@dataclass(frozen=True)
class NoJANAFLiquidReference:
    """No JANAF liquid comparison exists for this parent."""

    parent: str
    construction_method: str | None = None
    crystal_table_id: str | None = None


_JANAF_LIQUID = {
    "SiO2": "O-038", "Na2O": "Na-013", "FeO": "Fe-019", "MgO": "Mg-009",
    "CaO": "Ca-028", "Al2O3": "Al-100", "TiO2": "O-044",
    "SrO": "O-014",
}


def parent_liquid_standard(
    parent: str, profile: str | Profile | None = None
) -> ParentLiquidStandard:
    """Read the pack-wide parent standard, including redox MnO."""
    from openimcc.standards import pack_liquid_standards

    selected = _resolve_feo_profile(profile)
    pack = selected.redox_pack if parent == "MnO" else selected.melt_pack
    declaration = pack_liquid_standards(pack)
    standard_id = declaration.standards[parent]
    citation = declaration.standard_citations.get(parent)
    record = _BY_SPECIES.get(f"{parent}(l)")
    window = record.certified_T_K if record and standard_id in record.source_ids else None
    digest = selected.gas_datapack.condensate_table_digest
    if not isinstance(digest, str):
        raise ValueError("selected profile has no condensate-table digest")
    return ParentLiquidStandard(standard_id, (citation,) if citation else (), window, digest)


@lru_cache(maxsize=1)
def _janaf_liquids():
    from openimcc.gas import _packaged_database_path, load_gas_datapack

    return load_gas_datapack(
        gas_path=_packaged_database_path("gas-shomate-default-v2.csv"),
        oxide_path=_packaged_database_path("condensate-feo-janaf-legacy.csv"),
    )


def parent_liquid_standard_offset(
    parent: str, T_K: float, profile: str | Profile | None = None
) -> ParentLiquidStandardOffset | NoJANAFLiquidReference:
    """Return the additive Gibbs correction from the pack standard to JANAF."""
    from openimcc.gas import ImccGasTemperatureOutsideDomainError, species_thermo

    selected = _resolve_feo_profile(profile)
    standard = parent_liquid_standard(parent, selected)
    # K-012 names K2O(cr). The liquid fit uses that crystal plus fusion
    # inputs, so the shared ID cannot establish a liquid identity.
    if parent == "K2O" and standard.standard_id == "K-012":
        return NoJANAFLiquidReference(parent, "liquid_from_solid", standard.standard_id)
    reference = _JANAF_LIQUID.get(parent)
    if reference is None:
        return NoJANAFLiquidReference(parent)

    if parent == "FeO":
        # FeO retains its window-based label even for a zero Fe-019 offset.
        offset = feo_liquid_standard_offset(T_K, selected)
        return ParentLiquidStandardOffset(offset.value_J_per_mol, offset.authority, reference)

    # The legacy table retains both original JANAF Si and Na liquids.
    # The default rows' Ref labels survive refitting, but table_id identifies
    # the actual RBT84 curves. Use the default fits for unchanged JANAF IDs.
    default = _load_named_feo_profile("openimcc").gas_datapack
    janaf = _janaf_liquids() if parent in ("SiO2", "Na2O") else default
    baseline = species_thermo(parent, "l", T_K, datapack=janaf)
    if standard.standard_id == reference:
        return ParentLiquidStandardOffset(0.0, "identity", reference)

    record = _BY_SPECIES.get(f"{parent}(l)")
    if not record or standard.standard_id not in record.source_ids:
        raise ImccGasTemperatureOutsideDomainError(
            f"No shipped {parent}(l) row for {standard.standard_id} at {T_K} K"
        )
    # Equal chemical potentials give ln a_B = ln a_A + (G°_A − G°_B)/(RT).
    # Both G values use the same formula unit, so elemental terms cancel.
    # J/mol divided by RT (J/mol) is dimensionless. Higher G°_A raises a_B.
    declared = species_thermo(parent, "l", T_K, datapack=default)
    return ParentLiquidStandardOffset(
        declared.G_J_mol - baseline.G_J_mol,
        "anchored" if _contains(standard.certified_T_K, T_K) else "extrapolated",
        reference,
    )
