# OpenIMCC Coverage

The [periodic table](../img/species-coverage.svg) is generated from
`ELEMENT_STATUS` in `src/openimcc/gas_data.py` by
`tools/render_species_coverage.py`. Its `--check` mode verifies that the
committed light and dark SVGs and the generated coverage data below match the
source data.

The table reports five exclusive `melt_role` values, with precedence: default
melt parent, opt-in candidate parent, trace-component rule, default gas-phase
species, then not covered. “Covered elements” counts elements appearing in any
listed melt, condensate, crystal, default gas, or redox-pack species. An oxide
species retains its phase label (`FeO(g)` and `FeO(l)` are distinct), while
duplicate rows and repeated temperature intervals collapse to one species.

The generator's `coverage_data()` API returns a mapping with `elements` and
`totals` keys. `elements` maps each chemical symbol to `melt_role`, `oxide_count`,
`oxide_species`, `gas_species_count`, `oxidation_states`, `scored`, and
`covered`; `totals` contains the aggregate counts shown below. The table is the
human-readable rendering of that data.

<!-- BEGIN GENERATED COVERAGE DATA -->
**Totals:** 84 covered elements; 281 distinct oxide species; 486 neutral default gas species; 86 opt-in ions/electrons excluded; 53 multi-valence elements; 1 scored element.

Default and opt-in melt-pack parent and complex formulas and registered trace-component formulas count as oxide components when they contain oxygen and no hydrogen. Crystal rows with an explicit `oxide_stoichiometry` field count as oxide phases. Other crystal rows, condensates, default gas species, and default/opt-in redox thermochemical species count only when their formula contains oxygen and exactly one other element, excluding fluorine and hydrogen. This excludes carbonates, nitrates, sulfates, and multi-element oxyhalides from those non-melt sources. Duplicate names and temperature intervals collapse; phase labels remain distinct. The gas species count includes only neutral default gas-table species; charged ions and electrons are off by default and are reported separately.

Oxidation states combine populated entries in the default and opt-in redox-pack parent registries with integral formal states derived from single-cation oxide species under the O = −2 convention. Mixed-cation oxides and oxygen-fluorine species do not imply a unique state and are omitted from this derivation. `Scored` is true only for `ELEMENT_STATUS` records with `status == complete` and `validation == validated`.

| Element | Melt role | Oxides | Neutral gas species | Oxidation states | Scored | Oxide species |
|---|---|---:|---:|---|:---:|---|
| H | Gas-phase only | 0 | 48 | — | no | — |
| He | Gas-phase only | 0 | 1 | — | no | — |
| Li | Trace melt component | 4 | 14 | +1, +2 | no | `Li2O(g)`, `Li2O(l)`, `Li2O2(g)`, `LiO(g)` |
| Be | Gas-phase only | 6 | 11 | +1, +2 | no | `(BeO)2(g)`, `(BeO)3(g)`, `(BeO)4(g)`, `Be2O(g)`, `BeO(g)`, `BeO(l)` |
| B | Gas-phase only | 7 | 20 | +1, +2, +3, +4 | no | `B2O(g)`, `B2O2(g)`, `B2O3(cr)`, `B2O3(g)`, `B2O3(l)`, `BO(g)`, `BO2(g)` |
| C | Gas-phase only | 3 | 29 | +2, +4 | no | `C3O2(g)`, `CO(g)`, `CO2(g)` |
| N | Gas-phase only | 5 | 31 | +1, +2, +4, +5 | no | `N2O(g)`, `N2O4(g)`, `N2O5(g)`, `NO(g)`, `NO2(g)` |
| O | Major melt parent | 281 | 162 | -2 | no | `(BeO)2(g)`, `(BeO)3(g)`, `(BeO)4(g)`, `(MoO3)2(g)`, `(MoO3)3(g)`, `(MoO3)4(g)`, `(MoO3)5(g)`, `(WO3)2(g)`, `(WO3)3(g)`, `(WO3)4(g)`, `(WO3)5(g)`, `Ag2O(l)`, `Al2O(g)`, `Al2O2(g)`, `Al2O3(cr)`, `Al2O3(l)`, `Al6Si2O13(l)`, `AlO(g)`, `AlO2(g)`, `As2O3(l)`, `As4O6(g)`, `B2O(g)`, `B2O2(g)`, `B2O3(cr)`, `B2O3(g)`, `B2O3(l)`, `BO(g)`, `BO2(g)`, `BaO(g)`, `BaO(l)`, `Be2O(g)`, `BeO(g)`, `BeO(l)`, `Bi2O3(l)`, `BiO(g)`, `C3O2(g)`, `CO(g)`, `CO2(g)`, `Ca12Al14O33(cr)`, `Ca12Al14O33(l)`, `Ca2Al2SiO7(cr)`, `Ca2Al2SiO7(l)`, `Ca2MgSi2O7(cr)`, `Ca2MgSi2O7(l)`, `Ca2SiO4(l)`, `Ca3(PO4)2(l)`, `Ca3Al2O6(cr)`, `Ca3MgSi2O8(cr)`, `CaAl12O19(l)`, `CaAl2O4(cr)`, `CaAl2O4(l)`, `CaAl2Si2O8(cr)`, `CaAl2Si2O8(l)`, `CaAl4O7(cr)`, `CaAl4O7(l)`, `CaMgSi2O6(cr)`, `CaMgSi2O6(l)`, `CaMgSiO4(cr)`, `CaO(cr)`, `CaO(g)`, `CaO(l)`, `CaSiO3(cr)`, `CaSiO3(l)`, `CaTiO3(cr)`, `CaTiO3(l)`, `CaTiSiO5(l)`, `CdO(g)`, `CdO(l)`, `Ce2O3(l)`, `CeO(g)`, `CeO2(g)`, `CeO2(l)`, `Cl2O(g)`, `ClO2(g)`, `CoO(g)`, `CoO(l)`, `Cr2O3(cr)`, `Cr2O3(l)`, `CrO(g)`, `CrO(l)`, `CrO2(g)`, `CrO3(g)`, `Cs2O(g)`, `Cs2O(l)`, `CsO(g)`, `Cu2O(l)`, `CuO(g)`, `Dy2O3(l)`, `DyO(g)`, `Er2O3(l)`, `ErO(g)`, `Eu2O3(l)`, `EuO(g)`, `Fe2O3(cr)`, `Fe2O3(l)`, `Fe2SiO4(cr)`, `Fe2SiO4(l)`, `Fe2TiO4(cr)`, `FeAl2O4(cr)`, `FeAl2O4(l)`, `FeO(cr)`, `FeO(g)`, `FeO(l)`, `FeO1.5(l)`, `FeTiO3(cr)`, `FeTiO3(l)`, `Ga2O(g)`, `Ga2O3(l)`, `GaO(g)`, `Gd2O3(l)`, `GdO(g)`, `GeO(g)`, `GeO2(g)`, `GeO2(l)`, `HfO2(l)`, `HgO(g)`, `Ho2O3(l)`, `HoO(g)`, `In2O(g)`, `In2O3(l)`, `InO(g)`, `K2O(cr)`, `K2O(g)`, `K2O(l)`, `K2Si2O5(l)`, `K2Si4O9(l)`, `K2SiO3(l)`, `KAlO2(l)`, `KAlSi2O6(l)`, `KAlSi3O8(l)`, `KAlSiO4(l)`, `KCaAlSi2O7(l)`, `KO(g)`, `La2O3(l)`, `LaO(g)`, `Li2O(g)`, `Li2O(l)`, `Li2O2(g)`, `LiO(g)`, `Lu2O3(l)`, `LuO(g)`, `Mg2Al4Si5O18(l)`, `Mg2SiO4(cr)`, `Mg2SiO4(l)`, `Mg2TiO4(l)`, `Mg3(PO4)2(l)`, `MgAl2O4(cr)`, `MgAl2O4(l)`, `MgO(cr)`, `MgO(g)`, `MgO(l)`, `MgSiO3(cr)`, `MgSiO3(l)`, `MgTi2O5(l)`, `MgTiO3(l)`, `MnO(g)`, `MnO(l)`, `MoO(g)`, `MoO2(g)`, `MoO3(g)`, `MoO3(l)`, `N2O(g)`, `N2O4(g)`, `N2O5(g)`, `NO(g)`, `NO2(g)`, `Na2O(cr)`, `Na2O(g)`, `Na2O(l)`, `Na2Si2O5(l)`, `Na2SiO3(l)`, `Na2TiO3(l)`, `NaAlO2(cr)`, `NaAlO2(l)`, `NaAlSi2O6(l)`, `NaAlSi3O8(l)`, `NaAlSiO4(l)`, `NaO(g)`, `NbO(g)`, `NbO2(g)`, `NbO2(l)`, `Nd2O3(l)`, `NdO(g)`, `NiO(g)`, `NiO(l)`, `P2O5(l)`, `P4O10(g)`, `P4O6(g)`, `PO(g)`, `PO2(g)`, `PbO(cr)`, `PbO(g)`, `PbO(l)`, `PbO2(g)`, `Pr2O3(l)`, `PrO(g)`, `PtO2(g)`, `Rb2O(g)`, `Rb2O(l)`, `RbO(g)`, `Re2O7(g)`, `SO(g)`, `SO2(g)`, `SO3(g)`, `SO3(l)`, `SSO(g)`, `Sb2O3(l)`, `Sb4O6(g)`, `SbO(g)`, `Sc2O3(l)`, `ScO(g)`, `ScO2(g)`, `SeO(g)`, `SeO2(g)`, `SeO2(l)`, `Si2O2(g)`, `SiO(g)`, `SiO2(cr)`, `SiO2(g)`, `SiO2(l)`, `Sm2O3(l)`, `SmO(g)`, `SnO(g)`, `SnO(l)`, `SnO2(g)`, `Sr2SiO4(l)`, `Sr3Al2O6(l)`, `Sr4Al2O7(l)`, `SrAl12O19(l)`, `SrAl2O4(l)`, `SrAl4O7(l)`, `SrO(g)`, `SrO(l)`, `SrSiO3(l)`, `Ta2O5(cr)`, `Ta2O5(l)`, `TaO(g)`, `TaO2(g)`, `Tb2O3(l)`, `TbO(g)`, `TeO(g)`, `TeO2(g)`, `TeO2(l)`, `ThO(g)`, `ThO2(g)`, `ThO2(l)`, `Ti2O3(cr)`, `Ti3O5(cr)`, `TiO(cr)`, `TiO(g)`, `TiO1.5(l)`, `TiO2(cr)`, `TiO2(g)`, `TiO2(l)`, `Tl2O(g)`, `Tl2O(l)`, `Tm2O3(l)`, `TmO(g)`, `UO(g)`, `UO2(g)`, `UO2(l)`, `UO3(g)`, `V2O3(l)`, `VO(g)`, `VO2(g)`, `W3O8(g)`, `WO(g)`, `WO2(g)`, `WO3(cr)`, `WO3(g)`, `WO3(l)`, `Y2O3(l)`, `YO(g)`, `Yb2O3(l)`, `YbO(g)`, `ZnO(g)`, `ZnO(l)`, `ZrO(g)`, `ZrO2(cr)`, `ZrO2(g)`, `ZrO2(l)` |
| F | Trace melt component | 0 | 60 | — | no | — |
| Ne | Gas-phase only | 0 | 1 | — | no | — |
| Na | Major melt parent | 12 | 13 | +1, +2 | no | `Na2O(cr)`, `Na2O(g)`, `Na2O(l)`, `Na2Si2O5(l)`, `Na2SiO3(l)`, `Na2TiO3(l)`, `NaAlO2(cr)`, `NaAlO2(l)`, `NaAlSi2O6(l)`, `NaAlSi3O8(l)`, `NaAlSiO4(l)`, `NaO(g)` |
| Mg | Major melt parent | 20 | 14 | +2 | no | `Ca2MgSi2O7(cr)`, `Ca2MgSi2O7(l)`, `Ca3MgSi2O8(cr)`, `CaMgSi2O6(cr)`, `CaMgSi2O6(l)`, `CaMgSiO4(cr)`, `Mg2Al4Si5O18(l)`, `Mg2SiO4(cr)`, `Mg2SiO4(l)`, `Mg2TiO4(l)`, `Mg3(PO4)2(l)`, `MgAl2O4(cr)`, `MgAl2O4(l)`, `MgO(cr)`, `MgO(g)`, `MgO(l)`, `MgSiO3(cr)`, `MgSiO3(l)`, `MgTi2O5(l)`, `MgTiO3(l)` |
| Al | Major melt parent | 39 | 13 | +1, +2, +3, +4 | no | `Al2O(g)`, `Al2O2(g)`, `Al2O3(cr)`, `Al2O3(l)`, `Al6Si2O13(l)`, `AlO(g)`, `AlO2(g)`, `Ca12Al14O33(cr)`, `Ca12Al14O33(l)`, `Ca2Al2SiO7(cr)`, `Ca2Al2SiO7(l)`, `Ca3Al2O6(cr)`, `CaAl12O19(l)`, `CaAl2O4(cr)`, `CaAl2O4(l)`, `CaAl2Si2O8(cr)`, `CaAl2Si2O8(l)`, `CaAl4O7(cr)`, `CaAl4O7(l)`, `FeAl2O4(cr)`, `FeAl2O4(l)`, `KAlO2(l)`, `KAlSi2O6(l)`, `KAlSi3O8(l)`, `KAlSiO4(l)`, `KCaAlSi2O7(l)`, `Mg2Al4Si5O18(l)`, `MgAl2O4(cr)`, `MgAl2O4(l)`, `NaAlO2(cr)`, `NaAlO2(l)`, `NaAlSi2O6(l)`, `NaAlSi3O8(l)`, `NaAlSiO4(l)`, `Sr3Al2O6(l)`, `Sr4Al2O7(l)`, `SrAl12O19(l)`, `SrAl2O4(l)`, `SrAl4O7(l)` |
| Si | Major melt parent | 41 | 19 | +2, +4 | yes | `Al6Si2O13(l)`, `Ca2Al2SiO7(cr)`, `Ca2Al2SiO7(l)`, `Ca2MgSi2O7(cr)`, `Ca2MgSi2O7(l)`, `Ca2SiO4(l)`, `Ca3MgSi2O8(cr)`, `CaAl2Si2O8(cr)`, `CaAl2Si2O8(l)`, `CaMgSi2O6(cr)`, `CaMgSi2O6(l)`, `CaMgSiO4(cr)`, `CaSiO3(cr)`, `CaSiO3(l)`, `CaTiSiO5(l)`, `Fe2SiO4(cr)`, `Fe2SiO4(l)`, `K2Si2O5(l)`, `K2Si4O9(l)`, `K2SiO3(l)`, `KAlSi2O6(l)`, `KAlSi3O8(l)`, `KAlSiO4(l)`, `KCaAlSi2O7(l)`, `Mg2Al4Si5O18(l)`, `Mg2SiO4(cr)`, `Mg2SiO4(l)`, `MgSiO3(cr)`, `MgSiO3(l)`, `Na2Si2O5(l)`, `Na2SiO3(l)`, `NaAlSi2O6(l)`, `NaAlSi3O8(l)`, `NaAlSiO4(l)`, `Si2O2(g)`, `SiO(g)`, `SiO2(cr)`, `SiO2(g)`, `SiO2(l)`, `Sr2SiO4(l)`, `SrSiO3(l)` |
| P | Candidate parent only | 7 | 22 | +2, +3, +4, +5 | no | `Ca3(PO4)2(l)`, `Mg3(PO4)2(l)`, `P2O5(l)`, `P4O10(g)`, `P4O6(g)`, `PO(g)`, `PO2(g)` |
| S | Trace melt component | 5 | 33 | +1, +2, +4, +6 | no | `SO(g)`, `SO2(g)`, `SO3(g)`, `SO3(l)`, `SSO(g)` |
| Cl | Trace melt component | 2 | 65 | +1, +4 | no | `Cl2O(g)`, `ClO2(g)` |
| Ar | Gas-phase only | 0 | 1 | — | no | — |
| K | Major melt parent | 12 | 13 | +1, +2 | no | `K2O(cr)`, `K2O(g)`, `K2O(l)`, `K2Si2O5(l)`, `K2Si4O9(l)`, `K2SiO3(l)`, `KAlO2(l)`, `KAlSi2O6(l)`, `KAlSi3O8(l)`, `KAlSiO4(l)`, `KCaAlSi2O7(l)`, `KO(g)` |
| Ca | Major melt parent | 29 | 10 | +2 | no | `Ca12Al14O33(cr)`, `Ca12Al14O33(l)`, `Ca2Al2SiO7(cr)`, `Ca2Al2SiO7(l)`, `Ca2MgSi2O7(cr)`, `Ca2MgSi2O7(l)`, `Ca2SiO4(l)`, `Ca3(PO4)2(l)`, `Ca3Al2O6(cr)`, `Ca3MgSi2O8(cr)`, `CaAl12O19(l)`, `CaAl2O4(cr)`, `CaAl2O4(l)`, `CaAl2Si2O8(cr)`, `CaAl2Si2O8(l)`, `CaAl4O7(cr)`, `CaAl4O7(l)`, `CaMgSi2O6(cr)`, `CaMgSi2O6(l)`, `CaMgSiO4(cr)`, `CaO(cr)`, `CaO(g)`, `CaO(l)`, `CaSiO3(cr)`, `CaSiO3(l)`, `CaTiO3(cr)`, `CaTiO3(l)`, `CaTiSiO5(l)`, `KCaAlSi2O7(l)` |
| Sc | Gas-phase only | 3 | 3 | +2, +3, +4 | no | `Sc2O3(l)`, `ScO(g)`, `ScO2(g)` |
| Ti | Major melt parent | 18 | 7 | +2, +3, +4 | no | `CaTiO3(cr)`, `CaTiO3(l)`, `CaTiSiO5(l)`, `Fe2TiO4(cr)`, `FeTiO3(cr)`, `FeTiO3(l)`, `Mg2TiO4(l)`, `MgTi2O5(l)`, `MgTiO3(l)`, `Na2TiO3(l)`, `Ti2O3(cr)`, `Ti3O5(cr)`, `TiO(cr)`, `TiO(g)`, `TiO1.5(l)`, `TiO2(cr)`, `TiO2(g)`, `TiO2(l)` |
| V | Trace melt component | 3 | 3 | +2, +3, +4 | no | `V2O3(l)`, `VO(g)`, `VO2(g)` |
| Cr | Trace melt component | 6 | 4 | +2, +3, +4, +6 | no | `Cr2O3(cr)`, `Cr2O3(l)`, `CrO(g)`, `CrO(l)`, `CrO2(g)`, `CrO3(g)` |
| Mn | Trace melt component | 2 | 2 | +2, +3 | no | `MnO(g)`, `MnO(l)` |
| Fe | Major melt parent | 13 | 6 | 0, +2, +3 | no | `Fe2O3(cr)`, `Fe2O3(l)`, `Fe2SiO4(cr)`, `Fe2SiO4(l)`, `Fe2TiO4(cr)`, `FeAl2O4(cr)`, `FeAl2O4(l)`, `FeO(cr)`, `FeO(g)`, `FeO(l)`, `FeO1.5(l)`, `FeTiO3(cr)`, `FeTiO3(l)` |
| Co | Trace melt component | 2 | 2 | +2 | no | `CoO(g)`, `CoO(l)` |
| Ni | Trace melt component | 2 | 3 | +2 | no | `NiO(g)`, `NiO(l)` |
| Cu | Trace melt component | 2 | 5 | +1, +2 | no | `Cu2O(l)`, `CuO(g)` |
| Zn | Trace melt component | 2 | 2 | 0, +2 | no | `ZnO(g)`, `ZnO(l)` |
| Ga | Trace melt component | 3 | 3 | +1, +2, +3 | no | `Ga2O(g)`, `Ga2O3(l)`, `GaO(g)` |
| Ge | Trace melt component | 3 | 3 | +2, +4 | no | `GeO(g)`, `GeO2(g)`, `GeO2(l)` |
| As | Trace melt component | 2 | 4 | +3 | no | `As2O3(l)`, `As4O6(g)` |
| Se | Gas-phase only | 3 | 4 | +2, +4 | no | `SeO(g)`, `SeO2(g)`, `SeO2(l)` |
| Br | Gas-phase only | 0 | 43 | — | no | — |
| Kr | Gas-phase only | 0 | 1 | — | no | — |
| Rb | Trace melt component | 3 | 12 | +1, +2 | no | `Rb2O(g)`, `Rb2O(l)`, `RbO(g)` |
| Sr | Candidate parent only | 9 | 10 | +2 | no | `Sr2SiO4(l)`, `Sr3Al2O6(l)`, `Sr4Al2O7(l)`, `SrAl12O19(l)`, `SrAl2O4(l)`, `SrAl4O7(l)`, `SrO(g)`, `SrO(l)`, `SrSiO3(l)` |
| Y | Gas-phase only | 2 | 2 | +2, +3 | no | `Y2O3(l)`, `YO(g)` |
| Zr | Gas-phase only | 4 | 7 | +2, +4 | no | `ZrO(g)`, `ZrO2(cr)`, `ZrO2(g)`, `ZrO2(l)` |
| Nb | Gas-phase only | 3 | 3 | +2, +4 | no | `NbO(g)`, `NbO2(g)`, `NbO2(l)` |
| Mo | Trace melt component | 8 | 9 | +2, +4, +6 | no | `(MoO3)2(g)`, `(MoO3)3(g)`, `(MoO3)4(g)`, `(MoO3)5(g)`, `MoO(g)`, `MoO2(g)`, `MoO3(g)`, `MoO3(l)` |
| Tc | Not covered | 0 | 0 | — | no | — |
| Ru | Gas-phase only | 0 | 1 | — | no | — |
| Rh | Gas-phase only | 0 | 1 | — | no | — |
| Pd | Gas-phase only | 0 | 1 | — | no | — |
| Ag | Trace melt component | 1 | 1 | +1 | no | `Ag2O(l)` |
| Cd | Gas-phase only | 2 | 2 | +2 | no | `CdO(g)`, `CdO(l)` |
| In | Trace melt component | 3 | 3 | +1, +2, +3 | no | `In2O(g)`, `In2O3(l)`, `InO(g)` |
| Sn | Trace melt component | 3 | 3 | +2, +4 | no | `SnO(g)`, `SnO(l)`, `SnO2(g)` |
| Sb | Trace melt component | 3 | 5 | +2, +3 | no | `Sb2O3(l)`, `Sb4O6(g)`, `SbO(g)` |
| Te | Gas-phase only | 3 | 4 | +2, +4 | no | `TeO(g)`, `TeO2(g)`, `TeO2(l)` |
| I | Gas-phase only | 0 | 35 | — | no | — |
| Xe | Gas-phase only | 0 | 1 | — | no | — |
| Cs | Gas-phase only | 3 | 12 | +1, +2 | no | `Cs2O(g)`, `Cs2O(l)`, `CsO(g)` |
| Ba | Gas-phase only | 2 | 10 | +2 | no | `BaO(g)`, `BaO(l)` |
| La | Trace melt component | 2 | 2 | +2, +3 | no | `La2O3(l)`, `LaO(g)` |
| Ce | Trace melt component | 4 | 3 | +2, +3, +4 | no | `Ce2O3(l)`, `CeO(g)`, `CeO2(g)`, `CeO2(l)` |
| Pr | Gas-phase only | 2 | 2 | +2, +3 | no | `Pr2O3(l)`, `PrO(g)` |
| Nd | Gas-phase only | 2 | 2 | +2, +3 | no | `Nd2O3(l)`, `NdO(g)` |
| Pm | Not covered | 0 | 0 | — | no | — |
| Sm | Gas-phase only | 2 | 2 | +2, +3 | no | `Sm2O3(l)`, `SmO(g)` |
| Eu | Gas-phase only | 2 | 2 | +2, +3 | no | `Eu2O3(l)`, `EuO(g)` |
| Gd | Gas-phase only | 2 | 2 | +2, +3 | no | `Gd2O3(l)`, `GdO(g)` |
| Tb | Gas-phase only | 2 | 2 | +2, +3 | no | `Tb2O3(l)`, `TbO(g)` |
| Dy | Gas-phase only | 2 | 2 | +2, +3 | no | `Dy2O3(l)`, `DyO(g)` |
| Ho | Gas-phase only | 2 | 2 | +2, +3 | no | `Ho2O3(l)`, `HoO(g)` |
| Er | Gas-phase only | 2 | 2 | +2, +3 | no | `Er2O3(l)`, `ErO(g)` |
| Tm | Gas-phase only | 2 | 2 | +2, +3 | no | `Tm2O3(l)`, `TmO(g)` |
| Yb | Trace melt component | 2 | 2 | +2, +3 | no | `Yb2O3(l)`, `YbO(g)` |
| Lu | Gas-phase only | 2 | 2 | +2, +3 | no | `Lu2O3(l)`, `LuO(g)` |
| Hf | Gas-phase only | 1 | 1 | +4 | no | `HfO2(l)` |
| Ta | Gas-phase only | 4 | 3 | +2, +4, +5 | no | `Ta2O5(cr)`, `Ta2O5(l)`, `TaO(g)`, `TaO2(g)` |
| W | Trace melt component | 10 | 10 | +2, +4, +6 | no | `(WO3)2(g)`, `(WO3)3(g)`, `(WO3)4(g)`, `(WO3)5(g)`, `W3O8(g)`, `WO(g)`, `WO2(g)`, `WO3(cr)`, `WO3(g)`, `WO3(l)` |
| Re | Gas-phase only | 1 | 2 | +7 | no | `Re2O7(g)` |
| Os | Gas-phase only | 0 | 1 | — | no | — |
| Ir | Gas-phase only | 0 | 1 | — | no | — |
| Pt | Gas-phase only | 1 | 2 | +4 | no | `PtO2(g)` |
| Au | Gas-phase only | 0 | 1 | — | no | — |
| Hg | Gas-phase only | 1 | 11 | +2 | no | `HgO(g)` |
| Tl | Trace melt component | 2 | 2 | +1 | no | `Tl2O(g)`, `Tl2O(l)` |
| Pb | Trace melt component | 4 | 11 | +2, +4 | no | `PbO(cr)`, `PbO(g)`, `PbO(l)`, `PbO2(g)` |
| Bi | Trace melt component | 2 | 3 | +2, +3 | no | `Bi2O3(l)`, `BiO(g)` |
| Po | Not covered | 0 | 0 | — | no | — |
| At | Not covered | 0 | 0 | — | no | — |
| Rn | Gas-phase only | 0 | 1 | — | no | — |
| Fr | Not covered | 0 | 0 | — | no | — |
| Ra | Not covered | 0 | 0 | — | no | — |
| Ac | Not covered | 0 | 0 | — | no | — |
| Th | Gas-phase only | 3 | 3 | +2, +4 | no | `ThO(g)`, `ThO2(g)`, `ThO2(l)` |
| Pa | Not covered | 0 | 0 | — | no | — |
| U | Gas-phase only | 4 | 4 | +2, +4, +6 | no | `UO(g)`, `UO2(g)`, `UO2(l)`, `UO3(g)` |
| Np | Not covered | 0 | 0 | — | no | — |
| Pu | Not covered | 0 | 0 | — | no | — |
| Am | Not covered | 0 | 0 | — | no | — |
| Cm | Not covered | 0 | 0 | — | no | — |
| Bk | Not covered | 0 | 0 | — | no | — |
| Cf | Not covered | 0 | 0 | — | no | — |
| Es | Not covered | 0 | 0 | — | no | — |
| Fm | Not covered | 0 | 0 | — | no | — |
| Md | Not covered | 0 | 0 | — | no | — |
| No | Not covered | 0 | 0 | — | no | — |
| Lr | Not covered | 0 | 0 | — | no | — |
| Rf | Not covered | 0 | 0 | — | no | — |
| Db | Not covered | 0 | 0 | — | no | — |
| Sg | Not covered | 0 | 0 | — | no | — |
| Bh | Not covered | 0 | 0 | — | no | — |
| Hs | Not covered | 0 | 0 | — | no | — |
| Mt | Not covered | 0 | 0 | — | no | — |
| Ds | Not covered | 0 | 0 | — | no | — |
| Rg | Not covered | 0 | 0 | — | no | — |
| Cn | Not covered | 0 | 0 | — | no | — |
| Nh | Not covered | 0 | 0 | — | no | — |
| Fl | Not covered | 0 | 0 | — | no | — |
| Mc | Not covered | 0 | 0 | — | no | — |
| Lv | Not covered | 0 | 0 | — | no | — |
| Ts | Not covered | 0 | 0 | — | no | — |
| Og | Not covered | 0 | 0 | — | no | — |
<!-- END GENERATED COVERAGE DATA -->

The colours classify each element's top-level `ELEMENT_STATUS["status"]`:

- **Green:** `complete` and `validation == "validated"` (covered and scored).
- **Yellow:** partial, limited, or pending coverage; `complete` without a
  validated score; or oxygen supplied as the pinned `fO2` input.
- **Grey:** the element has no entry in `ELEMENT_STATUS`.

The current status names mapped to yellow are `input (fO2 pinned)`,
`gas-complete-melt-pending`, `complete-except-ions`, and `gas-partial`. A new
status name causes the generator to fail until its mapping is reviewed. No red
class is used: declined or missing subchannels remain visible in each element's
reason and criteria in the [per-element table](../project/ROADMAP.md#element-completeness).
Elements without an `ELEMENT_STATUS` record are grey in the existing SVG. The
computed table above separately reports trace components, opt-in candidate
parents, species counts, oxidation states, and measured-data scoring.
