# Gas layer

## What the gas layer is for

The gas layer tells you what vapour sits in equilibrium over a melt. You give
`evaluate_gas` the melt's parent-oxide activities (usually from `evaluate`), a
temperature and an oxygen fugacity. It returns the equilibrium partial
pressure, in bar, of each gas species over that melt: Na, K, SiO, Fe, Mg and
the other major-element vapours, plus trace-element and gas-parent species
(sulfur, hydrogen, carbon, nitrogen, halogens) when you supply their
activities. Each pressure comes from one vaporisation reaction whose
equilibrium constant is computed from the parent's and the gas's Gibbs
functions. These pressures are what vapour-loss, pyrolysis and evaporation
calculations need. The result is a snapshot: the gas layer does not consume
melt, and you pin `fO2` yourself, or solve it from an effusion oxygen balance
with `evaluate_gas_oxygen_balance` (see
[Usage](../getting-started/usage.md#oxygen-balance-knudsen-effusion)).

Sodium and potassium over the README basalt at 1800 K and `fO2 = 1e-10`:

```python
from openimcc import evaluate, evaluate_gas, load_gas_datapack

basalt = {
    "SiO2": 51.85068, "MgO": 4.78527, "FeO": 13.77307,
    "CaO": 9.02862, "Al2O3": 14.80572, "TiO2": 1.73824,
    "Na2O": 3.23108, "K2O": 0.78732,
}
melt = evaluate(basalt, 1800.0, basis_type="wt")
activities = {name: melt.activity(name) for name in melt.parent_oxides}
gas = evaluate_gas(activities, 1800.0, 1e-10, load_gas_datapack())
print(f"p(Na) = {gas['Na']:.6g} bar; p(K) = {gas['K']:.6g} bar")
```

Output:

```text
p(Na) = 0.000266815 bar; p(K) = 6.99669e-06 bar
```

## Inputs and outputs

| Argument | What it is |
|---|---|
| `activities` | Parent activities keyed by parent name. Oxide parents use their pure-liquid standard state. Gas parents are fugacity ratios on the 1-bar gas standard, carbon is relative to graphite, and metal parents are relative to the stable pure metal (see the tables below). |
| `T_K` | Temperature in K. |
| `fO2` | Oxygen fugacity as `pO2 / 1 bar`: not `log10(fO2)` and not a buffer offset such as ΔIW. You pin it; there is no internal fO2 model. |
| `datapack` | The gas and condensate tables; `load_gas_datapack()` loads the packaged default. |
| `parent_oxides` | For positive traces in `composition_wt_pct`, channels whose parents this list excludes appear in `omitted_channels` unless the selected profile supplies the activity. |
| `composition_wt_pct` | Optional melt composition, so `evaluate_gas` can resolve trace activities such as P2O5 itself. |
| `gas_species` | Optional subset of channels. |
| `include_ions` | Opt-in thermal ions and charge balance (see [Thermal ions](#thermal-ions)). |

The result is a read-only mapping of partial pressures in bar. Its
`domain_flags` name extrapolated or continued source rows.

Two rules apply to every channel:

- **A channel runs only when its parent activity is supplied.** Trace-oxide,
  gas-parent and metal families are off until you pass their key.
- **Activities are caller-supplied.** Beyond the melt model's own parents and
  the opt-in P2O5 helper, openimcc has no trace-element activity model and
  applies no activity coefficients. Published composition-specific work is
  context only: [Borisov (2009)](https://doi.org/10.1134/S0869591109060058)
  reports alkali oxide behavior in silicate melts, with Li estimates
  extrapolated from the experiments, and
  [Wood and Wade (2013)](https://doi.org/10.1007/s00410-013-0896-z) infer PbO
  activity from metal-silicate partitioning. Those studies' coefficients are
  not runtime inputs.

## Converting parent activities to JANAF

`evaluate()` solves the melt pack's mass-action equations. Its parent
activities inherit the standards of the fitted constants. The default
`evaluate_gas()` uses those same standards for SiO2 and Na2O. Their
condensate rows retain JANAF provenance labels in `Ref`.
`species_thermo().source_row_id` reports that label. To identify the
coefficient source, use the rows' `table_id` fields, which name the RBT84
fits. Pass the original activities to
the default gas calculation.

For the default profile each cell gives **declared minus JANAF in J/mol**
and the corresponding **addition to log10 activity in dex**, rounded.

| Parent | Declared standard | JANAF | 1673.15 K | 1873.15 K | 2073.15 K |
|---|---|---|---:|---:|---:|
| SiO2 | SiO2-RBT84-CANDIDATE | O-038 | 128.41 / 0.004009 | 23.64 / 0.000659 | 11.35 / 0.000286 |
| Na2O | Na2O-RBT84-CANDIDATE | Na-013 | 90.75 / 0.002833 | 281.30 / 0.007844 | 554.17 / 0.013962 |
| FeO | DG46-MASSON65 | Fe-019 | 9438.64 / 0.294662 | 7246.33 / 0.202067 | 5054.02 / 0.127338 |
| MgO | Mg-009 | Mg-009 | 0 / 0 | 0 / 0 | 0 / 0 |
| CaO | Ca-028 | Ca-028 | 0 / 0 | 0 / 0 | 0 / 0 |
| Al2O3 | Al-100 | Al-100 | 0 / 0 | 0 / 0 | 0 / 0 |
| TiO2 | O-044 | O-044 | 0 / 0 | 0 / 0 | 0 / 0 |
| K2O | K-012 (liquid from crystal) | none | — | — | — |
| MnO | MnO-liquid-construction | none | — | — | — |

A scorer should call `openimcc.liquid_reference.parent_liquid_standard(parent, profile)`
with the evaluation profile. Check `standard_id` against accepted standards,
retain the pack's `source_citations`, and require `condensate_table_digest`
to match the gas result or the pinned profile condensate digest. Skip a
mismatch. Call `parent_liquid_standard_offset(parent, T_K, profile)` at the
measurement temperature. Skip `NoJANAFLiquidReference` and reject a
`janaf_table_id` different from the measurement reference. For a match, add
`value_J_per_mol / (8.31446261815324 * T_K * ln(10))` to log10 activity.

K2O and MnO have no JANAF liquid reference. For default K2O the result
identifies `liquid_from_solid` as the construction method and K-012 as the
crystal source.

An `identity` offset is exactly zero. FeO always uses the legacy authority
label, even for the published profile's zero Fe-019 offset. `anchored`
means inside the inclusive authority window and `extrapolated` means outside.
Na2O's window reflects calculated corroboration. Apply the scorer's evidence
policy before accepting extrapolation. Missing temperature coverage raises
`ImccGasTemperatureOutsideDomainError` when a comparison requires a row
outside its domain.

## Channels

### Major-oxide parents

These run in a default call on the eight melt parents.

| Parent | Gas species | Parent row notes |
|---|---|---|
| Na2O | Na, Na2, NaO, Na2O | Na2O(l) on the RBT84 standard |
| K2O | K, K2, KO, K2O | K2O(l) is a flagged liquid-from-solid estimate (see [Parent rows](#parent-rows-and-packaged-tables)) |
| SiO2 | Si, SiO, SiO2, Si2, Si3, Si2O2 | SiO2(l), continued down to 1000 K |
| Al2O3 | Al, AlO, AlO2, Al2O, Al2O2, Al2, AlSiO (also needs SiO2) | Al2O3(l), continued down to 1000 K |
| MgO | Mg, MgO | MgO(l), continued down to 1000 K |
| CaO | Ca, CaO | CaO(l), continued down to 1000 K |
| FeO | Fe, FeO | |
| TiO2 | Ti, TiO, TiO2 | TiO2(l) fitted from JANAF, continued down to 1200 K |
| none | O, O2 | |

Si2O2 and AlSiO are included in the default gas table. Their sources and
temperature ranges are in the [Oxide-molecule gas channels](gas-saturation.md#oxide-molecule-gas-channels).

When a gas reaction has more than one melt-oxide parent, its trace major-bias
flag reports each biased parent and that parent's `bias_bound_dex`, in
descending order of `abs(reaction coefficient) * bias_bound_dex`; oxide name
breaks ties. This is the same coefficient scaling used to propagate parent
systematic intervals into the gas uncertainty record. The first flag is the
primary value when a caller needs one; its bound remains the selected parent's
own bound, and the other parent flags remain available as additional flags.

### Trace-oxide parents

If a trace redox calculation fails without a fallback, `evaluate()` still
returns the main activities. For example, in a closed Fe-free melt containing
Cr2O3 and Yb2O3, check `entry = melt.trace_activities()["Yb2O3"]`.
An unavailable estimate has `entry.oxide == "Yb2O3"`,
`entry.code == "trace_activity_unavailable"`, `entry.activity is None`
and an explanation in `entry.reference`. The underlying solver code is
`entry.cause_code`, here `"redox_invalid_input"`. The same estimate appears on the
trace notice in `melt.labels.notices`. A missing activity has no numeric value.

`evaluate_gas()` uses the supplied oxygen fugacity, so it can resolve a trace
that the closed melt could not. If that estimate also fails, only channels
that need it are omitted. For example, `notice = gas.omitted_channels["Yb"]`
has `notice.code == "trace_parent_not_evaluated"`,
`notice.triggers == ("Yb2O3",)`, the solver code in `notice.cause_code`
(for example, `"imcc_nonconvergence"`) and an explanation in `notice.reason`.
This also applies when Yb is the only channel requested. The code means
**not evaluated**. It says nothing about the amount of oxide present, which
may be substantial. Never interpret the omission as zero pressure.

A requested ion of an omitted neutral gets its own entry with the same code. If
a channel lacks several inputs, `notice.reason` lists all of them, while
`notice.cause_code` describes the trace that could not be evaluated.

<details>
<summary>Trace-oxide parents and their gas species</summary>

| Parent | Gas species |
|---|---|
| Cr2O3 | Cr, CrO, CrO2, CrO3 |
| V2O3 | V, VO, VO2 |
| NbO2 | Nb, NbO, NbO2 |
| Ta2O5 | Ta, TaO, TaO2 |
| BeO | Be, BeO, Be2O, (BeO)2, (BeO)3, (BeO)4, Be2 |
| Tl2O | Tl, Tl2O |
| MnO | Mn, MnO |
| NiO | Ni, NiO |
| CoO | Co, CoO |
| P2O5 | P, P2, P4, PO, PO2, P4O6, P4O10; PS also needs S2 |
| Li2O | Li, LiO, Li2O, Li2O2 |
| Rb2O | Rb, RbO, Rb2O |
| Cs2O | Cs, CsO, Cs2O |
| PbO | Pb, PbO, PbO2 |
| Cu2O | Cu, CuO, Cu2 |
| SnO | Sn, SnO, SnO2 |
| Ga2O3 | Ga, GaO, Ga2O |
| GeO2 | Ge, GeO, GeO2 |
| B2O3 | B, BO, BO2, B2O, B2O2, B2O3 |
| In2O3 | In, InO, In2O |
| ZnO | Zn, ZnO |
| CdO | Cd, CdO |
| Bi2O3 | Bi, Bi2, BiO |
| TeO2 | Te, Te2, TeO, TeO2 |
| SeO2 | Se, Se2, SeO, SeO2 |
| As2O3 | As, As2, As4, As4O6 |
| Sb2O3 | Sb, Sb2, Sb4, SbO, Sb4O6 |
| Ag2O | Ag |
| MoO3 | Mo, MoO, MoO2, MoO3, (MoO3)2, (MoO3)3, (MoO3)4, (MoO3)5 |
| WO3 | W, WO, WO2, WO3, (WO3)2, (WO3)3, (WO3)4, (WO3)5, W3O8 |
| BaO | Ba, BaO |
| SrO | Sr, SrO |
| ZrO2 | Zr, ZrO, ZrO2 |
| Sc2O3 | Sc, ScO, ScO2 |
| UO2 | U, UO, UO2, UO3 |
| ThO2 | Th, ThO, ThO2 |
| HfO2 | Hf |
| Y2O3 | Y, YO |
| La2O3, Ce2O3, Pr2O3, Nd2O3, Sm2O3, Eu2O3, Gd2O3, Tb2O3, Dy2O3, Ho2O3, Er2O3, Tm2O3, Yb2O3, Lu2O3 | the element and its monoxide (La, LaO; Ce, CeO; and so on) |
| CeO2 | CeO2 |

</details>

### Gas-parent keys

| Key | Supply | Gas species | Notes |
|---|---|---|---|
| `S2` | `a(S2) = f(S2)/p°` on JANAF's 1-bar `S2(g)` reference | S, S2–S8, SO, SO2, SO3, SSO; PS with P2O5 | No sulfur melt-side activity model is provided for pyrolysis temperatures. |
| `H2` | `a(H2) = f(H2)/p°` on JANAF's 1-bar `H2(g)` reference | H2, H, OH, H2O; HCl, HF, HBr, HI with the matching halogen key | From a water fugacity: `a(H2) = f(H2O)/(K fO2^1/2)`. The hydrogen halides use JANAF gas rows and have zero oxygen demand. |
| `C` | `a(C)` relative to JANAF graphite `C(cr)`; pure graphite is 1 | CO, CO2 | From a CO2 fugacity: `a(C) = f(CO2)/(K fO2)`. |
| `N2` | `a(N2) = f(N2)/p°` | N2, N, NO, NO2 | |
| `Br2`, `I2`, `Cl2`, `F2` | `f(X2)/p°`, with `p° = 1 bar` | X2 and X; Ca, Mg, Sr and Ba halides with those oxide activities; Na, K, Li, Rb and Cs halides with the alkali-oxide activity | No halogen family is returned without its diatomic gas activity. |

These inputs are pressure ratios or activities, not melt-oxide activities. The
gas layer holds `a(H2)` or `a(C)` fixed as `fO2` changes; it does not solve a
hydrogen or carbon inventory. For example, at 1800 K with `fO2 = 1e-8 bar`,
the JANAF-fitted CO2 equilibrium constant gives `a(C) = 3.15011592e-6` for a
10 mbar CO2 sweep through `a(C) = f(CO2)/(K fO2)`; this pins `fO2`, and the
oxygen-balance solver is not used to set it.

Halogen data: elemental rows use JANAF gas functions on the 1-bar standard
state. Halide rows use the cited JANAF or NASA Glenn compilation, and
mixed-compilation channels carry a computed parent-scale inconsistency band.
NaI and (NaI)2 use NASA Glenn gas functions paired with RBT84 Na2O(l)
and JANAF I2(g) and O2(g). The Na2O(l) row retains Na-013 in `Ref` for
provenance. Li, Rb and Cs halides use the existing liquid oxide parents.

Out of scope: Cl−, F− and Br− dissolution or capacity models, and the H/C/N
species HO2, H2O2, C(g), carbonates, N2O and NO3.

### Metal parents

Supply `a(M)` relative to the stable pure metal at each temperature. For a
specified metal-gas fugacity, convert outside the package with
`a(M) = f(M)/(K p°)`, where `K = exp(-(G°(M(g)) - G°(selected metal))/RT)` and
`p° = 1 bar`; the activity stays fixed as `fO2` changes. Only PtO2(g) and
Re2O7(g) carry an `fO2` power; the monatomic channels have none.

| Metal | Metal reference | Crystal → liquid | Notes |
|---|---|---|---|
| Hg | Liquid Hg | — | Liquid row continued and flagged above its 629.839 K source limit. |
| Au | Stable metal | 1337 K | |
| Pd | Stable metal | 1827 K | |
| Pt | Stable metal | 2042 K | PtO2(g) has an `fO2` exponent of +1, so it adds oxygen demand and moves the oxygen-balance root. Its Burcat card's continuation above 2000 K is flagged. |
| Ru | Pankratz stable-metal functions | 2607 K | |
| Rh | Pankratz stable-metal functions | 2237 K | Rh(g) is a flagged continuation above its 2000 K source limit; the liquid-parent continuation above 2500 K is also flagged. |
| Ir | Burcat stable-metal functions | 2720 K | |
| Os | Burcat Os(cr), 1200–3000 K | Source liquid branch starts at 3300 K, above the runtime interval | OsO4(g) and OsO3(g) are declined (see [Declined species](#declined-species)). |
| Re | Pankratz Bulletin 677 Re(cr), 1200–2000 K, flagged held-Cp continuation to 3000 K; also covers 298–1200 K | — | Re2O7(g): see below. ReO3(g) is declined. |

Re2O7(g) is a flagged construction over the Smith measured windows
(503.15–598.15 K and 613.15–633.15 K), the Battles Re–O equilibrium at
961–1087 K, and the B677 Re2O7 condensed functions. The Smith pressure-fit
scatter is propagated over its windows; the Battles regression uncertainty is
carried through the labelled held-Cp continuation from 1087 K to 3000 K. The
B677 Re2O7(l) Cp is held above its 700 K source limit when reconstructing the
high-temperature sublimation Gibbs function.

## Phosphorus

The P channels are `P`, `P2`, `P4`, `PO`, `PO2`, `P4O6`, `P4O10`, and JANAF
`PS`. Their parent is a fitted pure-liquid `P2O5(l)` reference from the
Jung-Hudon assessment over 1200-3000 K. Supply `a(P2O5)` on this liquid
standard; `PS` also needs `a(S2)` on the JANAF 1-bar gas standard.

P2O5 is not a parent in the default D066 `evaluate()` result, with or without
MnO. The opt-in `evaluate_p2o5_activity(composition_moles, T_K)` estimates a
dilute-solute P2O5 activity with Suito & Inoue (1984) Eq. 14. It returns typed
domain notices plus Turkdogan Eq. 13 and Eq. 25 as two comparison regressions,
not an uncertainty interval around Suito; Suito can lie outside their spread.
When P2O5 is present, its activity on the Jung-Hudon liquid standard is
reported on the typed trace notice, which also keeps the helper's validity
axes, and through `melt.trace_activities()["P2O5"].activity`. Gas P channels
need that activity supplied explicitly, or need `composition_wt_pct` so
`evaluate_gas()` can resolve it from the composition. For example:

```python
from openimcc import (
    evaluate, evaluate_gas, load_gas_datapack,
)

composition = {
    "SiO2": 51.85068, "MgO": 4.78527, "FeO": 13.77307, "CaO": 9.02862,
    "Al2O3": 14.80572, "TiO2": 1.73824, "Na2O": 3.23108, "K2O": 0.78732,
    "P2O5": 0.10,
}
T_K, fO2_bar = 1800.0, 1e-10
melt = evaluate(composition, T_K, basis_type="wt")

# Major activities retain their conservative bounds in melt.labels.notices.
activities = {name: melt.activity(name) for name in melt.parent_oxides}
activities["P2O5"] = melt.trace_activities()["P2O5"].activity
gas = evaluate_gas(
    activities, T_K, fO2_bar, load_gas_datapack(),
    parent_oxides=tuple(activities),
)
# Alternatively, let evaluate_gas() resolve the trace activity itself:
gas = evaluate_gas(
    {name: a for name, a in activities.items() if name != "P2O5"},
    T_K, fO2_bar, load_gas_datapack(), composition_wt_pct=composition,
)
```

Limits:

- P-gas pressures above 1 bar carry a notice that phosphorus would leave
  essentially completely; the fixed-composition dilute equilibrium is not
  physical there.
- The extension does not model Fe-P alloy partitioning or Fe(III) phosphates.
  See [`docs/model/p2o5-dilute-solute.md`](../model/p2o5-dilute-solute.md).
- The `sp_extension` melt packs keep their `P2O5` rows on a half-`P4O10(cr)`
  activity reference. That crystal-based reference is distinct from the
  pure-liquid gas parent: convert chemical potentials before using an
  extension-pack activity as `a(P2O5)`.

## Parent rows and sources

Each trace channel needs a parent standard-state row. Tier-4 rows are flagged
`liquid_from_solid` constructions: a liquid function built from a crystal
function and fusion inputs. A "continuation" is a labelled constant-Cp
extrapolation beyond the source range; it is flagged in `domain_flags` and is
not source data.

<details>
<summary>Trace-oxide parents: sources, ranges and caveats</summary>

| Element | Parent row | Gas rows | Caveats |
|---|---|---|---|
| Cr | Cr2O3(l) JANAF fit from 1900 K; continuation 1200–1900 K | Cr(g) fitted to the complete Cr-005 nodes 1500–2900 K and declared through 3000 K | Cr-005's 3000 K line has intact thermal cells (Cp, S, H−H298) though its formation columns change reference at the 2952 K boiling point; the unchanged coefficients reproduce G_app there to 0.054 J/mol, so the endpoint is source-validated without refitting and results below 2900 K are unchanged. Cr channels carry the continuation notice below 1900 K; Cr(g) no longer limits C4 coverage. |
| V, Nb | V2O3(l), NbO2(l) fitted from JANAF liquid tables; V2O3 continued to 1200 K | | |
| Ta, Be, Tl | Ta2O5, BeO, Tl2O | Be channels include Be2(g) | |
| Mn | MnO(l), 1673–2000 K: the redox pack's tier-4 construction (TSIV Table 1435 crystal function, measured Tm = 2120 ± 20 K, tier-3 fusion-entropy and liquid-Cp estimates) | Mn(g); MnO(g) fitted to IVTAN Table 1436 (tier 3, accuracy class 4-E; ΔfH 155.620 kJ/mol at 298.15 K and 156.096 kJ/mol at 0 K); opt-in Mn+ | Supercooled throughout its interval. Construction band 5.754 kJ/mol at 1673 K and 2.520 kJ/mol at 2000 K; fitted-row Gibbs residual 0.186 J/mol (10 J/mol on-node gate). The cited MnO(g) page gives no numeric uncertainty band. |
| Ni | NiO(l): estimated phase-paired branch, TSIV Vol. IV Table 2026 (tier 3); continuation below 2228 K | NiO(g): tier-2 NASA Glenn card | Its disagreement with Bulletin 672 is a measured source band. Ni+/Ni− only with ions. |
| Co | CoO(l): TSIV Vol. IV Table 1334 (tier 3); continuation below 2090 K | CoO(g): TSIV Vol. IV Table 1335 (accuracy class 4-F) | Co+/Co− only with ions. |
| Li | Li2O(l): JANAF complete liquid-branch cells 700–3000 K, used directly; runtime fit from 1200 K | | JANAF selected over NASA (see [Source comparisons](#source-comparisons)). |
| Rb, Cs | Rb2O(l), Cs2O(l): NASA Glenn CEA liquid cards | | Cs2O+ joins the Cs charge balance. |
| Pb | PbO(l) JANAF: the Pb(II) parent | | No evaluated PbO2(l) row. |
| Cu | Cu2O(l) JANAF through 2000 K, NASA H/S-increment tail above: the Cu(I) parent | | No CuO(l), Cu2O(g) or Sn2O2(g) source. |
| Sn | SnO(l) NASA CEA card, chosen over the later-starting SnO2(l) card; continuation 1200–1250 K | | |
| Ga, Ge, In | Ga2O3(l), GeO2(l), In2O3(l) NASA CEA cards (JANAF has none); continued to 1200 K | Ga(g) JANAF Ga-005 | First card nodes (2080, 1388, 2186 K) are not melting markers. Lower-oxidation-state gases are channels balanced against O2. |
| B | B2O3(l) JANAF B-096: crystal → liquid at 723 K; first complete liquid node 800 K; printed liquid cells fitted directly | BO−: NASA CEA card (no JANAF table) | No other parent oxidation state was found for Ga, Ge, B or In. |
| Ag | Ag2O(l): flagged tier-4 from the Pankratz crystal table, which marks decomposition near 500 K and has no liquid function | Ag(g), opt-in Ag+ and Ag−: NASA Glenn (JANAF has no silver tables); Pankratz Ag(g) kept for a G_app comparison over 1800–2000 K | The construction extends the +800 K-calibrated tier-3 band slope about 1500–2500 K past decomposition. Does not represent silver dissolved as metal in reduced melts. |
| Te | TeO2(l): the Te(IV) parent, Bulletin 672 measured liquid branch; continuation above the last node flagged and banded | TeO(g): NUREG/CR-4308 Table 30 Gibbs nodes, 1200–3000 K, with the later measured formation enthalpy as 298 K anchor | Provenance records the 55.657 kJ/mol anchor adjustment and the remaining reference-288 citation gap. Does not represent telluride dissolution in reduced melts. |
| Se | SeO2(l): flagged tier-4 from the Pankratz crystal function and OECD/NEA reviewed fusion inputs; liquid Cp is the crystal-Cp carry-over estimate | SeO(g) from the Pankratz gas table | Does not represent selenide dissolution in reduced melts. |
| As | As2O3(l): flagged tier-4 from the Pankratz Table 53 crystal function and the leave-one-out `liquid_from_solid` error band; the source has no liquid function | As, As2, As4 continued above 1200 K; As4O6 above 1000 K | |
| Sb | Sb2O3(l): tier-4 from the Pankratz crystal row; the 928 K marker has no fusion enthalpy and Bulletin 672 has no liquid function | Sb, Sb2, Sb4 continued above their source nodes; Sb4O6 above 1000 K; SbO(g) continued above 2000 K | SbO(g) uses [Kelley Bulletin 584 Table 30](https://digital.library.unt.edu/ark:/67531/metadc12739/m1/31/) increments and the [NBS Table 21](https://srd.nist.gov/JPCRD/jpcrdS2Vol11.pdf) formation-enthalpy anchor; S298 is inferred from the [Sohn et al. Table V reaction](https://doi.org/10.1007/s11663-004-0006-8) bridged through [NUREG Table 12](https://www.osti.gov/servlets/purl/5150148) Sb(g)–Sb(l) values. The alternate NUREG SbO curve differs by 132.0–149.4 kJ/mol, kept as a non-statistical source-disagreement band; its reference 289 is unidentified. |
| Mo | MoO3(l) JANAF from the 1074 K crystal/liquid marker through 2000 K, then continued | (MoO3)2–5(g): NASA-only, paired with JANAF MoO3(l) | |
| W | WO3(l) JANAF O-066 liquid cells through 3000 K, including printed supercooled cells below the 1745 K II/liquid marker | (WO3)5(g): NASA-only, paired with JANAF WO3(l) | |
| Ba, Sr, Zr | BaO(l), SrO(l), ZrO2(l) printed JANAF liquid branches; crystal/liquid at 2286, 2938 and 2950 K | ZrO(g): JANAF G_app kept despite disagreeing with the NASA Glenn card | Ba-035's glass cells below 1600.010 K and supercooled-liquid cells 1700–2200 K are kept as source data. BaO and SrO are chosen over other oxidation states because they are the available JANAF liquid rows. |
| Sc | Sc2O3(l) NASA liquid card from 2762 K, continued below | Sc, ScO, ScO2: NASA Glenn; Sc+ only with ions | Differs from Bulletin 672; banded in provenance. |
| U | UO2(l): continuation from its 3123 K liquid card across 1200–3000 K (Bulletin 672 melting marker 3115 K) | U, UO, UO2, UO3: NASA Glenn | UO3 formation consumes 1/2 O2. Sc2O3(l) and UO2(l) are the only sourced Sc and U oxide liquid parents in the checked compilations. |
| Th | ThO2(l): hypothetical supercooled tier-4 standard over 1200–3000 K from ThO2(cr) (Bulletin 672 p. 425), reviewed 3650 K fusion inputs and constant-last-Cp crystal continuation above 2500 K | Th, ThO, ThO2: Pankratz Bulletin 672 pp. 423, 424, 426 | No other thorium oxide liquid row was found. Opt-in Th+: see [Ion source checks](#ion-source-checks). |
| Hf | HfO2(l): tier-4 from HfO2(cr) (Bulletin 672 p. 188, to 1800 K), Hong et al. (2018) fusion enthalpy 61 ± 10 kJ/mol and Tm 3073.15 K; crystal continued above 1800 K | Hf(g) JANAF Hf-006; opt-in Hf+, Hf− JANAF Hf-007, Hf-008 | Gas and parent use different compilations, so the apparent-G comparison is a source-scale band. |
| Zn | ZnO(l): flagged tier-4 | Zn(g) JANAF; ZnO(g) cited table | NASA Zn and Zn+ cards kept as G_app comparisons. |
| Cd | CdO(l): flagged tier-4 | Cd(g), Cd+: NASA Glenn (no JANAF Cd table); CdO(g) source is explicitly an estimate | |
| Bi | Bi2O3(l): printed Pankratz Table 82 liquid branch, continued above its last node | Bi, Bi2, BiO: cited tables | |

Zn, Cd and Bi cover 1200–3000 K; their crystal-Cp extensions, construction
input ranges and measured bands are recorded per row.

</details>

<details>
<summary>Rare-earth parents</summary>

Each element uses its sesquioxide liquid, except CeO2(g), which uses CeO2(l).
Skipped polymorphs are absent.

| Element | Parent and phase chain | Notes |
|---|---|---|
| La | La2O3(l), Konings Table 88 | Constant-Cp liquid continuation flagged as supercooled below 2577 K. |
| Ce | Ce2O3(l); CeO2(l) for CeO2(g), chosen from Konings Tables 88–89 by matching oxidation state | CeO2(l) flagged as supercooled below 3083 K. |
| Pr | Pr2O3(l) | PrO2 and PrO1.833 are crystal rows that decompose; no liquid parent. |
| Nd | Nd2O3(l) | |
| Sm | Sm2O3(l), Konings Table 88 | Complete B-form anchor, because the C form has no printed S298. |
| Eu | Eu2O3(l) | EuO(cr) and Eu3O4(cr) have no liquid rows; Eu2+ melt speciation is not represented. |
| Gd | C branch only to its 1473 K transition to B | The B branch has no independent 298.15 K anchor. |
| Tb | C → B → H → liquid | TbO2 decomposes and is not a parent. |
| Dy | C → B → H → liquid | The 1590 K marker is a solid transition, not fusion. |
| Ho | C → B → H → liquid | |
| Er | C → H → liquid | |
| Tm | C → H → liquid | The 1680 K marker is a solid transition. |
| Yb | C → H → liquid | The 1365 K marker is a solid transition. Yb2+ in reduced melts is not modelled. |
| Lu | Crystal → liquid | |

</details>

### Declined species

<details>
<summary>Species with no usable source</summary>

"Checked sources" means JANAF, NASA Glenn/CEA, Pankratz Bulletins
672/677/696, TSIV/IVTAN, NIST WebBook, OECD/NEA and Burcat.

| Species | Why it is not included |
|---|---|
| OsO4(g), OsO3(g) | Grimley et al. detected the gases but could not obtain a temperature-dependent equilibrium relation; the 1991 study gives reaction and formation enthalpies, not Cp(T), S(T) or G(T). |
| ReO3(g) | The evidence is only a `<3-5%` abundance bound, with no temperature-dependent function. |
| AsO(g) | The NBS tables give a 298.15 K anchor only; no temperature-dependent function in the checked sources. |
| As+, Sb+, U+ (g) | No evaluated function in the checked sources. (A derived, flagged U+ row is available; see [Thermal ions](#thermal-ions).) |
| Se+ (g) | NIST WebBook has ionization/appearance data only; JANAF has no selenium table; none in the other checked sources. |
| Te+ (g) | The Burcat/Gurvich candidate's fitted Kion/Saha ratios, 1.228 at 1200 K and 1.107 at 3000 K against NIST's 9.009808 eV, are outside the 2% gate. |
| In+, Cu+ | Fail the Saha check (see [Ion source checks](#ion-source-checks)). |
| HfO(g), HfO2(g) | Not in the checked JANAF, NASA, Pankratz, TSIV, NIST WebBook, OECD/NEA or Burcat sources. |
| Ag2(g), AgO(g) | Not in the checked NASA Appendix D or Bulletin 672 tables. |
| CuO(l), Cu2O(g), Sn2O2(g), PbO2(l) | No source found. |
| Ru+, Rh+, Ir+ (sourced) | No sourced functions; derived, flagged rows are available as ions. |
| Sn− | No JANAF row. |
| Pm+ | No Pm(g) neutral thermal function or oxide-parent model for its C3 screen. |

</details>

### Source comparisons

Where JANAF and NASA cards both give a function, JANAF is selected. NASA CEA
gas cards use the same 1 bar standard pressure as JANAF; NASA liquid cards
keep their published pure-liquid 1 atm reference, with no pressure correction.

NASA liquid-card formation enthalpies are crystal anchors (cards NG-1643,
NG-1801, NG-1842, NG-1844, NG-1848, NG-1850, NG-12403, NG-12434, NG-12662,
NG-1701 and NG-2013); the liquid functions start above the crystal reference.
NASA's [coefficient report](https://ntrs.nasa.gov/api/citations/20020085330/downloads/20020085330.pdf)
defines the NASA-9 H/(R·T) polynomial; including b1 gives the assigned
element-reference enthalpy directly, so `G_app(T) = H_card(T) - T·S_card(T)`.
A liquid-card value extrapolated to 298.15 K does not replace the assigned
formation enthalpy. The JANAF-style `dfH298 + [H(T) - H(298.15 K)] - T·S(T)`
agrees only when `H_card(298.15 K)` equals `dfH298`.

<details>
<summary>JANAF versus NASA: Li2O, PbO and Cu2O liquids</summary>

NASA minus JANAF `G_app = dfH298 + (H-H298) - T·S`, using the crystal anchor
for the NASA card. JANAF Cu2O(l) is selected through its last printed liquid
node at 2000 K, and the NASA H/S tail is anchored there.

| T (K) | Li2O ΔG (kJ/mol) | PbO ΔG (kJ/mol) | Cu2O ΔG (kJ/mol) |
|---:|---:|---:|---:|
| 1800 | −4.098 | −0.002 | −0.013 |
| 2000 | −3.462 | −0.016 | −0.007 |
| 2500 | −2.171 | −0.048 | — |
| 3000 | −1.242 | −0.079 | — |

- **Li2O:** liquid Cp differs (103.999 versus 100.416 J/(mol·K)), as does
  entropy (ΔS −3.37 to −1.54 J/(mol·K)).
- **PbO:** extrapolated NASA liquid H(298.15 K) is −202.139 kJ/mol versus
  JANAF −202.249 kJ/mol; over the overlap ΔH is about 0.11 kJ/mol and ΔS about
  0.063 J/(mol·K). O-007 ends at 2500 K, so the PbO tail anchors
  ΔH = ΔS = ΔG = 0 there; against a continuing JANAF Cp = 65 J/(mol·K), ΔG at
  3000 K is 0.017 J/mol.
- **Cu2O:** Cu-020 ends at 2000 K; the tail anchors its NASA H/S increments
  there and applies no pressure correction, because no liquid molar volume is
  included.

</details>

<details>
<summary>JANAF versus NASA: Ga and B gases and B2O3(l)</summary>

NASA `G_app(T)` minus JANAF `G_app(T)`, in J/mol, from each source's assigned
enthalpy and entropy. Full source Gibbs values and identifiers are in the
provenance ledger.

| Species | JANAF / NASA | ΔG at 1800 / 2000 / 2500 / 3000 K (J/mol) |
| --- | --- | --- |
| Ga(g) | Ga-005 / NG-4940 | +31.811 / +29.799 / +27.863 / +26.697 |
| Ga+(g) | Ga-006 / NG-4951 | +37.241 / +35.958 / +36.702 / +33.773 |
| BO(g) | B-078 / NG-1063 | +20410.049 / +20410.596 / +20404.021 / +20395.307 |
| BO2(g) | B-079 / NG-1122 | −25139.606 / −25204.912 / −25391.518 / −25609.504 |
| BO2−(g) | B-080 / NG-1130 | −20522.718 / −20683.813 / −21109.513 / −21558.183 |
| B2O(g) | B-093 / NG-1266 | +84633.634 / +82057.491 / +75195.657 / +67851.428 |
| B2O2(g) | B-094 / NG-1274 | −16495.698 / −18238.082 / −22601.945 / −26969.962 |
| B2O3(g) | B-098 / NG-1282 | −1180.877 / −1265.604 / −1467.793 / −1660.838 |
| B2O3(l) | B-096 / NG-11154 | −4968.607 / −5130.645 / −5379.176 / −5410.716 |

</details>

<details>
<summary>JANAF versus NASA: MoO3 and WO3 liquids and the Mo and W clusters</summary>

| Card | Liquid-fitter card-G minus JANAF, 2000 K (kJ/mol) | Header-anchored minus JANAF, 2000 K (kJ/mol) |
|---|---:|---:|
| MoO3(l) NG-1701 | +0.970 | −22.893 |
| WO3(l) NG-2013 | −10.240 | −39.920 |

The liquid-card comparison ledger records both definitions; the JANAF parent
rows stay selected. The NASA-only cluster bands are n times the absolute
parent card-G scale gap, in J per mole of cluster formula, at each defined
comparison temperature. At 2000 K that is 1.940–4.850 kJ/mol for the Mo
clusters and 51.199 kJ/mol for the W pentamer, a +1.34 dex pressure shift. The
WO3(l) card is undefined below 1747 K, so the W pentamer band is undefined at
1200 and 1500 K rather than extrapolating the card.

</details>

<details>
<summary>Ga2O3, GeO2, B2O3 and In2O3 fit residuals</summary>

| Parent | Interval | Maximum fit residual (J/mol) |
|---|---|---:|
| B2O3(l) | 1200–1500 K (fit to 800–1500 K source nodes) | 5.362 |
| B2O3(l) | 1500–3000 K | 2.356 |
| Ga2O3(l) | Continuation / direct | 6.058 / 1.162 |
| GeO2(l) | Continuation / two direct intervals | 25.145 / 4.530, 0.051 |
| In2O3(l) | Continuation / direct | 10.793 / 0.591 |

The lower branches are generated continuations, not source data; direct
NASA-card fit residuals stay below 10 J/mol.

</details>

## Parent rows and packaged tables

The default tables ship in `openimcc.data.gas` and load through
`importlib.resources`, so a release `pip install "openimcc[gas]"` works without
a neighbouring checkout.

| Row type | Source |
|---|---|
| Gas Shomate rows | Deterministic fits to vendored NIST-JANAF 4th-edition records and NASA Glenn CEA coefficient cards |
| Condensate rows | Source-attributed Lamoreaux/Hildenbrand, JANAF and NASA coefficients |
| SiO2, Na2O (l) | RBT84 coefficients with JANAF provenance labels retained in `Ref` |
| TiO2, Cr2O3, V2O3, NbO2, Li2O, PbO, Cu2O, B2O3 (l) | Fitted from JANAF liquid tables by the same generator |
| Rb2O, Cs2O, SnO, Ga2O3, GeO2, In2O3 (l) | NASA CEA liquid cards |
| K2O(l) | Flagged liquid-from-solid estimate from the JANAF K-012 crystal, because the [NIST-JANAF potassium index](https://janaf.nist.gov/tables/K-index.html) lists K2O(cr), not K2O(l); provenance records its fusion inputs and uncertainty band |

Row-level source hashes, methods, temperature ranges, fit residuals, Cp errors
and Gibbs/entropy seams are in `src/openimcc/data/gas/PROVENANCE.yaml`. The
source records used for the fits are in `data-src/janaf/`, shipped in source
distributions but not the runtime wheel. NIST SRD 13 is public data; the
publication attributions are in `NOTICE`.

<details>
<summary>Constant-Cp liquid continuations</summary>

| Rows | Continued down to | Fit constraint and error |
|---|---|---|
| SiO2, Al2O3, MgO, CaO (l) | 1000 K | Gibbs and entropy at the upper endpoint; Gibbs residuals 1.262, 3.901, 1.387 and 0.824 J/mol against the constant-Cp targets |
| Ga2O3, GeO2, In2O3, SnO (l) | 1200 K (SnO covers 1200–1250 K) | Cp-constrained; maximum Cp errors: Ga2O3 5.01, GeO2 0.069, In2O3 7.26 and SnO 0.001 J/(mol K) |
| TiO2, Cr2O3, V2O3 (l) | 1200 K | |

The seven older rows (SiO2, Al2O3, MgO, CaO, TiO2, Cr2O3 and V2O3) use the
Gibbs-and-entropy endpoint constraint. Their largest absolute Cp error is
1.043 J/(mol K), for Al2O3(l) at 1500–2000 K; their largest Gibbs residual is
1.618 J/mol, for V2O3(l) at 1200–1700 K. The four Cp-constrained rows above
use a different fit. The generic continuation test applies an 8.0 J/(mol K)
ceiling to every row; its largest measured error is 7.258 J/(mol K), for In2O3
(shown as 7.26 in the table). Li2O(l) uses JANAF's complete liquid-branch cells from 700–3000 K
directly; its runtime fit intervals begin at 1200 K. The Cu2O(l) fit uses JANAF
through 2000 K and a NASA H/S-increment tail above it. When selected, a continuation adds a distinct
supercooled-liquid notice to each affected channel's `domain_flags`.

In the 1033–1093 K alkali-injection and Ca-condenser band, the CaO(l), MgO(l),
SiO2(l) and Al2O3(l) extensions are hypothetical references, not predictions
of liquid condensates. Na2O's stable deposit there is crystalline. K2O's
selected 1013 K fusion estimate competes with a 1190 ± 50 K estimate, so its
stable phase there is uncertain.

</details>

### Consistency with the melt constants

Melt activities use the published FC87/SF04 complex-formation constants
relative to pure liquid oxide parents. The default gas conversion uses JANAF
4th-edition parent Gibbs functions and labelled liquid continuations. The melt
constants have not been re-derived or jointly assessed against this parent
dataset. FC87 itself used JANAF parent thermochemistry (Appendix 1, p. 218),
but historical estimates and later source revisions can leave a thermodynamic
consistency limitation. Continuation flags describe the parent rows; they do
not certify the accuracy of the historical melt constants.

The gas reaction definitions hold stoichiometry, not stored equilibrium
constants: `evaluate_gas` recalculates each K from the active parent Gibbs
row, and oxygen balance is computed from the evaluated pressures. The
FC87/SF04 complex log K values live in the separate melt pack and were not
derived from these parent rows. The parent Gibbs differences and resulting
pressure shifts are recorded in the roadmap and changelog; no constant was
re-fitted.

### Reproducing published SF04

The default is not an exact reproduction of published SF04 gas pressures. The
old LAM1987 parent rows are in the opt-in `sf04-published` pack: load its
`condensate.csv` with the shared default `gas-shomate.csv` to reproduce the
prior packaged gas behavior. The former `gas-janaf-parent-liquids-research`
pack is retired because its rows now match the default; no alias is needed.
`SiO2(cr)` stays in both condensate tables because the public
`species_thermo(..., phase="cr")` query reads it. No gas reaction consumes the
crystal row: SF04 uses `SiO2(l)`, matching the melt activities' liquid
standard state.

### Na2O(g) and K2O(g)

These rows are a provisional extension. Their temperature dependence uses the
1000–6000 K NASA Glenn/Gurvich cards; their formation enthalpy and entropy
anchors use Table 4 of [Lamoreaux and Hildenbrand
(1984)](https://srd.nist.gov/JPCRD/jpcrd241.pdf). The NASA and LH84 formation
enthalpies differ by about 15 kJ/mol, so `PROVENANCE.yaml` records the
`lh84_evaluated_with_nasa_cp` certification item and marks both rows as
pending KEMS certification. At 2000 K the NASA-card gas-anchor gaps are
0.154 dex for Na2O(g) and 0.526 dex for K2O(g), with a further 0.668 dex
Na2O(g) parent-scale gap to the LH84 Table 2 liquid.

For the README basalt, the new-channel magnitude is:

| T (K) | fO2 | p(Na2O)/p(Na) | p(K2O)/p(K) |
|---:|---:|---:|---:|
| 1800 | 1e-10 | 8.08372e-10 | 2.49441e-11 |
| 1800 | 1e-6 | 8.08372e-9 | 2.49441e-10 |
| 2200 | 1e-10 | 5.14287e-9 | 1.85812e-10 |
| 2200 | 1e-6 | 5.14287e-8 | 1.85812e-9 |
| 2600 | 1e-10 | 1.80300e-8 | 7.29821e-10 |
| 2600 | 1e-6 | 1.80300e-7 | 7.29821e-9 |

### Comparing with VapoRock

Set `OPENIMCC_VAPOROCK_ROOT` explicitly to compare with an existing VapoRock
installation; it overrides both packaged tables. VapoRock's condensate table
has no TiO2(l), Cr2O3(l), V2O3(l) or NbO2(l) rows, so under the override a
default call returns the other channels. Caller-supplied Cr2O3, V2O3 or NbO2
activities opt into their channels.

## Thermal ions

Ions are opt-in. `evaluate_gas(..., include_ions=True)` solves charge balance
on the default neutral gas set, then appends the ions below. The default call
stays neutral-only and returns the same mapping as before. Ion rows cover
1200–3000 K, and their domain flags include the neutral and charge-species
source rows.

With every parent supplied, the 572-species set has 486 neutrals and 85 ions
plus e−(g):

| Kind | Species | Source |
|---|---|---|
| Fitted cations | Na+, K+, Ca+, Li+, Rb+, Cs+, Cs2O+, Pb+, Sn+, Ga+, Ge+, B+, Zn+, Cd+, Bi+, Mn+, Ni+, Co+, Ag+, Mo+, W+, Ba+, Sr+, Zr+, Sc+, Hf+, Th+, Hg+, Au+, Pd+, Pt+ | Source ion rows; provenance class `janaf_fitted_ionisation` for JANAF rows and `nasa_glenn_fitted` for NASA cards |
| Derived cations (`FLAGGED`, `DERIVED`) | La+ through Lu+ except Pm, plus Y+, U+, Ru+, Rh+, Ir+ | Neutral gas row plus NIST ASD first ionization energy and neutral and cation electronic partition functions from listed levels below 25,000 cm⁻¹ |
| Anions | Na−, K−, O−, O2−, Al−, AlO−, AlO2−, Fe−, Si−, Ti−, KO−, NaO−, Cr−, V−, Nb−, Li−, LiO−, Rb−, Pb−, Ga−, B−, BO−, BO2−, Cs−, Cu−, Zn−, Ag−, Mo−, W−, Zr−, Ni−, Co−, Hf−, Au−, Pt−: every available negative ion whose neutral is present | Source ion rows |
| Electron | e− | JANAF electron table |

For the derived rows, the level cutoff keeps the listed low terms; the source
record flags that the bound-level sets are not asserted complete. Their
per-element C3 share screens are in `docs/project/ROADMAP.md`.

`gas_species` requests use the full default neutral set for the charge closure,
then keep the requested neutral and charge channels. If an ion is requested
without `include_ions=True`, it is listed in `omitted_channels` with the opt-in
reason; requested neutral channels are still returned.
`evaluate_gas_oxygen_balance` uses neutral channels by default. With
`include_ions=True` it recalculates charge closure at
each trial pressure and counts positive ions as ambipolar ion/electron pairs;
negative ions are excluded from the effusion balance. See
[`docs/guide/gas-saturation.md`](gas-saturation.md).

### Standard states and charge closure

JANAF gives neutral gases, ions and electrons the same ideal-gas standard
state, `p° = 0.1 MPa = 1 bar`. Its electron table uses a monatomic ideal-gas
reference and tabulates `H°(T)-H°(0)`; ionic formation functions use JANAF's
elemental reference states. The fitted rows use the printed ion tables with
the electron row; they do not apply the +6.197 kJ/mol adjustment some
ion-table notes specify when converting to a convention that excludes the
electron. For `M(g) = M+(g) + e-(g)`,
`K_M = exp[-(G(M+) + G(e-) - G(M))/(R T)]`. The derivation and unit check are
in `openimcc.gas`; the JANAF convention is described in the
[NIST-JANAF introduction](https://janaf.nist.gov/pdf/JANAF-FourthEd-1998-1Vol1-Intro.pdf).

The charge closure keeps the melt-buffered neutral pressures fixed. For each
available JANAF-supported negative ion `A-` whose neutral is present,
`K_A = p(A-)/(p(A) p(e-))`; electroneutrality then gives
`p(e-) = sqrt(sum(K_M p(M)) / (1 + sum(K_A p(A))))`. All listed anions enter
the fitted charge balance regardless of their individual attachment-term size.

For `Cu + e- = Cu-`,
`Kp = (p°/kBT) * (Z-/2Z0) * (h²/(2πme kBT))^(3/2) * exp(EA/kBT)`. The first
factor has units m^-3 and the electron translational factor m^3, so Kp is
dimensionless. This is the inverse of the cation Saha form in `openimcc.gas`;
detailed balance gives `K_attach(Cu)*K_ion(Cu-)=1`.

### Ion source checks

<details>
<summary>Saha and attachment checks per ion</summary>

| Ion | Check | Result |
|---|---|---|
| Na+ | Fitted K at 1500 K versus JANAF and ground-state Saha (g(Na+)/g(Na) = 1/2, chi = 5.13907696 eV) | 1.58211e-16, matching JANAF log Kf = −15.801; Saha gives 1.57265e-16. The 0.60% gap comes from the JANAF tabulated thermochemistry, not the fit; Na's first excited level at 2.10 eV adds under 3e-7 to its partition function at 1500 K ([NIST Atomic Spectra Database](https://physics.nist.gov/PhysRefData/Handbook/Tables/sodiumtable5_a.htm)). |
| W+ | JANAF W-006/W-005 versus NIST IE 7.86403 eV = 758.764 kJ/mol | 0 K ionization enthalpy 770.396 kJ/mol (11.632 kJ/mol, 0.121 eV higher); ionization entropy about 12 J/(mol K) above the NIST ASD partition functions, which carries the fitted/Saha ratio from 0.937 at 1500 K to 2.15 at 3000 K. The full ASD level list changes it by <0.004. Kept. |
| Cu+ | JANAF Cu-006 | Declined: fitted/Saha ratios 1666.15 and 1656.61 at 1500 and 2500 K, from an anomalous entropy in the published table. |
| Cu− | Attachment form above with NIST WebBook [EA(Cu)=1.23578 eV](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7440508&Mask=1020), Cu:Cu− ground weights 2:1 | Fitted/attachment ratios 0.941424 and 0.958988 at 1500 and 2500 K. Cu-007 implies EA about 1.227 eV (1.22798 and 1.22676 eV); the ~0.009 eV vintage difference is consistent with the JANAF evaluation. A 0.01 eV shift changes K by 1.08 and 1.05, supporting the test's 10% tolerance. Both Cu records stay in the ledger unchanged. |
| In+ | NASA card versus [NIST's 5.78636 eV ionisation energy](https://physics.nist.gov/PhysRefData/Handbook/Tables/indiumtable1.htm) | Declined: dfH298 6996.425 J/mol versus 240700 J/mol for neutral In; fitted Kion 5.293e9 at 1500 K and 6.870e6 at 2500 K against ground-term Saha 3.505e-19 and 7.514e-11 (ratios 1.510e28 and 9.143e16). No coefficient was adjusted; neutral In channels remain. |
| Ga− | Fitted versus reference attachment | 0.369 and 0.568 at 1500 and 2500 K (low by factors 2.71 and 1.76): a known source-vintage limit. |
| Th+ | Burcat card from Gurvich's 1992 table, paired with the Pankratz neutral | Composition TH 1, E -1 and HF0/HF298 identify singly ionized Th; the header CAS label “Th+4” conflicts with them. On the 597.2 kJ/mol neutral anchor the ionization energy is 12.486 kJ/mol below NIST ASD, contributing +12.486 kJ/mol to RT ln(K_pair/K_Saha); thermal-function and level-population terms add +6.261 kJ/mol at 1500 K and +7.037 kJ/mol at 2500 K, giving ratios 4.496 and 2.558. The Pankratz neutral anchor is 4.8 kJ/mol below Burcat's 602.0 kJ/mol. |
| Hf+, Hf− | NIST ASD levels, ionization energy and electron affinity | Measured source ratios recorded in provenance. |
| KO− | [JANAF table K-009](https://janaf.nist.gov/tables/K-009.html) | Used as published. |

</details>

### C3 screen and ion shares

<details>
<summary>Screen results</summary>

Screen: README basalt plus Cr2O3, V2O3 and NbO2 activities of 1e-3,
1200–3000 K, fO2 = 1e-12–1e-4. The positive-ion share criterion is 1e-4.

| Species | Quantity | Maximum |
|---|---|---:|
| O2− | Attachment term `K_A p(O2)` (1200 K, fO2 = 1e-4) | 4.14e-4 |
| AlO2− | p(AlO2−)/p(AlO2) | 6.46 |
| KO− | p(KO−)/p(KO) | 1.48e-3 |
| Cr− | Charge-balance term `K_A p(A)` | 8.53e2 |
| V− | Charge-balance term `K_A p(A)` | 0.385 |
| Nb− | Charge-balance term `K_A p(A)` | 8.91e-4 |

Largest charge-balanced ion shares, with parents at activity 1e-3 and
fO2 = 1e-4, inside the 1-bar neutral-pressure domain:

| Element | Share | Where | Against 1e-4 |
|---|---:|---|---|
| Cs | 1.342e-4 | 2000 K | Above |
| Cu | 3.257e-5 | 2800 K | Below |
| Sn | 3.402e-8 | 2800 K | Below |
| B (cation + anion) | 1.252e-2 | 2800 K | Above |
| Ga, Ge | | | Pass |

</details>

### Ion ratios for the README basalt

At fO2 = 1e-10, the fitted atomic-ion ratios and electron pressure are:

| T (K) | p(Na+)/p(Na) | p(K+)/p(K) | p(Ca+)/p(Ca) | p(e−) (bar) |
|---:|---:|---:|---:|---:|
| 1500 | 1.26401e-5 | 6.04931e-3 | 2.68168e-8 | 1.25166e-11 |
| 2000 | 4.60159e-5 | 4.70024e-3 | 6.42409e-7 | 1.46320e-7 |

Rows at 2500 K and 3000 K are omitted: their summed neutral pressures are
7.65 bar and 2.50e6 bar, above the 1-bar ideal-gas validity ceiling. Opt-in ion
results above that ceiling carry a domain flag; they are returned for
inspection, but the ideal-gas charge closure is not credible there.

## Uncertainty

`ImccResult.uncertainty` and `ImccGasResult.uncertainty` map each activity or
pressure to a record with `sigma_dex`, named random `terms`, separate
`systematic` intervals, and `unquantified` sources. Shared random source names
are combined before root-sum-square; systematic intervals stay out of
`sigma_dex`. `sigma_dex` covers only the quantified contributions in `terms`,
so any non-empty `unquantified` list makes it a lower bound on the true
standard uncertainty. Systematic intervals sit outside sigma. Combine them
conservatively with random uncertainty, for example by adding the largest
absolute interval endpoint to `k * sigma_dex` (sum absolute bounds when there
are multiple intervals); do not root-sum-square them with sigma. A physical
zero has `uncertainty=None` and a corresponding entry in
`uncertainty_reasons`; a missing gas input remains an omitted channel.

When a parent activity has no attached uncertainty, such as on an
activity-only call without `composition_wt_pct`, the gas record lists
`parent_activity` as unquantified. Supplying a composition does not attach
uncertainty to arbitrary caller-supplied activity values.

Pass `sigma_log_fo2` in dex and `sigma_T` in kelvin to `evaluate_gas()` to
quantify caller-input terms. `None` treats that input as exact and records it as
unquantified. Gas K temperature sensitivity uses ΔH°/(R T² ln 10). When a melt
composition is supplied, activity temperature sensitivity is unquantified
because its finite-difference check would require two additional nonlinear
melt solves per gas evaluation. Thermodynamic fit residuals are not treated as
uncertainties. The default SiO(g) JANAF ±8.4 kJ/mol source band is retained as a
systematic interval; a selected ATcT SiO row uses its recorded enthalpy sigma.

For unmodelled melt traces, each positive major activity also carries a
class-weighted systematic estimate. Its trace-temperature extrapolation and
uncalibrated-class contributions are named in the record.

Returned trace or parent activities above 1 relative to the pure-liquid
standard carry an `activity_exceeds_pure_liquid_standard` flag and the
unquantified `law_breakdown` token. The computed activity is retained; the
flag reports that the dilute law is invalid or the phase may be saturated.
