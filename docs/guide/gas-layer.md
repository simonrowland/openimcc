# Gas layer

`openimcc.gas` turns caller-supplied parent activities into equilibrium gas
partial pressures; this page lists its channels, parent conventions and data
sources.

- [Channels](#channels)
- [Gas-parent inputs: S, H, C, N and halogens](#gas-parent-inputs-s-h-c-n-and-halogens)
- [Metal-gas channels](#metal-gas-channels)
- [Phosphorus](#phosphorus)
- [Trace oxide parents](#trace-oxide-parents)
- [Rare earths, Mn, Ni and Co](#rare-earths-mn-ni-and-co)
- [Packaged tables and parent data](#packaged-tables-and-parent-data)
- [Thermal ions](#thermal-ions)

## Channels

`openimcc.gas` computes equilibrium partial pressures for the SF04 gas set
plus the titanium channels, screened Al/Si association channels, Cr channels,
and caller-supplied Ta/Be/Tl/V/Nb/P/S/Li/Rb/Pb/Cs/Cu/Sn/Ga/Ge/B/In/Te/Se/As/Sb/Ag/Ba/Sr/Zr/Ni/Co/Sc/U/Th/Hf/La/Ce/Pr/Nd/Sm/Eu/Gd/Tb/Dy/Ho/Er/Tm/Yb/Lu/Hg/Au/Pd/Pt/Ru/Rh/Ir
channels.

<details>
<summary>Neutral gas species</summary>

Na, Na2, NaO, K, K2, KO, Si, SiO,
SiO2, Fe, FeO, Mg, MgO, Al, AlO, AlO2, Al2O, Al2O2, Ca, CaO, Ti, TiO, TiO2,
Al2, Si2, Si3, Cr, CrO, CrO2, CrO3, V, VO, VO2, Nb, NbO, NbO2, P, P2, P4,
PO, PO2, P4O6, P4O10, S, S2, S3, S4, S5, S6, S7, S8, SO, SO2, SO3, SSO,
Ga, GaO, Ga2O,
Ge, GeO, GeO2, B, BO, BO2, B2O, B2O2, B2O3, In, InO, In2O,
Li, LiO, Li2O, Li2O2, Rb, RbO, Rb2O, Pb, PbO, PbO2, Cs, CsO, Cs2O, Cu,
CuO, Cu2, Sn, SnO, SnO2, Te, Te2, TeO, TeO2, Se, Se2, SeO, SeO2, As, As2, As4,
As4O6, Sb, Sb2, Sb4, SbO, Sb4O6, Ag, Ba, BaO, Sr, SrO, Zr, ZrO, ZrO2, NiO, CoO,
Sc, ScO, ScO2, U, UO,
UO2, UO3, Th, ThO, ThO2, Hf, Hg, Au, Pd, La, LaO, Ce, CeO, CeO2, Pr, PrO, Nd, NdO,
Sm, SmO, Eu, EuO, Gd, GdO, Tb, TbO, Dy, DyO, Ho, HoO, Er, ErO, Tm, TmO,
Yb, YbO, Lu, LuO, Pt, PtO2, Ru, Rh, Ir,
Ta, TaO, TaO2, Be, BeO, Be2, Be2O, (BeO)2, (BeO)3, (BeO)4, Tl, Tl2O,
Na2O, K2O, Ta2O5, BeO, Tl2O, O and O2.

</details>

Ta channels use Ta2O5, Be channels use BeO (including Be2(g)), and Tl
channels use Tl2O as their caller-supplied parent activities.

## Gas-parent inputs: S, H, C, N and halogens

### Sulfur

The sulfur channels activate only when the caller supplies `S2` fugacity as
`a(S2) = f(S2)/p°` on JANAF's 1-bar `S2(g)` reference. OpenIMCC does not
provide a sulfur melt-side activity model for pyrolysis temperatures.

### Hydrogen, carbon and nitrogen

Hydrogen channels use `a(H2) = f(H2)/p°` on JANAF's 1-bar `H2(g)` reference;
nitrogen channels use the same convention for `N2`. Carbon uses `a(C)` relative
to JANAF graphite `C(cr)`, with pure graphite at unit activity. These caller
quantities are pressure ratios or activities, not melt-oxide activities.
Convert a specified water fugacity outside the package with
`a(H2) = f(H2O)/(K fO2^1/2)`, and convert a specified carbon-dioxide fugacity
with `a(C) = f(CO2)/(K fO2)`. The gas layer holds `a(H2)` or `a(C)` fixed as
`fO2` changes; it does not solve a hydrogen or carbon inventory. The H, C, and
N families are omitted unless their parent key is supplied. HCl, HF, HBr, and
HI use JANAF gas rows and require both `H2` and their corresponding diatomic
halogen key; they have zero oxygen demand.
The excluded H/C/N species are HO2, H2O2, C(g), carbonates, N2O, and NO3.

For example, at 1800 K with `fO2 = 1e-8 bar`, the JANAF-fitted CO2 equilibrium
constant gives `a(C) = 3.15011592e-6` for a 10 mbar CO2 sweep through
`a(C) = f(CO2)/(K fO2)`. This calculation pins `fO2`; the oxygen-balance
solver is not used to set it.

### Halogens

The halogen channels use the same gas-parent input convention: supply
`a(Br2)`, `a(I2)`, `a(Cl2)`, and/or `a(F2)` as `f(X2)/p°`, with `p° = 1 bar`.
These dimensionless fugacity ratios activate each available elemental pair
(Br2/Br, I2/I, Cl2/Cl, F2/F), alkaline-earth halides using caller-supplied
`a(CaO)`, `a(MgO)`, `a(SrO)`, or `a(BaO)`, and Li/Rb/Cs halides using the
existing `a(Li2O)`, `a(Rb2O)`, or `a(Cs2O)` liquid parents. Alkali-halide
pressures use the oxide activity and diatomic halogen activity. No
halogen family is returned when its diatomic gas activity is omitted. Elemental
rows use JANAF gas functions on the 1-bar standard state. Halide product rows
use the cited JANAF or NASA Glenn compilation; mixed-compilation channels carry
a computed parent-scale inconsistency band. NaI and (NaI)2 use NASA Glenn gas
functions paired with JANAF Na2O(l), I2(g), and O2(g) partners.

Cl− and F− dissolution, and Br− dissolution or capacity models remain outside
this gas-parent implementation. Li/Rb/Cs channels are available only where
the existing liquid oxide parent is present; no new oxide parents are added.

## Metal-gas channels

Hg(g) uses the caller-supplied metal activity `a(Hg)` relative to liquid Hg;
the liquid row is continued and flagged above its 629.839 K source limit. The
Au(g) and Pd(g) channels use `a(Au)` and `a(Pd)` relative to the stable metal
phase at each temperature, switching from crystal to liquid at 1337 K and
1827 K respectively. These metal-gas channels have no oxygen-fugacity power.
Pt(g) uses `a(Pt)` on the same stable-metal basis, switching at 2042 K. The
PtO2(g) channel uses that activity with an `fO2` exponent of +1, so it
contributes oxygen demand and moves the oxygen-balance root. Its Burcat card's
continuation above 2000 K is flagged.

With `include_ions=True`, the gas result also includes Au+, Au-, Hg+, Pd+,
Pt+, Pt-, and e-. No sourced Ru+, Rh+, or Ir+ functions were found. Ion
channels are opt-in; default gas results remain neutral-only.
For a specified metal-gas fugacity, convert outside the package with
`a(M) = f(M)/(K p°)`, where `K = exp(-(G°(M(g)) - G°(selected metal))/RT)`
and `p° = 1 bar`. The caller activity stays fixed as `fO2` changes.

<details>
<summary>Ru, Rh, Ir, Os and Re</summary>

Ru(g) uses `a(Ru)` relative to the Pankratz stable-metal functions, switching
from crystal to liquid at 2607 K; this monatomic gas channel has no
oxygen-fugacity power.
Rh(g) uses `a(Rh)` relative to the Pankratz stable-metal functions, switching
from crystal to liquid at 2237 K. Rh(g) uses a flagged continuation above its
2000 K source limit; its liquid-parent continuation above 2500 K is also
flagged. This monatomic gas channel has no oxygen-fugacity power.
Ir(g) uses `a(Ir)` relative to the Burcat stable-metal functions, switching
from crystal to liquid at 2720 K. This monatomic gas channel has no
oxygen-fugacity power.

Os(g) uses `a(Os)` relative to the Burcat Os(cr) stable-metal function over
1200-3000 K. The source liquid branch begins at 3300 K, above the runtime
interval; this monatomic gas channel has no oxygen-fugacity power.
OsO4(g) and OsO3(g) are declined because Grimley et al. detected the gases but
could not obtain a temperature-dependent equilibrium relation, and the 1991
study reports reaction/formation enthalpies rather than the temperature-
dependent Cp(T), S(T), or G(T) functions needed for rows.

Re(g) uses `a(Re)` relative to the Pankratz Bulletin 677 Re(cr) function over
1200-2000 K, with a flagged held-Cp continuation to 3000 K. The Re(cr)
reference function also covers 298-1200 K so the measured low-temperature
Re2O7(g) intervals use the B677 parent function in range. Re2O7(g) is a
flagged construction over the Smith measured windows at 503.15-598.15 K and
613.15-633.15 K,
the Battles Re-O equilibrium at 961-1087 K, and the B677 Re2O7 condensed
functions. The Smith pressure-fit scatter is propagated over its measured
windows; the Battles regression uncertainty is carried through the labelled
held-Cp continuation from 1087 K to 3000 K. The B677 Re2O7(l) Cp is held above
its 700 K source limit when reconstructing the high-temperature sublimation
Gibbs function. ReO3(g) is declined because the available evidence is only a
`<3-5%` abundance bound, without a temperature-dependent partial-pressure or
equilibrium function.

</details>

## Phosphorus

The P gas channels now include `P`, `P2`, `P4`, `PO`, `PO2`, `P4O6`, `P4O10`,
and JANAF `PS`. Their parent is a fitted pure-liquid `P2O5(l)` reference from
the Jung-Hudon assessment over 1200-3000 K. Callers supply `a(P2O5)` on this
liquid standard; `PS` also needs caller-supplied `a(S2)` on the JANAF 1-bar gas
standard. The opt-in `evaluate_p2o5_activity(composition_moles, T_K)` estimates
dilute-solute P2O5 activity with Suito & Inoue (1984) Eq. 14 and returns typed
domain notices plus Turkdogan Eq. 13 and Eq. 25 as two comparison regressions,
not an uncertainty interval around Suito; Suito can lie outside their spread.
With or without MnO, P2O5 is not a parent in the default D066 `evaluate()`
result. When P2O5 is present, its helper activity on the Jung-Hudon liquid
standard is reported on the typed trace notice and through
`melt.trace_activities()["P2O5"].activity`. Gas P channels need
that activity supplied explicitly, or need `composition_wt_pct` so
`evaluate_gas()` can resolve it from the composition. For example:

```python
from openimcc import (
    ImccTraceMajorBiasError, evaluate, evaluate_gas, load_gas_datapack,
)

composition = {
    "SiO2": 51.85068, "MgO": 4.78527, "FeO": 13.77307, "CaO": 9.02862,
    "Al2O3": 14.80572, "TiO2": 1.73824, "Na2O": 3.23108, "K2O": 0.78732,
    "P2O5": 0.10,
}
T_K, fO2_bar = 1800.0, 1e-10
melt = evaluate(composition, T_K, basis_type="wt")

# Majors that the trace-bias gate refuses for this P2O5 load are left out.
activities = {}
for name in melt.parent_oxides:
    try:
        activities[name] = melt.activity(name)
    except ImccTraceMajorBiasError:
        pass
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

The helper's validity axes are preserved in the typed trace notice. P2O5
activities from an extension pack remain on the half-P4O10(cr) standard and
cannot be supplied directly to the Jung-Hudon gas parent.
P-gas pressures above 1 bar carry a notice that phosphorus would leave
essentially completely and the fixed-composition dilute equilibrium is not
physical there. See
[`docs/model/p2o5-dilute-solute.md`](../model/p2o5-dilute-solute.md). The default
eight-parent equilibrium does not include phosphorus; the trace helper
provides the estimate when P2O5 is supplied. The extension does not model
Fe-P alloy partitioning or Fe(III) phosphates.

The `sp_extension` melt packs keep their existing `P2O5` rows, whose activity
reference is half `P4O10(cr)`. That crystal-based melt reference is distinct
from the new pure-liquid gas parent; convert chemical potentials before using
an extension-pack activity as `a(P2O5)` for gas calculations.

## Trace oxide parents

Li, Rb, Pb, Cs, Cu, Sn, Ga, Ge, B, In, Te, Se, As, Sb, Ag, Mo, W, Ba, Sr,
Zr, Sc, U, Th, and Hf channels activate when the caller
supplies their parent activity (`Li2O`, `Rb2O`, `PbO`, `Cs2O`, `Cu2O`, `SnO`,
`Ga2O3`, `GeO2`, `B2O3`, `In2O3`, `TeO2`, `SeO2`, `As2O3`, `Sb2O3`, `Ag2O`,
`MoO3`, `WO3`, `BaO`, `SrO`, `ZrO2`, `Sc2O3`, `UO2`, `ThO2`, or `HfO2`) in the
`evaluate_gas` mapping. Activities are caller-supplied; openimcc has no
trace-element activity model and applies no activity coefficients.

Published composition-specific activity-coefficient work is relevant context:
[Borisov (2009)](https://doi.org/10.1134/S0869591109060058) reports alkali
oxide behavior in silicate melts, with Li estimates extrapolated from the
experiments, and [Wood and Wade (2013)](https://doi.org/10.1007/s00410-013-0896-z)
infer PbO activity from metal-silicate partitioning. Those studies' coefficients
are not runtime inputs.

<details>
<summary>As, Sb, Te, In and Se parents</summary>

As(g), As2(g),
and As4(g) are constant-Cp continuation above 1200 K; As4O6(g) is continuation
above 1000 K. SbO(g) uses [Kelley Bulletin 584 Table 30](https://digital.library.unt.edu/ark:/67531/metadc12739/m1/31/)
heat/entropy increments and the [NBS Table 21](https://srd.nist.gov/JPCRD/jpcrdS2Vol11.pdf)
formation-enthalpy anchor; its S298 is inferred from the [Sohn et al. Table V
reaction](https://doi.org/10.1007/s11663-004-0006-8) bridged through [NUREG
Table 12](https://www.osti.gov/servlets/purl/5150148) Sb(g)-Sb(l) values. The
alternate NUREG SbO curve differs by 132.0-149.4 kJ/mol and is recorded as a
non-statistical source-disagreement band; its reference 289 is unidentified.
SbO has a labelled constant-Cp continuation above 2000 K. TeO2(l) is
the Te(IV) parent because Bulletin 672 prints its measured liquid branch; its
constant-Cp continuation above the last printed node is flagged and banded.
In2O3(l) uses its NASA Glenn liquid card from 2186 K with a labelled
constant-Cp continuation down to 1200 K. The As2O3(l), Sb2O3(l), and SeO2(l)
parents retain their flagged tier-4 liquid-from-solid constructions.

The oxide-parent convention does not represent telluride dissolution in
reduced melts. SeO2(l) is a flagged tier-4 construction from the Pankratz
crystal function and the OECD/NEA reviewed fusion inputs; its liquid heat
capacity is the documented crystal-Cp carry-over estimate. Selenium can
dissolve as selenide in reduced melts, which this oxide-parent convention does
not represent. SeO(g) is included from the Pankratz gas table. A second Se+
search found NIST WebBook ionization/appearance data only; JANAF has no
selenium element table, and no evaluated Se+(g) thermal function was located in
NASA Glenn/CEA, Pankratz Bulletins 672/677/696, TSIV/IVTAN, OECD/NEA, or Burcat.
TeO(g) uses the
1200-3000 K Gibbs nodes in NUREG/CR-4308 Table 30, with the later measured
TeO formation enthalpy as its 298 K anchor; provenance records the
55.657 kJ/mol anchor adjustment and the remaining reference-288 citation gap.
Te+(g) is declined because the Burcat/Gurvich candidate's fitted Kion/Saha
ratios are 1.228 at 1200 K and 1.107 at 3000 K against NIST's 9.009808 eV
ionization energy, outside the 2% gate. The NBS tables provide an AsO(g)
298.15 K anchor but no temperature-dependent function; none was located in
JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV/IVTAN, NIST WebBook, OECD/NEA,
or Burcat. As+(g), Sb+(g), and U+(g) have no evaluated thermochemical function in JANAF, NASA
Glenn/CEA, Pankratz Bulletins 672/677/696, TSIV/IVTAN, NIST WebBook, OECD/NEA,
or Burcat. As2O3(l) is a flagged tier-4 construction based on the Pankratz
Table 53 crystal function and the repository's leave-one-out liquid_from_solid
error band. The source has no liquid standard-state function. Sb2O3(l) is likewise
a tier-4 caller-supplied liquid standard constructed from the Pankratz crystal
row: the 928 K marker has no fusion enthalpy, and Bulletin 672 publishes no
liquid function. Sb(g), Sb2(g), and Sb4(g) continue above their source nodes;
Sb4O6(g) continues above 1000 K. Sb+ remains declined because no evaluated
function was located in JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV/IVTAN,
NIST WebBook, OECD/NEA, or Burcat.

</details>

<details>
<summary>Mo and W parents and clusters</summary>

MoO3(l) uses the JANAF liquid branch from its 1074 K crystal/liquid marker
through 2000 K, then a labelled constant-Cp continuation. WO3(l) uses the
JANAF O-066 liquid cells through 3000 K, including its printed supercooled
cells below the 1745 K II/liquid marker. These parent activities are supplied
by the caller on their 1-bar liquid standard states.

The same header-anchor distinction described under
[NASA liquid cards](#nasa-liquid-cards-and-alkali-and-coinage-metal-parents)
applies to the MoO3(l) card NG-1701 and
WO3(l) card NG-2013. Their liquid-fitter card-G differences from JANAF are
+0.970 and −10.240 kJ/mol at 2000 K; the header-anchored differences are
−22.893 and −39.920 kJ/mol. The liquid-card comparison ledger records both
definitions, and the JANAF parent rows remain selected. The NASA-only clusters
(MoO3)2–5(g) are paired with JANAF MoO3(l), and (WO3)5(g) with JANAF WO3(l).
Their provenance bands report n times the absolute parent card-G scale gap in
J per mole of cluster formula, at each defined comparison temperature; at 2000 K this
is 1.940–4.850 kJ/mol for the Mo clusters and 51.199 kJ/mol for the W pentamer,
a +1.34 dex pressure shift. The WO3(l) card is undefined below 1747 K, so the
W pentamer band is explicitly undefined at 1200 and 1500 K rather than
extrapolating that card.

</details>

<details>
<summary>Sc, U, Th and Hf parents</summary>

Sc(g), ScO(g), ScO2(g), and U(g), UO(g), UO2(g), UO3(g) use NASA Glenn
functions with caller-supplied Sc2O3(l) and UO2(l) activities; Sc+(g) is
available only with ions requested. Sc2O3(l) uses its liquid card from 2762 K
with a labelled constant-Cp continuation below. UO2(l) uses a labelled
continuation from its 3123 K liquid card throughout the 1200–3000 K runtime
domain; Bulletin 672 prints its melting marker at 3115 K. Sc2O3(l) and UO2(l)
are the only sourced Sc and U oxide liquid parents in the checked compilations;
no alternate oxide liquid parent is offered. The Sc2O3 liquid branch differs
from Bulletin 672 and is banded in provenance. UO3 formation consumes 1/2 O2.
No evaluated U+ thermo function was located.

The Th, ThO, and ThO2 gas rows use
Pankratz Bulletin 672, printed pp. 423, 424, and 426; ThO2(cr) on p. 425 is the
selected oxide parent because no other thorium oxide liquid row was located.
ThO2(l) is a hypothetical supercooled tier-4 liquid_from_solid standard over
1200–3000 K, using the reviewed 3650 K fusion inputs and constant-last-Cp
crystal continuation above 2500 K. The opt-in Th+ row uses the Burcat card
based on Gurvich's 1992 thermal table. Its composition TH 1, E -1 and HF0/HF298
values identify singly ionized Th; the header CAS label “Th+4” conflicts with
those card fields. The Pankratz neutral/Burcat cation pair combines sources.
On the selected 597.2 kJ/mol neutral anchor, its ionization energy is 12.486
kJ/mol below NIST ASD. This contributes +12.486 kJ/mol to RT ln(K_pair/K_Saha);
the remaining thermal-function and level-population terms contribute +6.261
kJ/mol at 1500 K and +7.037 kJ/mol at 2500 K, producing ratios 4.496 and
2.558. Separately, the Pankratz neutral anchor is 4.8 kJ/mol below Burcat's
602.0 kJ/mol neutral anchor.
Activities are caller-supplied and no activity coefficients are applied.

The
Hf(g) row uses JANAF Hf-006; opt-in Hf+ and Hf- use JANAF Hf-007 and Hf-008.
Pankratz Bulletin 672 p. 188 supplies HfO2(cr) through 1800 K. HfO2(l) is a
tier-4 construction using the measured Hong et al. (2018) fusion enthalpy
61 +/- 10 kJ/mol and 3073.15 K melting point, with a labelled constant-Cp
crystal continuation above 1800 K. Hf+ and Hf- are checked against NIST ASD
levels, ionization energy, and electron affinity; their measured source ratios
are recorded in provenance. The Hf gas and oxide parent use different compilations, so the
apparent-G comparison is recorded as a source-scale band. No HfO(g) or
HfO2(g) functions were found in the checked JANAF, NASA, Pankratz, TSIV,
NIST WebBook, OECD/NEA, or Burcat sources.

</details>

<details>
<summary>Ba, Sr and Zr parents</summary>

BaO(l), SrO(l), and ZrO2(l) use their
printed JANAF liquid branches. JANAF
marks crystal/liquid transitions at 2286 K, 2938 K, and 2950 K respectively.
Ba-035's glass cells below 1600.010 K and its printed supercooled-liquid cells
from 1700 through 2200 K are retained as source data.
BaO and SrO are selected over other oxidation states because those are the
available JANAF liquid parent rows. ZrO(g)'s JANAF G_app is retained despite
its disagreement with the NASA Glenn card; the temperature differences are
recorded in gas provenance.

</details>

### NASA liquid cards and alkali and coinage-metal parents

Li2O(l),
Cu2O(l), and PbO(l) use JANAF liquid rows. Rb2O(l), Cs2O(l), SnO(l),
Ga2O3(l), GeO2(l), and In2O3(l) use NASA Glenn CEA liquid cards.
Constant-Cp continuations cover SnO(l) from 1200–1250 K and the Ga2O3, GeO2,
and In2O3 parents down to 1200 K. SnO is selected over the later-starting
SnO2(l) card. Cu2O(l) is the Cu(I) parent because JANAF provides its liquid
row. PbO(l) is the Pb(II) parent; no evaluated PbO2(l) row was found. No
CuO(l), Cu2O(g), or Sn2O2(g) source was found.

Ag(g) and
opt-in Ag+(g) and Ag-(g) use NASA Glenn cards because JANAF has no silver
tables; the Pankratz Ag(g) row is retained for a G_app comparison over its
1800–2000 K source range. Ag2O(l) is a flagged tier-4 construction from the
Pankratz crystal table, which marks decomposition near 500 K and has no liquid
function. Ag2(g) and AgO(g) were not located in the checked NASA Appendix D or
Bulletin 672 tables. The Ag2O-parent convention requires caller-supplied
activity and does not represent silver dissolved as metal in reduced melts.
The Ag2O(l) construction extends the +800 K-calibrated tier-3 band slope about
1500–2500 K past the source's decomposition region near 500 K.

NASA CEA gas cards use the same
1 bar standard pressure as JANAF, while NASA liquid cards retain their
published pure-liquid 1 atm reference. The printed liquid-card formation
enthalpies are crystal anchors for NG-1643, NG-1801, NG-1842, NG-1844,
NG-1848, NG-1850, NG-12403, NG-12434, NG-12662, NG-1701 and NG-2013; liquid
functions start above the crystal reference state. NASA's [coefficient report](https://ntrs.nasa.gov/api/citations/20020085330/downloads/20020085330.pdf)
defines the NASA-9 H/(R·T) polynomial; including b1 gives the assigned
element-reference enthalpy directly, so
G_app(T)=H_card(T)-T·S_card(T). A liquid-card value extrapolated to 298.15 K
does not replace the assigned formation enthalpy. The JANAF-style expression
dfH298+[H(T)-H(298.15 K)]-T·S(T) agrees only when H_card(298.15 K) equals
dfH298.

<details>
<summary>JANAF versus NASA: Li2O, PbO and Cu2O liquids</summary>

Where the JANAF and NASA Cu2O(l) functions overlap, compare
`G_app = dfH298 + (H-H298) - T·S`, using the crystal anchor for the NASA card.
The values below are NASA minus JANAF; JANAF remains selected through its last
printed liquid node at 2000 K. The NASA H/S tail is anchored to that JANAF node.

| T (K) | Li2O ΔG (kJ/mol) | PbO ΔG (kJ/mol) | Cu2O ΔG (kJ/mol) |
|---:|---:|---:|---:|
| 1800 | −4.098 | −0.002 | −0.013 |
| 2000 | −3.462 | −0.016 | −0.007 |
| 2500 | −2.171 | −0.048 | — |
| 3000 | −1.242 | −0.079 | — |

Li2O also differs in liquid Cp (103.999 versus 100.416 J/(mol·K)) and entropy
(ΔS −3.37 to −1.54 J/(mol·K)); JANAF remains selected. PbO extrapolated NASA
liquid H(298.15 K) is −202.139 kJ/mol versus JANAF −202.249 kJ/mol, while ΔH
over the overlap is about 0.11 kJ/mol and ΔS about 0.063 J/(mol·K). JANAF
remains selected. O-007 ends at 2500 K, so the required PbO tail anchors
ΔH = ΔS = ΔG = 0 there; against continuing JANAF Cp = 65 J/(mol·K), its
ΔG at 3000 K is 0.017 J/mol. Cu-020 ends at 2000 K; the Cu2O tail anchors its
NASA H/S increments there and does not apply a pressure correction because no
liquid molar volume is included.

</details>

### Ga, Ge, B and In

Ga, Ge, B and In channels use caller-supplied Ga2O3, GeO2, B2O3 and
In2O3 activities. No activity model or activity-coefficient values are
provided. These are the available source-rated liquid parent rows for their
gas reactions; lower-oxidation-state gases remain channels balanced against
O2. JANAF has no liquid parent row for Ga2O3, GeO2 or In2O3, so their NASA CEA
liquid cards are used. Their first liquid-card nodes (2080, 1388 and 2186 K)
are not interpreted as melting markers. These caller activities are relative
to the cards' published pure-liquid standard states at 1 atm. Labelled
constant-Cp continuations extend those rows to 1200 K; the direct card fits use
G_app=H_card(T)-T·S_card(T). The B2O3(l) parent uses
JANAF table B-096: its
text marks crystal-to-liquid at 723 K, and the first complete liquid thermal
node is 800 K. Its printed liquid cells are fitted directly. No other parent
oxidation state is offered for these four elements because no other evaluated
liquid row was identified in the checked sources.

<details>
<summary>JANAF versus NASA comparison and fit residuals</summary>

Where JANAF and NASA cards both provide a function, the selection uses JANAF.
The comparison below is NASA G_app(T) minus JANAF G_app(T), in J/mol, at
1800, 2000, 2500 and 3000 K, calculated from each source's assigned enthalpy
and entropy. The full source Gibbs values and identifiers
are in the provenance ledger. Gas standard states are 1 bar; for B2O3(l),
JANAF is 1 bar and the NASA CEA card is its published 1 atm liquid reference,
with no pressure correction.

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

The new parent-liquid fit residual maxima are 5.362 and 2.356 J/mol for the
B2O3 runtime intervals 1200–1500 K (fit to 800–1500 K source nodes) and
1500–3000 K; 6.058 and 1.162 J/mol for the Ga2O3 continuation and direct
interval; 25.145, 4.530 and 0.051 J/mol for the GeO2 continuation and two
direct intervals; and 10.793 and 0.591 J/mol for the In2O3 continuation and
direct interval. The lower branches are generated continuations, not source
data; direct NASA-card fit residuals remain below 10 J/mol.

</details>

Opt-in trace ions add Ga+, Ge+, B+, Ag+, Ga−, B−, BO− and BO2−; BO− uses a
NASA CEA card because no JANAF BO− table is available. The source-based C3
screen passes for Ga and Ge. B's combined cation and anion share reaches
1.252e-2 at 2800 K and exceeds the 1e-4 criterion. The NASA In+ card is
retained as a source but declined: its dfH298 is 6996.425 J/mol versus
240700 J/mol for neutral In, and its fitted Kion is 5.293e9 at 1500 K and
6.870e6 at 2500 K. [NIST's 5.78636 eV ionisation energy](https://physics.nist.gov/PhysRefData/Handbook/Tables/indiumtable1.htm)
gives ground-term Saha
values 3.505e-19 and 7.514e-11; the fitted-to-Saha ratios are 1.510e28 and
9.143e16. No source coefficient was adjusted, and neutral In channels remain
available.

### Zn, Cd and Bi

Optional Zn, Cd and Bi channels cover 1200–3000 K with caller-supplied ZnO,
CdO and Bi2O3 activities. Zn(g) uses JANAF; the NASA Zn atom and Zn+ cards are
recorded as G_app comparisons, with JANAF retained. The JANAF catalogue has no
Cd table, so Cd(g) and Cd+ use NASA Glenn cards. ZnO(g), Bi(g), Bi2(g), BiO(g)
and CdO(g) use their cited published tables; CdO(g)'s source is explicitly an
estimate. ZnO(l) and CdO(l) are flagged tier-4 `liquid_from_solid`
constructions. Their fitted crystal-Cp extensions, construction input ranges
and measured bands are recorded per row. Bi2O3(l) uses the printed Pankratz
Table 82 liquid branch, followed by a flagged constant-Cp continuation above
its last liquid node. No activity model or activity coefficients are supplied.

## Rare earths, Mn, Ni and Co

<details>
<summary>La to Lu</summary>

La(g) and LaO(g) use the caller-supplied La2O3(l) activity; the selected
La2O3 liquid branch comes from Konings et al. Table 88, with its printed
constant-Cp liquid continuation flagged as supercooled below 2577 K.
The Ce, Pr, and Nd element and monoxide channels use caller-supplied sesquioxide
liquid activities. CeO2(g) uses caller-supplied CeO2(l), selected from the same
Konings Tables 88–89 by its matching oxidation state. Its liquid branch is
flagged as supercooled below 3083 K. PrO2 and PrO1.833 are crystal rows that
decompose and provide no liquid parent. Parent activities are supplied by the
caller; the gas layer applies no activity model or activity coefficients.

Sm(g) and SmO(g) use caller-supplied Sm2O3(l), selected because Konings Table
88 provides their liquid functions. Sm uses the complete B-form anchor because
the C form has no printed S298. Eu uses Eu2O3(l) as its parent; EuO(cr) and
Eu3O4(cr) have no liquid rows, and this oxide-parent convention does not
represent Eu2+ melt speciation. Gd uses the C branch only through its 1473 K
transition to B; the B branch has no independent 298.15 K anchor. Tb, Dy,
and Ho use their C→B→H→liquid chains; Er, Tm, and Yb use C→H→liquid; Lu
uses its crystal-to-liquid chain. Skipped polymorphs are absent. The 1590 K
Dy2O3, 1680 K Tm2O3, and 1365 K Yb2O3 markers are solid transitions, not
fusion. TbO2 decomposes and is not a parent. Reduced melts can contain Yb2+;
the caller-supplied Yb2O3 activity does not model that speciation. Activities
are caller-supplied; no activity model or activity coefficients are provided.

</details>

### Manganese

The Mn channels use public Mn(g), MnO(g) and opt-in Mn+(g) rows with a
caller-supplied MnO(l) activity. MnO(g) is fitted to IVTAN Table 1436
(tier 3); the table prints accuracy class 4-E and formation enthalpies of
155.620 kJ/mol at 298.15 K and 156.096 kJ/mol at 0 K. The cited page does not
quantify a numeric uncertainty band.
MnO(l) covers 1673–2000 K and reuses the redox pack's tier-4
`liquid_from_solid` construction and input record: the TSIV Table 1435 crystal
function, measured Tm = 2120 ± 20 K, and tier-3 fusion-entropy and liquid-Cp
estimates. The parent is supercooled throughout this runtime interval. Its
shared construction band is 5.754 kJ/mol at 1673 K and 2.520 kJ/mol at 2000 K;
the fitted-row Gibbs residual is 0.186 J/mol. The 10 J/mol on-node fit gate
applies, and the row provenance records the input band and supercooled flag.
No activity model or activity coefficients are supplied.

### Nickel and cobalt

Ni(g), NiO(g), Co(g), and CoO(g) use
caller-supplied NiO(l) and CoO(l) activities. The liquid parents use the
estimated phase-paired branches from TSIV Volume IV Tables 2026 and 1334
(tier 3), with labelled liquid-function continuations below their 2228 K and
2090 K source limits. NiO(g) uses the tier-2 NASA Glenn card; its disagreement
with Bulletin 672 is carried as a measured source band. CoO(g) uses TSIV
Volume IV Table 1335 (accuracy class 4-F). Ni+/Ni− and Co+/Co− are available
only when ions are requested. No activity model is supplied.

## Packaged tables and parent data

The default tables ship in `openimcc.data.gas` and are loaded through
`importlib.resources`, so a release `pip install "openimcc[gas]"` works without a
neighbouring checkout. The gas Shomate rows are deterministic fits to vendored
NIST-JANAF 4th-edition records and NASA Glenn CEA coefficient cards; the
condensate rows retain their source-attributed Lamoreaux/Hildenbrand, JANAF,
and NASA coefficients. TiO2(l), Cr2O3(l), V2O3(l), NbO2(l), Na2O(l),
Li2O(l), PbO(l), Cu2O(l), and B2O3(l) are fitted from JANAF liquid tables by
the same generator. Rb2O(l), Cs2O(l), SnO(l), Ga2O3(l), GeO2(l), and In2O3(l)
use NASA CEA liquid cards.
Row-level source hashes, methods, temperature ranges, fit residuals, Cp errors,
and Gibbs/entropy seams are in `src/openimcc/data/gas/PROVENANCE.yaml`.
The packaged source records used to fit the gas rows are retained in
`data-src/janaf/` and included in source distributions, not the runtime wheel.
NIST SRD 13 is public data, and the publication attributions are recorded in
`NOTICE`.

<details>
<summary>Constant-Cp liquid continuations</summary>

The default table adds explicitly labelled
constant-Cp continuations for TiO2(l), Cr2O3(l), V2O3(l), SiO2(l), Al2O3(l),
MgO(l), CaO(l), Ga2O3(l), GeO2(l), In2O3(l), and SnO(l), down to 1000 K
for SiO2(l), Al2O3(l), MgO(l), and CaO(l), and 1200 K for the other rows.
Li2O(l) uses JANAF's complete liquid-branch cells from 700–3000 K directly;
its runtime fit intervals begin at 1200 K. The Cu2O(l) fit uses JANAF through
2000 K and a NASA H/S-increment tail above it. These continuations are
generated extrapolations, not source data. The four 1000–1200 K oxide
continuations constrain Gibbs energy and entropy at their upper endpoint; the
seven older continuations use the same Gibbs-and-entropy endpoint constraint.
For those seven the maximum Cp error is 1.043 J/(mol K) and the maximum Gibbs
residual is 1.618 J/mol; the four 1000–1200 K fits have Gibbs residuals of
1.262 (SiO2), 3.901 (Al2O3), 1.387 (MgO), and 0.824 J/mol (CaO) against their
constant-Cp targets. The four other continuations retain their
Cp-constrained fits; maximum Cp errors are 5.01 (Ga2O3), 0.069 (GeO2), 7.26
(In2O3), and 0.001 J/(mol K) (SnO). The generic continuation test applies one
8.0 J/(mol K) ceiling to every row; the largest measured error is 7.258
J/(mol K) for In2O3. When selected, continuations add a distinct
supercooled-liquid notice to each affected gas channel's `domain_flags`. In
the 1033–1093 K alkali-injection and Ca-condenser band, the CaO(l), MgO(l),
SiO2(l), and Al2O3(l) liquid extensions are hypothetical references, not
predictions of liquid condensates. Na2O's stable deposit in this band is
crystalline. K2O's selected 1013 K fusion estimate is accompanied by a
competing 1190 ± 50 K estimate, so its stable phase remains uncertain there.

</details>

### Consistency with the melt constants

Melt activities use the published FC87/SF04 complex-formation constants
relative to pure liquid oxide parents. The default gas conversion uses JANAF
4th-edition parent Gibbs functions and labelled liquid continuations; the melt
constants have not been re-derived or jointly assessed against this particular
parent dataset. FC87 itself used JANAF parent thermochemistry (Appendix 1,
p. 218), but historical estimates and later source revisions can leave a
thermodynamic consistency limitation. This default is not an exact reproduction
of published SF04 gas pressures. Use `sf04-published` to reproduce the prior
packaged gas behavior. Continuation flags describe the parent rows; they do
not certify the accuracy of the historical melt constants.

The gas reaction definitions contain stoichiometry, not stored equilibrium
constants: `evaluate_gas` recalculates each K from the active parent Gibbs
row. Oxygen balance is computed from the evaluated gas pressures. The
FC87/SF04 complex log K values live in the separate melt pack and were not
derived from these parent rows. The parent Gibbs differences and resulting
pressure shifts are recorded in the roadmap and changelog; no constant was
re-fitted.

### Reproducing published SF04

The old LAM1987 parent rows are available in the opt-in `sf04-published` pack
for reproduction of the prior SF04 comparison. Load its `condensate.csv` with
the shared default `gas-shomate.csv`. The former
`gas-janaf-parent-liquids-research` pack is retired because its rows now match
the default; no alias is needed. `SiO2(cr)` stays in both condensate tables
because the public `species_thermo(..., phase="cr")` query reads it. No gas
reaction consumes the crystal row: SF04 uses `SiO2(l)`, matching the liquid
standard state of the melt activities.

### K2O(l) parent

K2O(l) uses a flagged liquid-from-solid estimate constructed from the JANAF
K-012 crystal because the [NIST-JANAF potassium index](https://janaf.nist.gov/tables/K-index.html)
lists K2O(cr), not K2O(l). The runtime flag identifies the estimate; the
provenance records its fusion inputs and uncertainty band.

### Cr(g) and Cr2O3(l)

The Cr(g) fit uses the complete Cr-005 nodes from 1500 to 2900 K and is declared
through 3000 K. Cr-005's 3000 K line has intact thermal cells (Cp, S, H−H298)
although its formation columns change reference at the 2952 K boiling point;
the unchanged coefficients reproduce G_app there to 0.054 J/mol, so the
declared endpoint is source-validated without refitting and results below
2900 K are unchanged. The fitted Cr2O3(l) source interval starts at 1900 K;
the labelled constant-Cp continuation covers 1200–1900 K. Cr channels carry its
continuation notice in that interval; Cr(g) no longer limits C4 coverage.

### Na2O(g) and K2O(g)

The Na2O(g) and K2O(g) rows are a provisional extension. Their temperature
dependence uses the 1000–6000 K NASA Glenn/Gurvich cards; their formation
enthalpy and entropy anchors use Table 4 of [Lamoreaux and Hildenbrand
(1984)](https://srd.nist.gov/JPCRD/jpcrd241.pdf). The NASA and LH84 formation
enthalpies differ by about 15 kJ/mol, so `PROVENANCE.yaml` records the
`lh84_evaluated_with_nasa_cp` certification item and marks both rows as pending
KEMS certification.
At 2000 K, the NASA-card gas-anchor gaps are 0.154 dex for Na2O(g) and
0.526 dex for K2O(g), with a further 0.668 dex Na2O(g) parent-scale gap to the
LH84 Table 2 liquid.

For the README basalt, the new-channel magnitude is:

| T (K) | fO2 | p(Na2O)/p(Na) | p(K2O)/p(K) |
|---:|---:|---:|---:|
| 1800 | 1e-10 | 3.10041e-11 | 2.70081e-13 |
| 1800 | 1e-6 | 3.10041e-10 | 2.70081e-12 |
| 2200 | 1e-10 | 4.41418e-11 | 2.01182e-13 |
| 2200 | 1e-6 | 4.41418e-10 | 2.01182e-12 |
| 2600 | 1e-10 | 5.31024e-11 | 1.53256e-13 |
| 2600 | 1e-6 | 5.31024e-10 | 1.53256e-12 |

### Comparing with VapoRock

For comparison with an existing VapoRock installation, set
`OPENIMCC_VAPOROCK_ROOT` explicitly; that variable overrides both packaged
tables. The Ti, Cr, V and Nb channels appear only when available: VapoRock's
condensate table has no TiO2(l), Cr2O3(l), V2O3(l) or NbO2(l) rows, so under the
override a default call returns the other channels. Caller-supplied Cr2O3,
V2O3 or NbO2 activities opt into their corresponding channels.

## Thermal ions

Thermal ions are opt-in: `evaluate_gas(..., include_ions=True)` solves charge
balance on the default neutral gas set, then appends `Na+`, `K+`, `Ca+`, `e-`,
`Li+`, `Rb+`, `Pb+`, `Cs+`, `Sn+`, `Cs2O+`, `Ga+`, `Ge+`, `B+`,
`Zn+`, `Cd+`, `Bi+`, `Mn+`, `Mo+`, and `W+`,
`La+`, `Ce+`, `Pr+`, `Nd+`, `Sm+`, `Eu+`, `Gd+`, `Tb+`, `Dy+`, `Ho+`,
`Er+`, `Tm+`, `Yb+`, `Lu+`, `Y+`, `U+`, `Ru+`, `Rh+`, and `Ir+`,
`Ga-`, `B-`, `BO-`, `BO2-`, `Cu-`, `Mo-`, `W-`, and every available JANAF-supported negative ion
whose neutral is present. The default call remains neutral-only and
returns the same
mapping as before. Ion entries use provenance class
`janaf_fitted_ionisation` for JANAF rows and `nasa_glenn_fitted` for NASA
cards; their source rows cover 1200–3000 K and their domain flags include the
neutral and charge-species source rows. The Cs− and Cu− rows are emitted.
No JANAF Sn− row was found.

<details>
<summary>Ion source checks: In+, W+, Cu+, Cu− and BO−</summary>

In+ is retained in the source ledger but declined
after its NASA card failed the NIST Saha check. JANAF W-006/W-005 imply a 0 K
ionization enthalpy of 770.396 kJ/mol versus NIST IE 7.86403 eV = 758.764
kJ/mol (11.632 kJ/mol, 0.121 eV higher), while their ionization entropy is
about 12 J/(mol K) above the NIST ASD partition functions; that growing
entropy term carries the fitted/Saha ratio from 0.937 at 1500 K to 2.15 at
3000 K, and the full ASD level list changes it by <0.004. Cu+ is declined because its
JANAF Cu-006 entropy yields fitted/Saha ratios 1666.15 and 1656.61 at 1500 and
2500 K; the anomalous entropy is present in the published Cu-006 table. Cu-
is available on the opt-in ion path. For Cu + e- = Cu-,
`Kp=(p°/kBT)*(Z-/2Z0)*(h²/(2πme kBT))^(3/2)*exp(EA/kBT)`. The first factor
has units m^-3 and the electron translational factor m^3, so Kp is
dimensionless. This is the inverse of the cation Saha form in `openimcc.gas`;
detailed balance gives `K_attach(Cu)*K_ion(Cu-)=1`. With NIST WebBook
[EA(Cu)=1.23578 eV](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7440508&Mask=1020)
and Cu:Cu− ground weights 2:1, fitted/attachment ratios are 0.941424 and
0.958988 at 1500 and 2500 K. Cu-007 implies EA about 1.227 eV (1.22798 and
1.22676 eV from those temperatures); the ~0.009 eV vintage difference is
consistent with the JANAF evaluation. A 0.01 eV affinity shift changes K by
factors 1.08 and 1.05 at those temperatures, supporting the test's 10%
tolerance. Both Cu source records remain in the ledger unchanged. BO- uses
its NASA CEA card because JANAF has no BO- table.

</details>

### Derived rare-earth and platinum-group ions

The listed La+ through Lu+ rows except Pm, along with Y+, U+, Ru+, Rh+, and
Ir+, are `FLAGGED` and `DERIVED`: their ion functions combine the neutral gas
row, NIST ASD first ionization energy, and neutral and cation electronic
partition functions from listed levels below 25,000 cm⁻¹. Pm+ is omitted
because the project has no Pm(g) neutral thermal function or oxide-parent
model for its C3 screen.
The level cutoff keeps the listed low terms while the source record flags that
the bound-level sets are not asserted complete. These channels are opt-in and
their per-element C3 share screens are in `docs/project/ROADMAP.md`.

### Requests and oxygen balance

`gas_species` requests use the full default neutral set for the charge closure,
then retain the requested neutral and charge channels. Requesting an ion name
requires `include_ions=True`. `evaluate_gas_oxygen_balance` uses neutral gas
channels by default. With `include_ions=True`, it recalculates charge closure at
each trial pressure and counts positive ions as ambipolar ion/electron pairs;
negative ions are excluded from the effusion balance. See
[`docs/guide/gas-saturation.md`](gas-saturation.md).

### Standard states and charge closure

JANAF gives neutral gases, ions and electrons the same ideal-gas standard
state, `p° = 0.1 MPa = 1 bar`. Its electron table uses a monatomic ideal-gas
reference and tabulates `H°(T)-H°(0)`; ionic formation functions use JANAF's
elemental reference states. The fitted rows use the printed ion tables with the
electron row; they do not apply the +6.197 kJ/mol adjustment some ion-table
notes specify when converting to a convention that excludes the electron. For
`M(g) = M+(g) + e-(g)`,
`K_M = exp[-(G(M+) + G(e-) - G(M))/(R T)]`. At 1500 K, the fitted Na
equilibrium constant is 1.58211e-16 and matches JANAF log Kf = -15.801.
Ground-state Saha, with g(Na+)/g(Na) = 1/2 and chi = 5.13907696 eV, gives
1.57265e-16. The 0.60% difference comes from the JANAF tabulated
thermochemistry, not our fit residual; Na's first excited level at 2.10 eV
contributes less than 3e-7 to its partition function at 1500 K, using the
[NIST Atomic Spectra Database](https://physics.nist.gov/PhysRefData/Handbook/Tables/sodiumtable5_a.htm).
The derivation and unit check are in `openimcc.gas`; the JANAF convention is
described in the
[NIST-JANAF introduction](https://janaf.nist.gov/pdf/JANAF-FourthEd-1998-1Vol1-Intro.pdf).

The charge closure keeps the melt-buffered neutral pressures fixed. For each
available JANAF-supported negative ion `A-` whose neutral is present,
`K_A = p(A-)/(p(A) p(e-))`; electroneutrality
then gives `p(e-) = sqrt(sum(K_M p(M)) / (1 + sum(K_A p(A))))`. The included
negative species include Na−, K−, O−, O2−, Al−, AlO−, AlO2−, Fe−, Si−,
Ti−, KO−, NaO−, Cr−, V−, Nb−, Cs− and Cu−.

<details>
<summary>C3 screen results and ion shares</summary>

On the C3 screen (README basalt plus
caller-supplied Cr2O3, V2O3 and NbO2 activities of 1e-3; 1200–3000 K,
fO2 = 1e-12–1e-4), O2− has a maximum attachment term `K_A p(O2)` of
4.14e-4 at 1200 K and fO2 = 1e-4; AlO2− reaches p(AlO2−)/p(AlO2) = 6.46,
and KO− reaches p(KO−)/p(KO) = 1.48e-3. Cr−, V− and Nb− have maximum
charge-balance terms `K_A p(A)` of 8.53e2, 0.385 and 8.91e-4, respectively.
All these species are included in the fitted charge balance regardless of
their individual attachment-term size. Ga− is a known source-vintage limit:
its fitted/reference attachment ratios are 0.369 and 0.568 (low by factors
2.71 and 1.76 at 1500 and 2500 K); all ion channels are opt-in. The KO− source is
[JANAF table K-009](https://janaf.nist.gov/tables/K-009.html); its supplied
thermochemistry is used as published.

For the Cs2O, Cu2O and SnO parents at caller activity 1e-3, the largest
charge-balanced positive-ion shares are 1.342e-4 for Cs at 2000 K, 3.257e-5
for Cu at 2800 K, and 3.402e-8 for Sn at 2800 K (all at fO2=1e-4 and within
the 1-bar neutral-pressure domain). The Cs value is above the 1e-4 C3 screen
limit; the Cu and Sn values are below it. The Cs2O+ source row participates in
the Cs charge balance.

</details>

### Ion ratios for the README basalt

For the README basalt at fO2 = 1e-10, the fitted atomic-ion ratios and electron
pressure are:

| T (K) | p(Na+)/p(Na) | p(K+)/p(K) | p(Ca+)/p(Ca) | p(e−) (bar) |
|---:|---:|---:|---:|---:|
| 1500 | 1.26401e-5 | 6.04931e-3 | 2.68168e-8 | 1.25166e-11 |
| 2000 | 4.60159e-5 | 4.70024e-3 | 6.42409e-7 | 1.46320e-7 |

Rows at 2500 K and 3000 K are omitted because their summed neutral pressures
are 7.65 bar and 2.50e6 bar, above the 1-bar ideal-gas validity ceiling.
Opt-in ion results above that ceiling carry a domain flag; they are returned
for inspection, but the ideal-gas charge closure is not credible there.
