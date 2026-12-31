# Redox inventory basis

An inventory is a map from element symbols to amounts in moles of atoms. Oxide
formula-unit amounts are converted through explicit atom counts. Oxygen is
counted as its own element total; it is not hidden in an oxide coordinate.
Temperatures use kelvin and standard Gibbs energies use joules per mole of
reaction. Redox fit residuals and accuracy bands carry their units directly:
species values use kJ mol⁻¹ species and reaction values use kJ mol⁻¹ reaction.
`fit_residual` stores source-fit quality only; `accuracy_band` stores source
uncertainty or a measured construction envelope. `band_basis.kind` is one of
`source_uncertainty`, `measured_construction`, `independent_measurement`,
`fit_only`, or `none`. `independent_check` records the check status, equilibrium,
source, conditions, measured/predicted values, miss, miss-to-band ratio, and
reason. A `not_found` check explains what was not located and keeps unknown
values null. The shared field contract is in
[`provenance-schema.md`](../data/provenance-schema.md). Define
`λ = ln(fO2 / 1 bar)`. The oxygen chemical-potential shift is
`Δμ_O = RTλ/2` per mole of O atoms because the gas standard is O2. Reaction
rows store product-positive external O2 stoichiometry `ν_O2`; their fugacity
term is `-ν_O2 λ`. Thus `FeO + 1/4 O2 = FeO1.5` shifts `ln K` by `λ/4`.

`FeO1.5` represents one half formula unit of `Fe2O3`. Rebase a reaction
written per mole of `FeO1.5` to one mole of `Fe2O3` by doubling every
stoichiometric coefficient, including its oxygen coefficient and reaction
Gibbs energy. Complex-component activities use the Raoult standard,
`a_i = x_i*`, where `x_i*` is its complex mole fraction. When converting a
Henry-standard activity to the Raoult standard, multiply by the infinite
dilution Raoult activity coefficient:
`a_i^R = (H_i/f_i^*) a_i^H = γ_i^R(∞) a_i^H`.

For example, one mole of Fe2O3 maps to Fe = 2 mol atoms and O = 3 mol atoms.
Two moles of FeO plus one half mole of O2 map to the same element inventory.
The two formula splits are equivalent because the map is linear in atom counts.
The Fe2O3 input is never folded to two FeO formula units without separately
accounting for the oxygen difference.

`openimcc.redox_basis.oxide_inventory_to_elements()` is the pure mapping
function. It takes formula-unit mole amounts and a formula-to-atom-count
mapping, then returns mol atoms by element. It performs no formula parsing,
redox solve, or oxygen-fugacity adjustment.

`evaluate_redox(..., mode="closed")` fixes all supplied element totals,
including oxygen. In `mode="imposed"`, the solver fixes temperature, oxygen
fugacity through `lambda_imposed`, and all non-oxygen element totals, then
predicts both oxygen content and metal amount. Any oxygen value in the input
inventory is ignored. On the buffered branch, metal amount is chosen by the
Fe saturation condition `a_Fe = 1` at the imposed lambda. If changing metal
amount leaves that saturation lambda invariant, oxygen is needed to select an
extent; without it, the solver raises a typed endpoint error.

A Fe-free closed inventory with no active oxygen-changing redox couple raises
`RedoxNoLiveCoupleError`: its oxygen balance does not identify a fugacity, so
the solver does not publish a numeric `lambda_ln_f_o2` or `lambda_sat`. Imposed
mode remains available when the caller supplies `lambda_imposed`.

`RedoxResult.element_moles_by_oxidation_state` reports each present liquid
element as moles of atoms by integer oxidation state. MELT-pack complexes
expand through parent stoichiometry, and redox-pack species use their valence
metadata. Fe metal is included separately at state 0. `ferric_fe_mol` and
`ferrous_fe_mol` alias Fe states 3 and 2; form Fe3+/sum-Fe from the valence
totals, using states 2 and 3 for dissolved-only Fe and including state 0 for
total inventory Fe.

`unmodelled_redox_couples` records present elements whose known melt valences
are not represented by rows in the selected redox pack. Its records contain
`element`, `modelled_states`, and `unmodelled_states`, without estimated
shares. `redox_pack_digest` and `melt_pack_binding_digest` identify the pack
objects used by the solve. Result flag strings remain descriptive, not a
stable API.

The keyword-only `redox_pack_path` argument selects a validated redox pack;
omitting it uses the packaged default. Relative paths resolve against the
process working directory. Missing or unreadable files raise the typed
`ImccMalformedDatapackError` refusal with a message that omits the full path.
Content digest mismatches continue to raise the loader's `ValueError`.
The keyword-only `melt_pack_path` argument selects a validated melt
association pack for the same solve. It uses `load_datapack()` and its normal
identity checks; `None` preserves the packaged default. Missing, malformed,
unpublished, or identity-mismatched packs raise
`ImccMalformedDatapackError`. The selected pack's canonical binding identity
is returned as `melt_pack_binding_digest`.

## Chromium redox default

See [which chromium rule applies and what remains untested](trace-components.md#chromium-which-rule-applies-and-what-is-untested) for the limits of the split and its effect on vapour pressures.

`src/openimcc/data/packs/openimcc-redox-v6.json` (`1.8.0`) is the default
redox pack. It retains the Cr correction and adds the Sr, Li, Zn, and Yb
association rows. The v5 file remains byte-immutable and loadable for
reproduction; the Cr-only v4 pack is also retained.
It adds `1/2 Cr2O3 = CrO + 1/4 O2` using O’Neill & Berry (2021)'s 1-bar
composition and temperature relation. The Cr K is conditioned on normalized
single-cation oxide fractions. Since the Fe and Cr rows are solved together,
the Cr K iterates with the Fe2+O and Fe3+O1.5 fractions to a fixed point.
`chromous_cr_mol`, `chromic_cr_mol`, and `cr_oxygen_capacity_mol` report Cr(II)
and Cr(III) atom totals and the 0.5 mol O per mol Cr(II) capacity convention.

The Cr source metadata lists Berry & O’Neill (2004), Berry et al. (2006),
Berry, O’Neill & Foran (2021), and O’Neill & Berry (2021) as anchors. Schreiber
& Haskin (1976), Roeder & Reynolds (1991), Hanson & Jones (1998), and Apollo
14072 estimates are listed separately as independent checks. Reported bands
remain about 0.02 Cr2+ fraction model scatter and ±0.015 XANES measurement
uncertainty. The row flags its 1-bar scope, the 1673 K isothermal calibration,
the 1773 K variable-temperature limit, and compositions outside the demonstrated
CMAS and basaltic range; pressure is not modelled. It does not define a
composition-independent CrO Gibbs function.
The Cr2O3(l) parent is formula-only in the redox pack; the default condensate
retains the JANAF Cr-015 liquid estimate, its labelled constant-Cp supercooled
continuation, and its 2603 K fusion marker.

Earlier Cr/Ti candidate generations remain loadable for historical reproduction
and are marked `historical` in `MANIFEST.json`; `superseded_by` identifies the
current file in each family. The v3 files use the pre-v4 SiO2(l) standard. Only
the unversioned files retain the pre-D&G FeO(l) row; v2 and later use the
D&G/Masson FeO(l) function.

## Titanium candidate packs

Two additional packs are opt-in. Select the Ti-only row with
`evaluate_redox(inventory, T_K, mode, redox_pack_path="src/openimcc/data/packs/openimcc-redox-ti-candidate-v4.json")`,
or select the combined Cr+Ti candidate with
`evaluate_redox(inventory, T_K, mode, redox_pack_path="src/openimcc/data/packs/openimcc-redox-cr-ti-candidate-v4.json")`.
The manifest marks both as opt-ins, not defaults. The Ti-only pack starts from
the standard-state redox v4 pack; the combined pack carries both empirical
rows. The v6 default includes the Cr row and the Sr, Li, Zn, and Yb
associations; the Cr-Ti pack remains opt-in.

The Ti row uses `TiO2 = TiO1.5 + 1/4 O2`, so `nu_O2=+1/4`. Berry et al.
(2024), equation 7, supplies `log10 K' = -1.84 + 3.44 Lambda + 6262.5/T`.
Berry et al. (2024, GCA 366, pp. 210-220, Table 1 p. 212; [article](https://doi.org/10.1016/j.gca.2023.11.014)) define optical basicity by oxygen-weighted oxide mole fractions,
`Lambda = sum(x_i * n_i * Lambda_i) / sum(x_i * n_i)` (supplementary text;
equivalently use oxide formula moles `m_i` in place of normalized `x_i`). Its
oxide coefficients are 0.48 (SiO2), 0.61 (Al2O3), 0.78 (MgO), 1.00 (CaO),
1.10 (TiO2), 1.15 (Na2O), and 1.00 (FeO). The TiO2 value is Berry's cited
Duffy (1989) value ([paper](https://doi.org/10.1111/j.1151-2916.1989.tb06022.x)); it is distinct from the commonly reused Duffy-Ingram/Mills
TiO2 value 0.61. The evaluator also includes K2O at 1.40 from Duffy's common
oxide/fluoride scale (1989, Table 1, p. 36, printed as 1.4;
[paper](https://doi.org/10.1016/0022-3093(89)90438-9)). Berry's measured Table 1 glasses support the 1.10 recipe:
recalculation from their reported oxide analyses gives the following pack
Lambda values, versus the published values:

| Berry glass | Published Lambda (Table 1, p. 212) | Pack Lambda |
|---|---:|---:|
| AD | 0.6094 | 0.611046 |
| AD+Fo | 0.6127 | 0.614028 |
| AD+Wo | 0.6345 | 0.635226 |
| AD+En | 0.5986 | 0.599595 |
| AD+Qz | 0.5633 | 0.564323 |

The small differences reflect recomputation from the rounded oxide analyses;
the v4 candidate uses the same paper definition and coefficient set, so Ti
predictions change by 0.000 dex at these anchors and at CST4. The pack-computed Berry
anchor envelope is 0.5643-0.6353; its flag interval `[0.5633,0.6353]` also
retains the published rounded endpoints. For CST4 (60.30 wt% SiO2, 31.80 wt%
CaO, 7.33 wt% TiO2), the pack gives Lambda 0.628191 (0.62819 rounded), both
before and after this audit. At 1843 K and 1e-9 atm it predicts Ti3+/sumTi
0.0327447, unchanged from the candidate equation.

Dissolved Fe(II) and Fe(III) both enter as bulk FeO at coefficient 1.00, so
the Lambda contribution does not depend on their split; Fe metal is excluded.
The shared fixed point supplies both dissolved Fe amounts. Berry's supplement
does not list K2O or Cr2O3: K2O is added from the Duffy scale cited above,
while Cr2O3 is omitted because a value on this same basis has not been verified
in a primary table. A positive Cr inventory therefore adds a candidate flag
that the melt is outside this optical-basicity basis. MnO and P2O5 remain
excluded as minor oxides. With product-positive oxygen stoichiometry, the row gives
`log10(Ti3+/Ti4+) = -log10 K' - 1/4 log10(fO2/1 bar)`.

Berry's five measured glasses anchor the position. Their measured `log K'`
values span 3.852-4.096 at 1400 °C, a 0.244 dex composition envelope; the
stored 7.8 kJ/mol value is that envelope converted at 1673.15 K and is not a
fit residual. Berry's FMQ-parallel `6262.5/T` slope is carried as an
assumption. Held-out checks remain separate: Tranell's CST4 titration is
0.090 Ti3+/sum Ti at 1843 K and 1e-9 atm, while this Berry equation predicts
about 0.033 there for CST4's Berry-recipe Lambda near 0.628. It is a comparison,
not a fit. Tranell reports 152 ± 25 kJ/mol (7940/T in her correlation; the
1997 free pO2 slope is -0.21 ± 0.01). Schreiber's 1977/1978 EPR/titration
series implies steeper isotherms, about 15000/T, and reports 1-7% Ti3+ for
lunar conditions. No alternate slope is fitted. Johnston (1965) alkali-silicate
isotherms are also held out.

The Berry measured glasses span published Lambda 0.5633-0.6345 (the pack
recomputes 0.5643-0.6353 from their reported oxide analyses), about 1.03 wt%
TiO2, and 1673 K. The evaluator flags active Ti rows outside the inclusive
Lambda envelope `[0.5633,0.6353]`,
above 1.03 wt% TiO2, or outside 1673-1674 K. The TiO2 threshold is the anchor
content because the available comparison cannot locate error onset between
about 1 and 7 wt%; the cutoff does not claim a validated onset. In held-out
Tranell titrations (73 scored points) span Lambda 0.6631-0.9079 and 7.3-52.35
wt% TiO2; all 73 lie outside the Berry Lambda envelope. CST4 (Lambda 0.628, 7.33 wt% TiO2) is the one Tranell slag inside the Lambda envelope; its titrations are listed under CST4a/CST4b without composition records and are not among the 73 scored points. A downstream reconstruction from the parent CST4 composition under-predicts it by about 0.44 dex, so the miss is not explained by Lambda extrapolation alone; CST4 is still outside in TiO2 content and temperature.  The candidate
under-predicts Ti3+/Ti4+ by a median 0.5246 dex (maximum absolute residual
1.3300 dex), unchanged because the pack recipe already matches Berry's
definition. Apollo
14072-like low-Ti basalt (about 2.6 wt% TiO2, Lambda about 0.63) is inside
the Lambda envelope but above the 1.03 wt% anchor TiO2 content, while high-Ti
mare basalt (TiO2 > 6 wt% in the Neal & Taylor 1992 classification, GCA 56,
2177-2211) is well outside. These
are extrapolation flags; evaluation continues.

The ideal Ti3+/Ti4+ mixing relation and FMQ-parallel temperature slope are
assumptions of the candidate, not established by the held-out comparison.
Tranell's larger temperature coefficient and flatter free-fO2 slope do not
explain the observed under-prediction; the available data cannot separate
composition transfer from high-concentration activity effects.

The Fe-free calibration is a different observable from quenched Fe-bearing
glasses, where Ti3+/Fe3+ exchange can occur on quench. The row flags
temperatures outside the 1273-1903 K measured comparison span and optical
basicity outside the five-glass flag envelope `[0.5633,0.6353]`; it evaluates extrapolated
points rather than refusing them. `titanous_ti_mol`, `titanic_ti_mol`, and
`ti_oxygen_capacity_mol` report the Ti(III)/Ti(IV) atom totals and the 0.5 mol
O per mol Ti(III) reduction capacity. `oxygen_capacity_mol_per_ln_f_o2`
includes the composition fixed point's total derivative.

## Ferric–modifier associates: tested, not shipped

The redox model treats FeO1.5 as an ideal species without ferric associates.
Within one laboratory and method (Borisov et al. 2017,
[doi:10.1007/s00410-017-1337-1](https://doi.org/10.1007/s00410-017-1337-1)),
at fixed temperature and air fugacity, the default under-predicts the ferric
ratio more as strong modifiers are added (K2O > Na2O ≈ CaO). Ferric–modifier
associates were tested as a physical explanation, with no fitting to redox or
activity data. The candidate added three redox complex rows that consume FeO1.5:
FeO1.5 + ½Na2O → NaFeO2, 2FeO1.5 + CaO → CaFe2O4, and 2FeO1.5 + 2CaO →
Ca2Fe2O5. Each association constant came from a Hess cycle on this pack's
liquid standards, using independent thermochemistry:

- NaFeO2: Barin, *Thermochemical Data of Pure Substances* (3rd ed.), with a
  critical assessment's ΔfH°298 (−697.35 kJ/mol against Barin's −698.79) carried
  as a band.
- CaFe2O4 and Ca2Fe2O5: Robie & Hemingway, USGS Bulletin 2131; King (1954,
  [doi:10.1021/ja01651a092](https://doi.org/10.1021/ja01651a092)); and
  Bonnickson (1954,
  [doi:10.1021/ja01635a006](https://doi.org/10.1021/ja01635a006)). Both melt
  incongruently, so their liquids are conditional constructions.
- KFeO2 was excluded, because no complete primary crystal–fusion–liquid chain
  was located.

The candidate was scored against the default with the D066 v4 melt pack. The
associates add ferric wherever Na2O or CaO is present; the K-only series does
not move, because KFeO2 was excluded. The default already over-predicts ferric in
air for these compositions, so the air level worsened by about 0.04–0.12 dex
(median residuals in Borisov 2015/2017, Kress & Carmichael 1991, and Aithala et
al. 2026). The medians of Kress & Carmichael (1988) and Jayasuriya et al. (2004)
moved slightly toward zero (by 0.024 and 0.010 dex), but the Kress & Carmichael
(1988) air points worsened. NaFeO2 binds too strongly: in two of the three
Borisov 2017 Na series the within-series trend flips sign (for example
−0.0105 to +0.0088 dex per mol% Na2O), and in the third it shrinks toward zero. The Ca trend moves the right way (−0.0106
to −0.0061 dex per mol% CaO at 1500 °C). The effective fO2 exponent at
Kress & Carmichael (1988) isothermal conditions rose by 0.003–0.016, away from the
measured value, through modifier depletion. The NaFeO2 enthalpy band changed
no score by more than 0.0004 dex.

The candidate pack was therefore not published, and the default is unchanged.
The one open thread is Ca-only: if Ca-ferrite liquid thermochemistry is
refined, a calcium-only associate is worth revisiting. The separate
under-prediction near the QFM buffer comes from the model's fO2 exponent: ideal
FeO1.5 gives 1/4, while alkali basalts measure about 0.21 and a low-iron
alkali-free glass about 0.24.

## Fe2+–Fe3+ liquid interaction: tested, not built

A negative FeO–FeO1.5 interaction in the liquid would lower the exponent in
iron-rich melts and vanish as iron goes to zero, which is the observed pattern.
The independent Fe–O assessment of Kowalski & Spencer (1995, *Calphad* 19,
229–243, Table 1) gives that interaction on the same one-iron basis as openimcc:
L = −13353.8 + 6707.07 (y_FeO − y_FeO1.5) J/mol, temperature-independent. Nothing
was fitted to redox data. Applied to openimcc's own equilibrium species fractions
for the 147 scored redox rows, as a first-order correction, it moves the
exponent the right way but by little: the Kress & Carmichael (1988) isothermal
group means move toward the measurements by at most 0.007 (model 0.258–0.269,
measured 0.184–0.225), and the low-iron Jayasuriya series is unchanged
(0.2525 to 0.2520). The interaction is also defined against that assessment's
own FeO and FeO1.5 liquid standards, which differ from openimcc's by up to
0.037 dex in the redox intercept, as large as the effect itself. The term was
therefore not built. Any revisit must first convert the assessment onto
openimcc's liquid standards; a level shift smaller than that offset is not
evidence of an excess term. The Borisov et al. (2015) fugacity pairs and
iron-loading groups were not scored here, because their compositions are not
available in the transcribed set.

## Open question: the remaining fO2-exponent gap

The measured exponents still sit about 0.04 below the model. Before any new
melt term is considered, the experimental side has to be ruled out. Long 1-atm
gas-mixing runs lose iron to Pt or Re wire loops, most at low fO2, which lowers
the bulk iron content and flattens the apparent exponent; alkali loss at high
temperature biases it too. If the gap survives a split of the data by container
(sealed capsule against loop), duration and fO2 range, an interaction between
ferric iron and the host melt's tetrahedral sites is the next candidate. Such a
term would be taken only from independent thermochemistry, never fitted to these
redox measurements.

## Open question: alkali charge compensation of ferric iron

Mysen & Virgo (1989, *American Mineralogist* 74, 58–76) measured Fe3+/Fe2+ by
Mössbauer in 14 Na2O–Al2O3–SiO2–Fe glasses at 1823 K in air. Scored with each
row's nominal starting composition, both the D066 v1 and the D066 v4 melt packs,
each with the published redox pack, give a negative slope for Al2O3, while the measured slope is positive. In
these rows Na2O and Al2O3 vary together (correlation 0.60 overall; 0.998 in the
NASI–V subset, n = 6), so the separate Na and Al slopes cannot be isolated.
Tetrahedral Fe3+ and Al3+ compete for the same alkali charge compensators, so
the physical variable is the excess alkali, Na2O + K2O − Al2O3. Against that
variable the measured slope is +0.0058 dex per mol%. Both packs give the right
sign but a flatter slope: +0.0005 (v1) and +0.0025 (v4).

The glasses lost an unknown amount of Na2O to the gas during the 30–90 minute
runs, and the paper gives no post-run analyses. A gas-film diffusion estimate
puts the median Na2O retained at 0.84–0.98 of nominal. It assumes a Sherwood
number of 2–5 and the paper's stated ranges of 30–90 minutes and 50–80 mg per
sample, because individual run values are not reported, so it is a sensitivity
band rather than a measurement. At the low-loss end both packs are negative
(about −0.0015 for v1 and −0.0001 for v4) while the measured slope stays about
+0.0059. At the high-loss end the slopes are about +0.0031 (v1) and +0.0059 (v4),
which bracket the measured slope there (+0.0040). The loss inside the band is
unknown, so these rows cannot yet decide whether either pack under-represents
alkali compensation of ferric iron.
Deciding it needs glasses with measured post-run compositions that vary excess
alkali at fixed Al2O3.

## Threading

These solves use small dense linear algebra. Multi-threaded BLAS gives no
benefit and, under machine load, can cost orders of magnitude in wall time;
CPU time far above wall time is a sign of oversubscription. Callers can limit
BLAS threads with `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`,
`MKL_NUM_THREADS=1`, and `VECLIB_MAXIMUM_THREADS=1` set before NumPy is
imported, or with one `threadpoolctl.threadpool_limits(limits=1)` context
around a whole run. Entering that context costs about 0.7 ms, so do not enter
it per solve; it does not control Apple Accelerate. The library does not
change thread settings.

The thread count can also change the last bits of a result. In measurements
with NumPy 1.26 on OpenBLAS, `numpy.linalg.solve` returned identical bytes at
every thread count for systems of up to nine unknowns; from ten unknowns the
one-thread result differed from the multi-thread results by about 1e-16 to
5e-15 relative, and larger systems differed between thread counts. A redox
solve with twelve parent oxides used 8 to 260 times the CPU of the one-thread
run when threads were left unlimited on loaded machines. Fix the thread count
when results must be reproducible to the last bit across processes or hosts.

## Frozen preregistered predictions — 2026-10-08

These predictions were recorded before any closed-mode redox result exists.
They are fixed expectations for later validation and are not fit targets.

For the FeO + 1/4 O2 = FeO1.5 row, a shift `delta G°` in the FeO1.5 standard
chemical potential changes the oxygen-fugacity crossover by
`delta lambda = 4 delta G° / (R T)`. Since FeO1.5 is one half Fe2O3(l), a shift
in the per-mole Fe2O3 Gibbs function contributes half as much to `delta G°`.
For scale, a 5 kJ/mol shift in the FeO1.5 standard state corresponds to about
0.62 log10 units of fO2 at 1673 K.

Without ferrite complexes and with no alkali dependence, the predicted Fe-only ferric
slope is about 1/4. Kress reports 0.196. A poor held-out match is a missing-
species signal; the slope is never tuned to the Kress value.

Erratum (2026-10-09): the preregistration premise was corrected to “without
ferrite complexes” before any closed-mode result existed; the original
preregistration date is unchanged.
