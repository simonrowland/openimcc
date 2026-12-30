# Comparison battery

This page summarizes the empirical comparison battery, its scored results, and its limits.

## How it compares

A separate empirical battery of published measurements scores `openimcc` and
other engines on every row each engine can predict. The error is
log10(predicted / measured) in dex. Each comparison below uses only the rows
both engines score.

Scored in November 2026 with `openimcc` 4efa9d8 (default D066 v4) on a
candidate revision of the battery. That revision includes its correction for
Knudsen-cell pressures and is not yet released.

| Observable | Compared with | Shared rows | RMS, `openimcc` vs other | ≥ 1700 K (rows) | < 1700 K (rows) |
|---|---|--:|---|---|---|
| Melt activity | ThermoEngine | 113 | **0.25** vs 0.78 | 0.31 vs **0.29** (58) | **0.16** vs 1.08 (55) |
| Fe3+/Fe2+ | MELTS (alphaMELTS and ThermoEngine agree) | 64 | 0.33 vs **0.28** | **0.145** vs 0.153 (26) | 0.41 vs **0.34** (38) |
| Vapour pressure | VapoRock | 31 | **1.95** vs 2.00 | — | **1.95** vs 2.00 (31) |
| Vapour pressure | alphaMELTS | 31 | 1.95 vs **1.37** | — | 1.95 vs **1.37** (31) |
| Vapour pressure | ThermoEngine | 31 | 1.95 vs **0.68** | — | 1.95 vs **0.68** (31) |

Bold marks the lower error. Redox matches the MELTS family above 1700 K and
trails it below. The vapour comparisons are thin. The released battery revision
scores VapoRock, alphaMELTS and ThermoEngine partial pressures against a
defaulted 1e-6 bar total pressure where the source gives none. The candidate
removes that default and refuses the rows that depended on it, so only 31 vapour
rows are scored by both `openimcc` and another engine, all of them Na below
1700 K. A later battery revision will re-score those rows at the pressure the cell
itself sets (the sum of its partial pressures), refusing only rows whose result
depends on the assumed pressure. `openimcc` scores 1,914 vapour rows on
its own, with an RMS of 1.22 dex. The melt-activity rows still include two
sources whose input is the analysed melt itself, where a single-liquid solve
returns the measurement; they are not yet excluded. Most battery rows, or their
sources, were used to choose `openimcc` melt packs, so these are in-sample
figures; held-out rows are still too few to report separately.

On `openimcc`'s own comparison with 63 Knudsen-cell vapour measurements above
1700 K, using the default pack and each cell's source-derived oxygen pressure,
one source's 18 rows carry about 83% of the squared error and two Al2O(g)
points about 5% more. That source's printed CaO(g)/Ca(g) pressure ratio is
about 3.7 dex higher than standard gas thermochemistry predicts at its own
oxygen pressure, far beyond the ±21 kJ/mol (about 0.55 dex) uncertainty of the
reference CaO(g) data. It is flagged as internally inconsistent and kept in the
score.

### Default melt pack

D066 v4 is the default. It was chosen by scoring candidate packs built on
standard-consistent liquid references against measured data, split at 1700 K,
the lower temperature bound of the association data. Median absolute error in
dex:

| Observable | D066 v5 | D066 v4 |
|---|--:|--:|
| Redox, ≥ 1700 K (18 rows) | **0.042** | 0.052 |
| Redox, < 1700 K (32 rows) | 0.223 | **0.153** |
| Melt activity, ≥ 1700 K (111 rows) | 0.406 | **0.328** |
| Melt activity, < 1700 K (41 rows) | 0.277 | **0.250** |
| FeO activity, < 1700 K (33 rows) | 0.320 | **0.278** |
| SiO evolution, ≥ 1700 K (88 rows) | 0.421 | **0.291** |

On the battery, moving the default from v5 to v4 lowered the redox RMS from 0.36
to 0.32 dex on the same 69 rows. Residue-composition RMS fell from 1.09 to
1.05 dex on 86 rows. Vapour pressure was essentially unchanged (1.21 to 1.22 dex on the same 1,914
rows). Melt activity was also essentially unchanged: on the 602 rows both runs score,
RMS is 1.412 dex for v5 and 1.409 dex for v4. Another 41 melt-activity rows are
not yet scored under the newer `openimcc`. This is not caused by v4. The newer
version also ships a different default redox pack and condensate table, and the
battery still checks those files against the older version's copies (24 rows on
the redox pack, 17 on the condensate table). That check moves when the battery
adopts the newer version.

D066 v5 remains loadable by version or path.


### Known bias: FeO activity in basaltic melts

For melts close to lunar mare basalt, the default pack predicts too little FeO
activity between 1473 and 1700 K. That is below the 1700 K lower bound of its
association data, so these predictions are extrapolations. In the runs below,
measured log₁₀ a(FeO) is mostly 0.1 to 0.7 dex higher than predicted, and every
run was low. The unweighted average of the four study means is 0.43 dex, a
factor of about 2.7. It describes the miss; it is not a correction to apply.

| Study | Runs | Mean, model minus measured (dex) |
|---|--:|--:|
| [Roeder (1974)](https://doi.org/10.1016/0012-821X(74)90129-0) | 28 | −0.51 |
| [Snyder & Carmichael (1992)](https://doi.org/10.1016/0016-7037(92)90135-6) | 6 | −0.60 |
| [Holzheid et al. (1997)](https://doi.org/10.1016/S0009-2541(97)00030-2) | 40 | −0.37 |
| [O’Neill & Eggins (2002)](https://doi.org/10.1016/S0009-2541(01)00414-4) | 9 | −0.23 |

The table counts melts within 10 mol%, in each of SiO₂, Al₂O₃, FeO, MgO and CaO,
of a model low-Ti or high-Ti mare basalt or of the same basalt with 25 to 75% of
its FeO removed. For 15 of Roeder’s runs the paper does not report MnO; allowing
for it changes their mean by less than 0.01 dex. Those 15 were scored only after
the bias had been estimated from the other runs, and all of them were low.

The reference state does not explain the miss. Measurements were converted to
the default liquid FeO standard, which lies within 0.05 dex of the liquid FeO
expressions used by Roeder (1974) and by O’Neill & Eggins (2002) from 1550 to
1873 K.

There is no accuracy statement for these melts at other temperatures:

- **Below 1473 K**, only two of the studies have data, and the extrapolation is
  longer.
- **From 1700 to 1950 K**, we know of no FeO activity measurement within 10 mol%
  of the unevaporated basalts, and of only three near the FeO-poor ones. Results
  on steelmaking slags do not carry over.

At a given oxygen pressure, calculated Fe(g) and FeO(g) pressures are
proportional to a(FeO), so they are low by the same factor. The default is
unchanged. A weaker Fe₂SiO₄ association reduced the FeO miss, but its iron redox
results were mixed: better against some data sets and worse against others.

## The empirical bench

From a **source checkout** (the bench set is not included in the wheel),
`openimcc-bench` runs a tracked set of published measurements against a datapack
and prints per-point residuals. This is the part we would most like other people
to attack.

```bash
openimcc-bench benchmarks/sets/basalt-bench-set-v1.yaml src/openimcc/data/packs/imcc-sf04-v1.0.2.json
openimcc-bench benchmarks/sets/basalt-bench-set-v1.yaml src/openimcc/data/packs/imcc-sf04-v1.0.2.json --json
openimcc-bench benchmarks/sets/basalt-bench-set-v1.yaml src/openimcc/data/packs/imcc-sf04-v1.0.2.json --species SiO,Ca
openimcc-bench benchmarks/sets/basalt-bench-set-v1.yaml src/openimcc/data/packs/imcc-sf04-v1.0.2.json --populations kume2000_slag_si_alloy
```

(`openimcc-bench` is a separate command from `openimcc` because it is the only
part that needs `pyyaml`; installing the core does not pull it in.)

### What is in the set

`basalt-bench-set-v1` — schema `melt-activity-bench.v1`, **402 points over 129
compositions**, T = 1173–2173 K, six independent populations:

| population | n | T (K) | technique |
|---|--:|---|---|
| `kume2000_slag_si_alloy` | 292 | 1823–1873 | CMAS slag / Si-alloy equilibration |
| `yamaguchi1983_emf_na2o_sio2` | 70 | 1173–1673 | EMF, Na2O–SiO2 binary |
| `tsaplin2000_kems_na2o_sio2` | 24 | 1173–1673 | Knudsen-cell mass spectrometry |
| `hastie1981_kems` | 6 | 1908–1956 | Knudsen-cell mass spectrometry |
| `richter_type_b_cai_gamma` | 6 | 1873–2173 | Type B CAI-like CMAS |
| `richter_type_b_cai_digitized_flux` | 4 | 1873–2173 | digitised evaporation flux |

Observables are `activity` (386), `partial_pressure` (6),
`activity_coefficient` (6) and `evaporation_flux` (4). Every point carries an
explicit `convention` string stating the basis its number is on, because a
residual computed across mismatched bases is wrong *and looks plausible*.

### Results, `imcc-sf04-v1.0.2`

Residual is **log10(predicted / measured)**, i.e. dex.

The 402-point headline is a censored, mixed-standard-state number, not an
accuracy figure. The slices below keep their conventions visible; they are not
pooled into one claim.

The runner reports each dataset × observable × standard-state slice. `n` counts
rows, signed median and mean are over residuals, and RMSE includes flagged
predictions in that slice. Refusals have no residual.

| dataset | observable | standard state | n | signed median | mean | RMSE |
|---|---|---|--:|--:|--:|--:|
| `hastie1981_kems` | `partial_pressure` | pure-liquid parent | 6 | −0.737 | −0.729 | 0.890 |
| `kume2000_slag_si_alloy` | `activity` | pure-solid | 292 | −0.526 | −0.481 | 0.890 |
| `richter_type_b_cai_digitized_flux` | `evaporation_flux` | unspecified | 4 | — | — | — |
| `richter_type_b_cai_gamma` | `activity_coefficient` | pure-liquid | 3 | +0.050 | +0.053 | 0.110 |
| `richter_type_b_cai_gamma` | `activity_coefficient` | CMAS basis | 3 | +0.543 | +0.554 | 0.577 |

The Hastie 1981 KEMS slice includes three K and three SiO pressure points.
The K residuals are now −1.20 to −1.26 dex with the default K2O(l)
reference; the SiO results are unchanged.

Kume's 292 rows carry the explicit warning: **unconverted solid standard
state; not an accuracy figure for liquid activities**. No solid-to-liquid
conversion is applied; `condensate.csv` cannot provide the CaO and MgO
conversions.

#### Sodium binary: separate predict-and-flag block

The 54 Na2O rows and 40 SiO2 rows in Yamaguchi and Tsaplin state pure-liquid
parent-oxide activities in their own conventions. They are scored in this
separate block, never averaged into the table above or into another slice.
Flags remain visible: 94 predictions are out of the declared model domain,
split into **74 temperature-only** and **20 both-temperature-and-envelope**
flags; 12 Na2O rows also carry the source's per-composition extrapolation flag.

| dataset | parent activity | standard state | nominal X(Na2O) | n | signed median | mean | RMSE |
|---|---|---|---|--:|--:|--:|--:|
| `tsaplin2000_kems_na2o_sio2` | Na2O | pure-liquid | X ≤ 0.5 | 7 | +0.062 | −0.024 | 0.171 |
| `tsaplin2000_kems_na2o_sio2` | Na2O | pure-liquid | X > 0.5 | 5 | +4.196 | +4.216 | 4.230 |
| `tsaplin2000_kems_na2o_sio2` | SiO2 | pure-liquid | X ≤ 0.5 | 7 | −0.164 | −0.156 | 0.162 |
| `tsaplin2000_kems_na2o_sio2` | SiO2 | pure-liquid | X > 0.5 | 5 | −4.179 | −4.172 | 4.207 |
| `yamaguchi1983_emf_na2o_sio2` | Na2O | pure-liquid | X ≤ 0.5 | 36 | −0.316 | +0.030 | 0.975 |
| `yamaguchi1983_emf_na2o_sio2` | Na2O | pure-liquid | X > 0.5 | 6 | +3.801 | +3.877 | 3.940 |
| `yamaguchi1983_emf_na2o_sio2` | SiO2 | pure-liquid | X ≤ 0.5 | 24 | +0.016 | −0.344 | 0.909 |
| `yamaguchi1983_emf_na2o_sio2` | SiO2 | pure-liquid | X > 0.5 | 4 | −3.519 | −3.547 | 3.577 |

The nominal X = 0.5 Yamaguchi rows affected by the wt%-conversion fencepost
are `yamaguchi1983_a_sio2_liquid_x0500_1373`,
`yamaguchi1983_a_sio2_liquid_x0500_1473`,
`yamaguchi1983_a_sio2_liquid_x0500_1573`,
`yamaguchi1983_a_sio2_liquid_x0500_1673`,
`yamaguchi1983_a_na2o_x0500_1173`,
`yamaguchi1983_a_na2o_x0500_1273`,
`yamaguchi1983_a_na2o_x0500_1373`,
`yamaguchi1983_a_na2o_x0500_1473`,
`yamaguchi1983_a_na2o_x0500_1573`, and
`yamaguchi1983_a_na2o_x0500_1673`. Their converted X is 0.500003947168;
the model tolerance fix moves these rows from the envelope count to the
temperature-only count without changing their nominal X ≤ 0.5 sub-slice.

The old **0.883 dex** may be reproduced only as an **arithmetic total across
incompatible slices**, not as an accuracy claim: it is the 301 unflagged,
non-binary residuals (signed median −0.521 dex, mean −0.470 dex). The four
digitised flux rows remain typed refusals for *"OCR scatter digitization and no
independent experimental fO2 pin"*. No coefficient was tuned.

### Default JANAF comparison with SF04 measurements (reported)

The following figures remeasure the same independent anchors and digitized
points using the default JANAF major-oxide parents. They are descriptive
comparison values, not acceptance gates. Residuals are
`log10(predicted / measured)`, in dex; O2 is excluded because it supplies the
reference fO2 pin.

| source | species | n | signed median | abs max |
|---|---|--:|--:|--:|
| Table 9 | Mg | 1 | +0.115 | 0.115 |
| Table 9 | SiO | 1 | +0.072 | 0.072 |
| Table 9 | SiO2 | 1 | +0.060 | 0.060 |
| Fig. 10 | Mg | 24 | +0.192 | 0.867 |
| Fig. 10 | MgO | 8 | +0.063 | 1.012 |
| Fig. 10 | SiO | 30 | +0.244 | 1.139 |
| Fig. 10 | SiO2 | 24 | +0.184 | 1.121 |

The unchanged rows retain their existing comparisons. The separate
`sf04-published` pack below preserves the former LAM parents and remains the
target for bit-identical SF04 reproduction tests.

### Published SF04 pressure comparison (`sf04-published`)

The opt-in `sf04-published` pack preserves the prior LAM1987 liquid parents and
the independent Schaefer & Fegley (2004) comparison is split into transcribed
Table 9 anchors and digitized Fig. 10 points. Residuals are
`log10(predicted / measured)`, in dex. O2 is the reference fO2 pin and is
excluded from agreement claims because the O2 channel returns that pin by
definition.

#### Table 9 anchors (transcribed)

| species | n | signed median | abs max |
|---|--:|--:|--:|
| Na | 1 | −0.151 | 0.151 |
| NaO | 1 | −0.349 | 0.349 |
| O | 1 | −0.007 | 0.007 |
| SiO | 1 | −0.009 | 0.009 |
| FeO | 1 | +0.009 | 0.009 |

With the JANAF Na-013 parent, the Table 9 Na and NaO residual medians are
−0.151 and −0.349 dex. Across comparable Fig. 10 points, Na and NaO have
medians of +0.158 dex (n = 35) and +0.174 dex (n = 27); Na2 is +0.132 dex at
its one digitized point. Na2 has no Table 9 anchor. O, SiO and FeO each match
their own Table 9 anchor to about 0.01 dex (−0.007, −0.009 and +0.009), so this
is not a unit or fO2-pin error. The Fig. 10 medians for SiO and FeO sit about
+0.2 dex above the transcribed anchor; that is a figure-versus-table
difference in the paper's digitized data, not a reconciled result.

#### Fig. 10 points (digitized)

| species | n | signed median | abs max |
|---|--:|--:|--:|
| Na | 35 | +0.158 | 0.342 |
| NaO | 27 | +0.174 | 0.782 |
| Na2 | 1 | +0.132 | 0.132 |
| O | 34 | +0.014 | 0.028 |
| SiO | 30 | +0.175 | 1.075 |
| FeO | 31 | +0.223 | 0.830 |

As a separate pressure-vs-pressure check, Plante 1979 KEMS K pressures agree
to median +0.09 dex (RMSE 0.20). The low-temperature drift is about +0.27 dex
at about 1250 K (n = 6), falling to about +0.02 dex at 1750 K; the K channel
uses the JANAF K-012 crystal with its liquid-from-solid construction. This is
independent evidence for the gas pressure path, not a replacement for the
SF04 activity comparison.

#### Known limit: potassium in Ca- and Al-bearing melts

That Plante agreement does not cover basaltic melts. The Plante melts are
K2O–SiO2 binaries, and in melts with CaO and Al2O3 almost all of the K sits
in one SF04 complex, `KCaAlSi2O7` (SF04 Table 2, `log10 K = 4.30 + 17037/T`,
cited there to Hastie & Bonnell 1985). Bonnell & Hastie (1990, High Temp.
Sci. 26, 313–334) describe it as a model liquid with no known pure solid
(p. 316), introduced as an empirical correction to K-pressure predictions
across almost three decades of CaO/K2O in dolomitic limestones (p. 327).
Outside that calibration domain it can over-bind K.

A physical bound shows the size of the effect. Zhang et al. (2021, ACS Earth
Space Chem.) measured the product of the evaporation coefficient (their `γ`)
and the activity coefficient, `α·Γ(KO0.5)`, for a synthetic N-MORB-like
basalt: `6.9e-8` at 1473 K
and `1.11e-6` at 1673 K. Because `α ≤ 1`, `Γ(KO0.5)` cannot be lower than
those values. On the same composition openimcc gives `3.5e-9` and `2.4e-8`,
which is 1.3 and 1.7 dex below the floor. Both temperatures are below the
pack domain, so these are extrapolated evaluations. Na passes the same test,
with an implied `α` of about 0.05–0.10.

The default K2O(l) reference changes from the LAM1984 transcription to a
liquid-from-solid construction based on JANAF K-012. At fixed melt activities,
K pressure falls by about 0.35 dex per K atom at 1200–1500 K and 0.26 dex at
3000 K. The SF04 `sf04-published` pack retains LAM1984. Potassium complex
constants are being re-derived against the new reference in a separate change;
until then the current constants leave K predictions 1.20–1.26 dex below the
three Hastie 1981 KEMS pressures. Treat K activities in Ca- and Al-bearing
melts as a known low bias. The activity coefficients
printed in Zhang et al.'s Table 4 are MELTS model inputs, not measurements,
and are not used here.

#### Known limit: alkali silicate melts at and beyond the metasilicate

The most basic alkali silicate complexes in `imcc-sf04-v1.0.2` are the
metasilicates `Na2SiO3` and `K2SiO3`. There is no orthosilicate (`Na4SiO4`,
`K4SiO4`) or pyrosilicate (`Na6Si2O7`, `K6Si2O7`). The +4 dex X > 0.5 rows in
the sodium table above follow from that.

In a Me2O–SiO2 binary with `x = X(Me2O) > 0.5`, the metasilicate takes all
`1 − x` mol of SiO2 and the same amount of Me2O. That leaves `2x − 1` mol of
free Me2O among `x` mol of associate species. The Raoultian activity becomes

    a(Me2O) → (2x − 1) / x

That is the limit for a fully formed complex, and it depends only on
stoichiometry, not on temperature or any coefficient. This binary is sparse
within the canonical eight-oxide basis, so the model evaluates it by default
and flags it outside the validated envelope. With `allow_extrapolation=True`
it returns
0.181818–0.181819 at x = 0.55 and 0.333333–0.333334 at x = 0.60, for both
Na2O and K2O at 1373.15 K and 1573.15 K. So a value beyond the metasilicate is a
mass-balance artefact, not a thermodynamic prediction. That is why the
validated envelope stops at X(Me2O) = 0.5. A finite full eight-oxide
composition above that limit is continued by `evaluate()` by default and
marked outside the validated envelope, with unquantified composition
uncertainty. It remains a typed refusal when `allow_out_of_envelope=False`.
The returned activities still reflect the mass-balance artefact described
above and are not validated thermodynamic predictions.

The same missing complexes probably also degrade the model at X = 0.5, which
is still inside the envelope. There, free Me2O comes only from dissociation
of the metasilicate, and no more basic complex takes up the excess. The model
reads high by about 2 dex for Na2O against Tsukihashi & Sano (1985, Tetsu to
Hagane 71, 815; 1373–1573 K) and by about 3.5 dex for K2O against Tsaplin et
al. (2000). At X ≤ 0.45 both agree within 0.5 dex.

The `species-coverage-edge` flag marks this regime. It fires when the free
SiO2 fraction falls below 1.91e-3 of nominal, i.e. when the ladder has used
up its acidic sink. In the binaries it first appears at X = 0.493–0.499
(K2O: 0.493 at 1373 K, 0.497 at 1873 K; Na2O: 0.498 and 0.499), and it does
not fire for lunar basalts. Treat any Me2O activity carrying that
flag as a structural limit of the complex set, not as a measured
disagreement. The fix is to add the orthosilicate and pyrosilicate
complexes. Nothing is retuned.

#### Known limit: silica activity in CaO–, MgO– and MnO–SiO2 liquids near 1773–1873 K

openimcc predicts silica activities about 0.43 dex (a factor of 2.7) below
measurements in binary silicate liquids:
- Morita, Kume & Sano (2000, ISIJ Int. 40, 554–560): CaO–SiO2 and MgO–SiO2
  at 1823–1873 K;
- Zaitsev (2000, VI Int. Conf. on Molten Slags, Fluxes and Salts, paper 045):
  MnO–SiO2 at 1773 K.

In the same CaO–SiO2 melts, CaO activities from Kume et al. (2000, ISIJ Int.
40, 561–566) read about 0.5 dex high. At 1873 K and x(CaO) = 0.506, the
measured a(SiO2) and a(CaO) are 0.247 and 6.2e-4; openimcc gives 0.081 and
3.1e-3.

This is not a reference-state artefact:
- Converting the measured silica activity from cristobalite to liquid SiO2
  moves it by only 0.015–0.027 dex.
- The measured pair and the predicted pair each satisfy the Gibbs–Duhem
  relation; the data do so to about 0.1 dex.

The lime comparison carries a larger conversion, from solid to liquid CaO
through the JANAF tables (Ca-027/Ca-028). Those tables place melting at
3200 K, about 300 K above the commonly accepted value. At the JANAF fusion
enthalpy (79.5 kJ/mol), a melting point near 2890 K would shrink that
conversion by about 0.14 dex at 1823–1873 K. That reduces the lime bias but
does not remove it.

The model cause is the balance between the calcium silicate complexes. At the
example point, CaSiO3 holds about 82% of the silica and Ca2SiO4 about 10%.
Silica that is too low, together with lime that is too high, points to the
relative stability of those two complexes, not to association that is
uniformly too strong. In MnO–SiO2 the manganese silicate complexes hold about
75% of the silica, which gives the same low silica activity.

A single change to the Ca2SiO4 constant would fit these rows, but it cannot be
validated:
- Kume's CaO values are reduced using Morita's silica values, so the two
  series are linked rather than independent.
- No independent CaO–SiO2 binary activity data are available at these
  temperatures. MgO–SiO2 has one check independent of the default fit,
  Arutyunyan et al. (2005), but it does not constrain the calcium complexes.
  The opt-in silicate and MgO–SiO2 candidate packs fit it.

Nothing is retuned. Until independent paired measurements are available,
treat silica activities in these binaries near 1773–1873 K as about 0.4 dex low
and lime activities as high.

#### Known limit: silica activity in MgO–SiO₂ melts

For the binary MgO–SiO₂ join, the default ideal-mixing associate model has the
stoichiometric ceiling `a(SiO₂) ≤ max(S, 1 − (1 − S)/(2S))` for `S > 0`, where
`S = x(SiO₂)` on the oxide mole-fraction basis; at `S = 0`, `a = 0`.
Across 19 page-checked values within the single-liquid ranges reported by
Arutyunyan et al. (2005),
Kambayashi & Kato (1983), and Kambayashi & Kato (1984), at 1873–1973 K and
`S ≈ 0.43–0.61`, 17 measured activities exceed the ceiling by 0.07–0.20 dex.
All values are compared on the liquid-SiO₂ standard; Arutyunyan's
β-cristobalite values shift by about −0.016 dex at 1873 K on conversion.
The default model's median silica error, `log10(predicted/measured)`, is about
−0.37 dex; its median absolute MgO activity error is about 0.02 dex, with
individual points differing by up to about 0.1 dex. These activities
come from Gibbs–Duhem integration of Knudsen-cell mass-spectrometry ion-current
ratios, and none of the papers prints an activity uncertainty. The two labs
agree within about 0.01 dex, but share that measurement method.

The `mgsio-candidate` can reach but cannot pass this ceiling. The opt-in
`mqm-candidate`, using fixed Wu, Eriksson, Pelton & Blander (1993) parameters,
removes the binary bias but has open regressions and refusals in other systems.
See the [full derivation and minimal-associate candidate
report](../candidates/mgsio-candidate.md) and the [MQM candidate
report](../candidates/mqm-candidate.md). Mg/Si vapour-loss predictions over silica-rich
melts inherit the activity error because the activity ratio drives the
Mg/SiO pressure ratio.

#### Known limit: refractory liquidus

The default liquidus and melting temperatures for refractory silicates and
aluminates are not calibrated to measured crystal melting. The liquid is too
stable, so the calculated liquidus is low. At the cited melting or liquidus
temperatures, or at the nearest supported crystal-source node when the source
function ends early, the current saturation indices range from −0.769 to
−0.188 dex (about −24.5 to −6.5 kJ per mole of crystal formula). The diopside
value at 1665 K is an out-of-domain extrapolation below the model's 1700 K
floor.

Forsterite's measured congruent melting point is 2163 K (Navrotsky et al.
1989, DOI [10.1007/BF00387206](https://doi.org/10.1007/BF00387206)). At that
temperature its saturation index is −0.427 dex; the full equilibrium solver
places its solidus at 1798.7 K, about 364 K below the measurement.

Checks of the parent-liquid standards and crystal data do not explain these
gaps. They are dominated by the all-liquid activities, especially the
associate constants. One independent measurement of the liquid activity
product for two MgO and one SiO2 in stoichiometric forsterite liquid near
2163 K would settle the magnesium-silicate associates.

#### Known limit: complex rows below their demonstrated range

The default v4 pack has 38 rows, all with `T_domain_K=[1700, 3000]` K. This is
a run limit, not a global one: it is checked only for association rows whose
parent oxides are all present, and outside it evaluation is refused unless
extrapolation is allowed. A melt containing no row's full set of parents, such
as a single oxide, has no association row to enforce it. It is not an accuracy certificate, and all 38 `accuracy_band` values
are null. Thirty-four rows carry `T_domain_paper_demonstrated_K=[2500, 3500]`.
That interval only adds a `paper-demonstrated-window` flag when an active
row is outside it but inside the run limit. The other three active rows are
K2SiO3, K2Si2O5, and K2Si4O9; with no paper interval, they are never flagged.
The fourth row without an interval, KCaAlSi2O7, is inactive. Below 2500 K,
any of the 34 rows with a paper interval that apply to the melt use their fits
outside the demonstrated range. The 2500–3500 K span is the temperature range
of the FC87 study, given in its abstract (p. 207). FC87 Table 3 (p. 211) lists
the `A + B/T` fits without a separate temperature range. The four rows without
a paper interval come from SF04 Table 2 (p. 218), not FC87; FC87 Table 3 has
earlier fits for K2SiO3 and K2Si2O5 that SF04 revised.

Against JANAF (4th ed.) reaction Gibbs energies (the
complex minus its parent liquids), the frozen SF04 reproduction pack
`imcc-sf04-v1.0.2.json` differs at 1700–2500 K by up to 6.4 kJ/mol for
MgAl2O4 (at 1700 K, on the glass segments of the JANAF liquid tables),
1.1 kJ/mol for Mg2SiO4, 0.7 kJ/mol for MgTi2O5, and 0.3–0.4 kJ/mol for
MgTiO3, Mg2TiO4 and MgSiO3 (0.27 kJ/mol). On the liquid branch at
2600–3000 K, its MgAl2O4 row differs by +5.0 to +6.0 kJ/mol (0.10–0.11 dex).
The current default melt pack is `imcc-sf04-d066-v4.json`. D066 v5 remains
loadable by version or path and adds five Hess-cycle association-A refits to
the v4 pack. D066 v1–v3 also remain loadable;
`openimcc-redox-v6.json` is the redox default. See
[`docs/model/liquid-from-solid.md`](../model/liquid-from-solid.md) for the source choice
and derivation.

The alkali-silicate rows are assessed or empirical fits, so they cannot be
extended below 1700 K from crystal data, and
evaluations below 1700 K are extrapolations (`evaluate(...,
allow_extrapolation=True)` flags them). The silica parent adds a further
caveat: the published comparison pack preserves SF04's SiO2 transition at
1996 K. The default JANAF O-038 branch changes at about 1696 K and has no
source liquid nodes below 1800 K; its 1200–1800 K parent row is therefore an
explicit constant-Cp continuation, which every affected gas result flags.

The frozen published reproduction pack remains unchanged: every row is its
source's published value. The current default melt and redox packs are D066 v4
and redox v6, respectively; their source corrections and provenance are
recorded in the packs.

### Independently pinned behaviour

The independently pinned contract is the analytic binary and limits in
`tests/test_kernel.py`, pure-silica D = 1 in conformance, atom balance, and
the JANAF gas-fit reproduction. Conformance goldens are a drift alarm at
RTOL 1e-9, not an external reference. None of these pins is a coefficient
retuning claim.
