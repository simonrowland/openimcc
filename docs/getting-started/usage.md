# Use

This guide covers the quickstart, model profiles, and command-line behavior.

## 30-minute quickstart

The packaged IMCC-SF04 melt model is the default; no pack path is needed. This example
uses a basalt in weight percent at 1800 K. Parent-oxide activities are relative
to pure-liquid oxide standard states; for this model, `melt.activity(name)` is
the unbound `x*` fraction for that parent oxide, not a pressure.

```bash
openimcc describe
openimcc solve --temperature 1800 --basis-type wt --oxide SiO2=51.85068 --oxide MgO=4.78527 --oxide FeO=13.77307 --oxide CaO=9.02862 --oxide Al2O3=14.80572 --oxide TiO2=1.73824 --oxide Na2O=3.23108 --oxide K2O=0.78732
```

```python
from openimcc import evaluate, load_gas_datapack, evaluate_gas

basalt = {"SiO2": 51.85068, "MgO": 4.78527, "FeO": 13.77307, "CaO": 9.02862,
          "Al2O3": 14.80572, "TiO2": 1.73824, "Na2O": 3.23108, "K2O": 0.78732}
melt = evaluate(basalt, 1800.0, basis_type="wt")
activities = {name: melt.activity(name) for name in melt.parent_oxides}
gas = evaluate_gas(activities, 1800.0, 1e-10, load_gas_datapack())

print("activities:", {name: f"{value:.6g}" for name, value in activities.items()})
print("melt flags:", melt.labels.flags)
print("melt notices:", melt.labels.notices)
print("gas:", gas.unit, {"Na": f"{gas['Na']:.6g}", "K": f"{gas['K']:.6g}"})
print("Mg domain flag:", gas.domain_flags["Mg"])
```

`evaluate()` continues active complex fits outside the default pack's
1700–3000 K run interval by default. An out-of-range fit sets
`extrapolated=True` and records `temperature_extrapolation` in the affected
uncertainty records; pass `allow_extrapolation=False` to refuse it. A separate
Mn evidence-window continuation uses `mn_evidence_window_extrapolation`.

For time-stepped evaluations, pass `y_init` as the natural logs of the prior
result's `parent_x_star` values for the positive-mole parents, in datapack
order. If a depleted parent needs a composition homotopy to converge,
`result.convergence.solver_path` is `"composition-continuation"` and
`continuation_stages` reports the number of stages used.
If an otherwise direct root needs the analytic Newton polish, its solver path
is `"direct-newton-polish"` instead of `"direct"`; its
`continuation_stages` remains zero.
For low-temperature refusals recovered from a warm root at a higher
temperature, `solver_path` is `"temperature-continuation"`; its stage count
includes the warm solve's recovery stages and the final solve at the requested
temperature.

Output:

```text
activities: {'SiO2': '0.315634', 'MgO': '0.00434375', 'FeO': '0.0759', 'CaO': '7.42238e-05', 'Al2O3': '0.0128061', 'TiO2': '0.00252514', 'Na2O': '4.28163e-10', 'K2O': '8.22663e-15'}
melt flags: ('paper-demonstrated-window: T=1800 K is outside the paper-demonstrated domain for rows: Mg2SiO4, MgSiO3, MgAl2O4, MgTiO3, MgTi2O5, Mg2TiO4, Al6Si2O13, CaAl2O4, CaAl4O7, Ca12Al14O33, CaSiO3, CaAl2Si2O8, CaMgSi2O6, Ca2MgSi2O7, Ca2Al2SiO7, CaTiO3, Ca2SiO4, CaTiSiO5, FeTiO3, Fe2SiO4, FeAl2O4, CaAl12O19, Mg2Al4Si5O18, Na2SiO3, Na2Si2O5, NaAlSiO4, NaAlSi3O8, NaAlO2, Na2TiO3, NaAlSi2O6, KAlSiO4, KAlSi3O8, KAlO2, KAlSi2O6',)
melt notices: ('K predictions from IMCC-SF04-D066 remain low against Hastie 1981 KEMS pressures (case 4: −1.18 to −1.24 dex); see https://github.com/simonrowland/openimcc; K2Si2O5 source choice: docs/validation/k2si2o5-disposition.md', "k-al-over-sequestration: the one-particle mixing-entropy limit can over-sequester K in K-Al associates, biasing p(K) low; measured on one aluminous illite melt as about 1 dex or more (Hastie et al. 1981, NBSIR 81-2279 sec. 8.2, Beaver's Bend illite; https://doi.org/10.6028/NBS.IR.81-2279); not validated for basaltic or other compositions and not a calibrated correction.", 'anorthite-row-sensitivity-unscored: the CaAl2Si2O8 row-sensitivity evidence was evaluated on D066 v5; this pack has not been scored.', 'multicomponent-activity-pattern-unscored: Kume 2000 multicomponent activity-pattern evidence was measured on D066 v5; this pack has not been scored.')
gas: bar {'Na': '0.000266815', 'K': '6.99669e-06'}
Mg domain flag: MgO(l) uses a labelled constant-Cp supercooled-liquid continuation from JANAF Mg-009; this is a hypothetical reference, not a prediction of a liquid condensate; band ±0.76 dex pO2
```

The `paper-demonstrated-window` flag records when an active row with a paper
interval is outside that interval but remains inside its run limit. In the
default v4 pack, 34 rows carry the 2500–3500 K interval. The three active
K-silicate rows without that interval—K2SiO3, K2Si2O5, and K2Si4O9—are never
flagged. The Hastie notice reports the measured KEMS case-4 bias; packs without
that comparison use unscored wording.
The multicomponent notice describes Kume's synthetic CAS/CMS/CMAS evidence;
its SiO₂ direction comes from CAS/CMS, while the four-oxide CMAS rows have no
SiO₂ measurements. These notices report evidence and do not change calculated
activities. The gas `Mg` flag reports use of the labelled supercooled-liquid
continuation below the default JANAF MgO(l) fit start at 2200 K.

The basalt's melt calculations at 1800, 2200, and 2600 K are within the
default pack's 1700–3000 K run domain. At `fO2 = 1e-10`, the sodium gas
pressures are:

| T (K) | p(Na) (bar) | p(NaO) (bar) | p(Na2) (bar) | p(Na2O) (bar) |
|---:|---:|---:|---:|---:|
| 1800 | 2.66815e-4 | 5.03192e-10 | 5.90526e-10 | 2.15686e-13 |
| 2200 | 3.22311e-2 | 4.54138e-8 | 3.27561e-6 | 1.65760e-10 |
| 2600 | 8.63026e-1 | 9.91287e-7 | 1.16396e-3 | 1.55604e-8 |

Here `fO2 = 1e-10` is bar-relative (`pO2 / 1 bar`), not `log10(fO2)` and not a
buffer offset such as ΔIW.

`evaluate_gas` predicts and flags out-of-domain temperatures by default; pass
`allow_extrapolation=False` to refuse them.

## Published SF04 versus openimcc derivations

`load_profile("openimcc")` selects the D066 v4 melt pack, the default
openimcc gas and condensate tables, and `openimcc-redox-v6.json`. This is the
source-railed, re-derived set. `load_profile("published")` selects the frozen
`imcc-sf04-v1.0.2.json` melt records, the shared JANAF gas table, and the
LAM1984/1987 condensate table in `sf04-published`. It reproduces the paper's
records, including the known frozen-metadata errata. SF04 publishes no redox
model, so `evaluate_redox(..., profile="published")` refuses; use the
`openimcc` profile or choose explicit redox and melt packs instead. A profile
cannot be combined with explicit pack arguments.

The current packaged gas table is `gas-shomate-default-v2.csv`
(`36bce1368cd67457d61c48658a50ea5e584cddadc56ef4ae050a86664af33d72`). It
copies `gas-shomate-default-v1.csv`
(`7f6f03cfae5f818df95a4a03e4bf2b43b9b1da08795eff8f1550e18620ccef36`) byte for
byte and appends fitted NIST-JANAF segments for 173 additional gas formulas.
The v1 table remains available by passing its path to `load_gas_datapack`.

## Opt-in SrO full-component candidate

Use `load_profile("sr-candidate")` to select the digest-pinned
`imcc-sf04-d066-sr-candidate-v2.json` melt pack with nine parent oxides,
including full-component SrO. `load_profile("sr-candidate-v1")` selects the
unchanged v1 pack. Both profiles keep the default gas, condensate, and redox v6
packs. Pass the selected profile to both `evaluate()` and `evaluate_gas()`; the
gas evaluator selects the nine-parent basis from its melt pack. The default
`openimcc` profile and its SrO trace limit are unchanged.

All seven Sr liquid associates use the provisional class-C fusion-entropy
estimate (8.297530569 J mol⁻¹ formula atom⁻¹ K⁻¹), including the existing
redox-v6 SrAl₂O₄, SrSiO₃, and Sr₂SiO₄ source rows. SrAl₄O₇ and SrAl₁₂O₁₉ use
Jacob and Shreyas's printed crystal Gibbs functions; Sr₃Al₂O₆ and Sr₄Al₂O₇
use the printed Brisi–Abbattista formation enthalpies with a separate
provisional zero formation-entropy/zero formation-ΔCp estimate. The Sr₃Al₂O₆
and Sr₄Al₂O₇ crystal formation Gibbs energies, as well as all seven liquid
associate fusion terms, are provisional. No scored KEMS rows or Ye et al.'s
optimized liquid interactions were used. The [candidate validation
report](../candidates/sr-candidate.md) gives the source checks, entropy sensitivity,
phase-diagram gaps, composition grid, served-value digests, and example Sr
pressures.

## Opt-in P2O5 full-component candidate

Use `load_profile("p2o5-candidate")` to select the opt-in
`imcc-sf04-d066-p2o5-candidate-v1.json` pack. It appends P2O5 to the D066 v4
parents and adds Mg3(PO4)2 and Ca3(PO4)2 over a 1700–2300 K solve domain. The
default and published packs are unchanged. The phosphate source windows and
provisional Ca construction are documented in
[the P2O5 candidate report](../candidates/p2o5-candidate.md).

On the representative KREEP check, `a(P2O5)` is 8.4, 7.0, and 6.0 orders of
magnitude below `x(P2O5)` at 1700, 2000, and 2300 K, rising with temperature.
The profile returns every parent activity and configured gas channels.
P-bearing channels carry `p2o5_associates_incomplete`: only Mg and Ca
phosphates are represented and no held-out phosphate-capacity or volatility
data have scored the candidate yet. PS requires S2 fugacity. The opt-in profile does not change the default trace
handling.

## Opt-in CaO–Al2O3 aluminate candidate

Use `load_profile("cao-aluminate-candidate")` to select the opt-in
`imcc-sf04-d066-cao-aluminate-candidate-v1.json` pack. It keeps the D066 v4
parent basis and applies a constrained shared `A` shift to CaAl4O7 and
CaAl12O19 using 14 exposed Allibert binary activities and 345 exposed
Stolyarova 1996 rows. A source-balanced mean-squared-dex objective gives a
shared shift factor of 0.889630787; both `B` coefficients and every other row
are unchanged. The default profile is unchanged. See [the aluminate candidate
report](../candidates/cao-aluminate-candidate.md).

## Opt-in CaSiO3 Hess candidate

Use `load_profile("casio3-hess-candidate")` to select the
`imcc-sf04-d066-casio3-hess-candidate-v1.json` pack. It keeps the D066 v4 pack
and replaces only the CaSiO3 association row with the Hess-derived D066 v5
row. The default profile is unchanged. See [the CaSiO3 candidate
report](../candidates/casio3-hess-candidate.md).

## Opt-in Mg-silicate activity candidate

Use `load_profile("silicate-candidate")` to select the opt-in
`imcc-sf04-d066-silicate-candidate-v2.json` pack. It changes only the Mg₂SiO₄(l)
and MgSiO₃(l) association A intercepts; their B slopes and both Ca-silicate
rows remain at D066 v4. The default and published profiles are unchanged. The
candidate corrects only about 10% of the SiO₂ activity bias in SiO₂-poor Mg
melts (Arutyunyan's signed residual changes from −0.377 to −0.337 dex). The
association A shifts needed to remove the full silica bias would over-move
a(MgO). On the full 84,107-row score, the held-out weighted median improves
0.035 → 0.020 dex across two validated cells (5.1% validated share). The
FIT-source rows (n=511) improve in median |dex| from 0.336 to 0.324, and
combined held-out RMS (n=13) improves 0.272 → 0.247; all 12 Zaitsev rows
improve, with no melt-activity cell worsening by more than 0.05 dex. The 111
default-replay mismatches are excluded; faithful rows agree within 1.5e−13
dex. For the transcribed high-temperature Markova residues, the model still
favors MgO loss; that table has not been checked against page images. See [the silicate
candidate report](../candidates/silicate-candidate.md) for held-out and residue-path
results.

## Opt-in MgO–SiO2 minimal-associate candidate

Use `load_profile("mgsio-candidate")` to select the opt-in
`imcc-sf04-d066-mgsio-candidate-v1.json` pack. It marks MgSiO3 inactive and
jointly refits Mg2SiO4 A and B while retaining the D066 parent basis and liquid
standards. The training joint RMS falls from 0.279390 to 0.132483 dex
unweighted (0.265585 to 0.124698 weighted). Held-out Zaitsev 2006 median
absolute residual falls from 0.202337 to 0.109047 dex (n=12). The default
profile is unchanged and this candidate remains opt-in. See [the candidate
report](../candidates/mgsio-candidate.md) for source, family, and liquidus results.

## Opt-in MQM candidates

Use `load_profile("mqm-candidate")` to select the newest fixed-parameter
MQM candidate. It currently loads the alumina-extended v3 pack;
`load_profile("mqm-candidate-v3")` is an alias. Use
`load_profile("mqm-candidate-v2")` to reproduce results from the earlier
four-oxide pack. The default profile is unchanged. See [the MQM candidate
report](../candidates/mqm-candidate.md) for pack scope and model details.

For example, `evaluate(composition, 1800, profile="published")` selects the
published melt records, and `evaluate_gas(activities, 1800, 1e-10, profile="published")`
selects its matching gas tables. The CLI accepts
`openimcc solve --profile published ...`.

For mapping inputs, an explicitly supplied `parent_oxides` list is authoritative:
if the activity mapping also contains a recognized parent outside that list,
`evaluate_gas` raises `ValueError` and names the parent to add. When
`parent_oxides` is omitted, recognized mapping parents continue to be included
automatically.

Gas result flags identify held-Cp `-SC-CP` continuations and source-tabulated
liquid branches below their recorded fusion markers, and source-tabulated glass
cells below their recorded glass/liquid joins. The source-liquid flags cover
FeO (1650 K), TiO2 (2130 K), Na2O (1405.2 K), WO3 (1745 K), BaO (2286 K), SrO
(2938 K), ZrO2 (2950 K), Li2O (1843 K), Cu2O (1516.7 K), NbO2 (2175 K), Cr2O3
(2603 K), V2O3 (2340 K), MgO (3105 K), and CaO (3200 K). The Na2O flag applies
only to its 1200–1500 K fitted interval; its 1500–3000 K interval starts above
the fusion marker. Default vapour channels begin at 1200 K; no held-Cp segment
is defined below that temperature. The added v2 `species_thermo(..., "g", T)`
rows have their own declared NIST source intervals and do not add vapour
channels. Gas species lookup uses exact packaged formulas, with the explicit
`HO` to `OH(g)` spelling alias retained for compatibility.

The melt `evaluate` API also reports a `temperature-domain-extension` notice
when an allowed evaluation falls below an active association row's declared
temperature domain. It identifies the continued ΔrCp = 0 assumption, the
declared domains of the active rows below their lower bounds, and the
unavailable uncertainty band; it does not alter the calculated activities.

It also reports a `cao-sio2-activity-bias` notice for an effectively binary
CaO–SiO2 melt, and that notice does not change activities. The measured
moderate and strong text applies only to the scored D066 v5 pack identity.
The default D066 v4 pack and any other pack inside the same composition and
temperature gate carry `cao-sio2-activity-bias-unscored`, which says the bias
evidence was scored on D066 v5 and has not been re-scored for that pack. After
weight-to-mole conversion, CaO+SiO2 must be at least 0.98 of the parent
moles and every other parent must be below 0.01. On that sub-basis,
x(CaO) = n(CaO)/(n(CaO)+n(SiO2)). The notice fires only for T in
1873–1933 K, including both ends. Moderate severity is x(CaO) in
[0.42, 0.56): Kume 2000 and Omori–Sanbongi 1961 show low silica activity;
the v5−v4 change raises predicted log10(a(SiO2)) by 0.045–0.410 dex over
that interval. Strong severity is x(CaO) in [0.56, 0.70], including
both ends: the composition is near Ca2SiO4, the pack has no Ca3SiO5
associate, and the Stolyarova 1991 Table IIb scale (about 0.6–1.0 dex
low) conflicts with Table Ib. Prior default residuals are not carried as v5
scores; this pack shifts predicted log10(a(SiO2)) non-monotonically by
0.076–0.479 dex, peaking near x(CaO)=0.614. The notice does not fire below x(CaO)=0.42,
above 0.70, below 1873 K, or above 1933 K. That includes x(CaO)=0.30,
lunar basalt compositions, and the unvalidated 1973 K map. A parent at
exactly 0.01 of parent moles, or a CaO+SiO2 share below 0.98, is outside
the binary gate.

## Oxygen-balance (Knudsen) effusion

`evaluate_gas_oxygen_balance(activities, T, datapack)` solves the oxygen
pressure that balances oxygen carried out by each gas species against oxygen
released from its parent oxide. For Knudsen effusion,
`J_i = p_i A W / sqrt(2 pi M_i R T)`; aperture area `A`, Clausing factor `W`,
and temperature are common factors and cancel. The solved condition is

```
sum_i nO_i p_i / sqrt(M_i) =
sum_i (nuO/nuM)_parent nM_i p_i / sqrt(M_i)
```

The function returns pO2 in bar, the same partial-pressure mapping as
`evaluate_gas`, and residual/bracket/carrier diagnostics. Result mode is
`oxygen_balance_effusion`. For a K2O–SiO2 melt where K and O2 dominate, this
reduces to `pO2/pK = 0.25 sqrt(M_O2/M_K) = 0.2262`, the Plante 1979 anchor.

Use `imposed_parents=("C",)` or `imposed_parents=("N2",)` when that family is
an external sweep reservoir. Its species remain in the pressure mapping but
are excluded from the melt-derived oxygen balance. The default imposes no
reservoirs; the option also accepts other gas-parent keys such as `S2`, `H2`,
`Br2`, `I2`, `Cl2`, and `F2`.
An imposed key without a supplied activity is ignored. Pass parent keys as a
sequence; a bare string raises `TypeError`.

Every supplied gas-parent activity and condensed parent `C` contributes its
oxygen-carrying species to the melt-derived demand unless that parent is named
in `imposed_parents`. This applies whether the parent is supplied in the
activity dictionary alone or also listed in `parent_oxides`; the latter selects
oxide parents and does not control gas-parent inclusion. When `parent_oxides`
is omitted, recognised oxide parents in the activity dictionary (for example
`Cr2O3` or `ZnO`) enter both the returned pressures and the balance; an
explicit `parent_oxides` list still decides which oxide parents are included.

This balance applies to inert cells such as Pt or Ir. It does not apply to
reactive W or Mo cells: their effusing oxides contribute oxygen-bearing
fluxes that this model does not include.

### Reusing the balance with another gas table

`oxygen_balance_from_pressure_model(pressure_model, species)` accepts a
callable from
`log10(pO2 / bar)` to species partial pressures and metadata mapping each gas
formula to molar mass, oxygen atoms, parent oxygen demand, and its pO2 exponent.
For a gas MxOy formed from parent oxide MaOb, the exponent is
`(y - x*b/a) / 2`; parentless oxygen species use half their oxygen atom count.
Build metadata with `oxygen_balance_species_metadata({"K": "K2O", "O2": None})`.
Pass `pO2_exponents={"custom gas": exponent}` to override or declare exponents
for a custom table. The pressure model may be curved between nodes, including a
monotone piecewise fit or a table interpolated linearly in pressure. The solver
evaluates the supplied model's true oxygen-balance residual and refines a root
when its relative residual exceeds the tolerance derived from Brent's `1e-12`
dex root tolerance. A caller can supply pressures from another gas table without
routing them through `evaluate_gas`. The solver enforces the 1 bar molecular-flow
ceiling and requires a sign-changing bracket; a curved model's root is unique
when its true oxygen flux is monotone. Diagnostics report the root path and
pressure-model evaluation count. The inert-cell caveat above still applies.

## Exit codes are part of the contract

| code | meaning |
|-----:|---------|
| `0` | solved |
| `1` | usage error — you called it wrong |
| `2` | **typed refusal** — the model declined, with a machine-readable code |

A refusal is a *result*, not a crash. Finite temperature and composition
continuations are enabled by default and returned with flags. Use
`--no-extrapolation` to refuse when an active complex fit is outside its
declared temperature range, or `--no-out-of-envelope` to refuse a full-basis
composition outside the validated envelope. A malformed pack still returns a
typed refusal. Sparse inputs made only from a subset of the canonical oxide
basis are evaluated by default and marked outside the envelope when their
alkali fraction exceeds the validated bound.

`ImccTraceLimitExceededError` remains available for compatibility, including
its `components`, `fractions` (mole fractions over the complete mixture),
`per_component_limit`, `total_limit`, `full_component_exempt`, base class, and
`imcc_trace_limit_exceeded` code, but is never raised. Finite registered trace
loads return with calibration flags and uncertainty records. Trace bias bounds
are advisory; the legacy `ImccTraceMajorBiasError` also remains available for
compatibility but is no longer raised by the activity accessor.
