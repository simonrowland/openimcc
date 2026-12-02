# Derived-property diagnostics

`openimcc diagnose cp-implied` reports the heat capacity implied by a loaded
association pack. It writes `cp-implied.csv` with per-composition, per-temperature
parent, configurational, and total Cp, per-association terms, and the h versus
h/2 finite-difference check. `cp-implied.md` is a short receipt keyed by model
id and binding digest. Supply `--pack PATH` to report another pack or `--out DIR`
to choose the output directory.

For each association, `log10 K = A + B/T` implies
`ΔrH = −R ln(10) B` and `ΔrCp = 0`. The diagnostic takes central differences of
`n_j = complex_x[j]/D`, moles of complex per mole of analytical oxide, and
calculates `Cp_conf = Σ ΔrH_j dn_j/dT`. The parent-standard Cp is added to obtain
total model Cp. This comparison uses the pack-cited JANAF liquid constants:
SiO₂ 85.772 (liquid branch from 1800 K) and Na₂O 104.600 J mol⁻¹ K⁻¹. The
JANAF constants are continued as supercooled liquid standards where needed. Values are reported on the analytical-oxide basis in
J mol⁻¹ K⁻¹.

## How to read the scores

The bundled Richet, Bottinga & Téqui (1984) Na₂O–SiO₂ dataset reports partial
molar Cp values of 100.6 J mol⁻¹ K⁻¹ for Na₂O and 81.37 J mol⁻¹ K⁻¹ for SiO₂,
with an additive and temperature-independent envelope of ±0.5% over 900–1800 K.
The comparison uses these values to derive measured mixture Cp. Data and source
records live in `src/openimcc/data/diagnostics/liquid-cp-calorimetry.json`.

The scorer reports four distinct checks:

- **(a) Absolute total:** parent-standard Cp plus `Cp_conf` against measured Cp
  and the source envelope.
- **(b) Composition curvature:** the residual of `Cp_conf` from its best straight
  line across the measured compositions at each temperature.
- **(c) Temperature flatness:** the largest deviation of `Cp_conf` from its mean
  across the source's measured temperature interval.
- **(d) Pure end-member control:** the total-Cp offset at a pure end member,
  reported as a standard-state offset and kept separate from curvature and
  temperature dependence.

The trap is fitting a baseline to the same liquids and then testing
whether the model's excess is near zero. A fitted pair of partial molar heat
capacities can absorb any excess that is linear in composition and constant in
temperature. Testing the raw `Cp_conf ≈ 0` would therefore penalize an effect
that the source's own fitted baseline already includes. This report instead
scores the part that baseline cannot absorb: curvature, temperature variation,
and the absolute total including parent standards. It never uses `Cp_conf ≈ 0`
as a pass criterion.

Each CSV verdict is labelled (a), (b), (c), or (d). The pure-silica standard-state
offset is reported as its own (d) result. SiO₂ remains among the measured
compositions in the (b) line fit, and its row can also have a curvature residual.
Curvature residuals are compared with the source's stated relative envelope
applied to the measured mixture Cp. The h/2 column should closely match the h
estimate; a large difference flags finite-difference sensitivity. Scores are
reported only and are never used to choose coefficients. Dataset choice follows
source fidelity.

## Liquid mixing enthalpy

`openimcc diagnose mixing-enthalpy` writes `mixing-enthalpy.csv` and
`mixing-enthalpy.md`. Use `--pack PATH` and `--out DIR` to select the datapack
and output directory. The receipt records the pack id and binding digest.

The diagnostic reports `H_assoc = Σ n_j ΔrH_j`, with
`ΔrH_j = −R ln(10) B_j` for the pack's `log10 K=A+B/T` rows and the model's
`ΔrCp=0` assumption. It compares endpoint-subtracted liquid excess enthalpy
with Sugawara & Akaogi's silicate-liquid measurements, and compares association
partial enthalpies with oxide-dissolution partial enthalpies after subtracting
the JANAF crystal-to-liquid oxide enthalpy. Each observation carries its source
uncertainty, residual, per-association breakdown, and model-domain flags. The
source rows and references are in
`src/openimcc/data/diagnostics/liquid-mixing-enthalpies.json`.

This tests association enthalpies only. Association entropies (the `A`
coefficients) still move the extents `n_j` and so the predicted enthalpy, but a
residual here cannot be attributed to `A` rather than `B`. Liquid-standard
Gibbs energies are not an input: the dissolution comparison subtracts fusion
enthalpies, so its residual splits between liquid-standard enthalpy and
association enthalpy. The dissolution `standardized_residual` uses the source
uncertainty only; it omits the fusion-standard uncertainty and is not a
significance test. It complements the
implied heat-capacity diagnostic, which tests temperature derivatives of
association extents, and crystal closure, which compares sourced crystal
fusion functions with liquid activities. Like those diagnostics, the results
are reported only and never fit or select data.

## Crystal melting-point closure

`openimcc diagnose crystal-closure` writes `crystal-closure.csv` and
`crystal-closure.md`. The receipt identifies the melt pack, its binding digest,
and the content digest of the condensate table used for pure-liquid parent
standards. Use `--pack PATH`, `--condensate PATH`, and `--out DIR` to select
inputs and the output directory. This diagnostic uses the optional gas extra
for condensate-table loading.

For each sourced crystal φ, the reported saturation index is

`SI(T) = Σνᵢ log₁₀ aᵢ + ΔG°fus,parents(T)/(R T ln 10)`.

The Gibbs chain is crystal → crystalline oxide parents, evaluated within the
internally consistent Berman (1988) dataset so elemental reference terms
cancel, followed by crystalline oxide parents → the pack's pure-liquid parent
standards on the JANAF basis. SI is dimensionless; `ΔG°fus,parents` and the
closure residual are per mole of crystal formula units. `r = 0` is the
target at the sourced fusion anchor. Below that temperature, a stoichiometric
liquid is supercooled, so compare `r` with the mineral fusion Gibbs energy
`ΔG_fus,mineral(T) = G_liq − G_cr`.
For a stoichiometric liquid, `ΣνᵢG°ᵢ + RT ln(10)Σνᵢlog₁₀aᵢ = G_model,liq`; by
definition `ΔG°fus,parents = ΣνᵢG°ᵢ − G_cr`, so `r = G_model,liq − G_cr`.
Thus `miss = r − ΔG_fus,mineral(T)` is the difference between the model liquid
and the fusion-derived liquid target. The top-level
`fusion_anchor_used_in_fit` field is true when the selected pack's matching row
cites that fusion anchor as a fit input; those comparisons are in-sample and
are not held-out validation. The vapour-product equivalent is
`miss_kJ_mol × 1000/(R T ln 10)`; the factor 1000 converts kJ to J, so this
value is dimensionless. The same conversion makes
`r_kJ_mol × 1000/(R T ln 10)` the vapour-product difference at coexistence,
where the target is zero.

The flat CSV fields `closure_miss_kJ_mol` and
`closure_miss_vapor_product` are evaluated at the phase temperature in
`melting_point_K`; `independent_deltaG_fusion_kJ_mol` is evaluated at that
same temperature. This field name identifies the sourced fusion term; it does
not establish that the comparison is held out. `fusion_anchor_used_in_fit`
records whether the selected pack cites that anchor. At the sourced fusion
anchor, `ΔG_fus = 0` and
`miss = r`. If the sourced fusion temperature differs from the phase
melting point, `ΔG_fus` at the phase melting point need not be zero. For
example, gehlenite's 1863 K fusion anchor gives `ΔG_fus = 3.70 kJ mol⁻¹` at
its 1823 K phase melting point. The nested `in_range_node` values instead
refer to the node's own `temperature_K`.

The seven sourced mineral fusion targets currently use the linear
approximation
`ΔG_fus(T) = ΔH_fus(Tm)(1 − T/Tm)`, flagged in the phase data; the calculation
does not read or apply a measured `ΔCp`. Diopside's reference is an
incongruent melting onset and is explicitly flagged. As `T → Tm` for the
source fusion anchor, `ΔG_fus → 0`, so `miss` approaches `r`. The residual
still cannot identify whether a mismatch comes from free-oxide activities or
the liquid-standard Gibbs terms.

The public `saturation_indices`, `liquidus_bracket`, and `liquid_only_notice`
helpers expose the same source-bounded calculation to Python callers. See
[Crystal saturation and liquidus brackets](../guide/liquidus.md) for the typed results,
range behavior, current melting-point misses, and phases that still lack data.

The zero of SI is reported as a liquidus on cooling: SI is positive on its
lower-temperature side. The melting-point residual and last in-source-node
residual are both reported without fitting or pass/fail scoring. A pure oxide
at its JANAF melting anchor has activity one and zero fusion Gibbs energy, so
its control SI is zero. Crystal functions refuse temperatures outside their
row-specific source range rather than silently extrapolating.

The source rows and units are recorded in
`src/openimcc/data/diagnostics/crystal-phases.json`. Berman's assessed crystal
functions are compared with Robie & Hemingway (1995) where the corresponding
published values are available; the comparison is a source check, not a fit
target.

## Sources without numeric scores

The data file also records Richet & Bottinga (1985), Stebbins, Carmichael & Moret
(1984), and Lange & Navrotsky (1992) as unscored entries with the reason each is
not scored. No composition-matched liquid Cp excess with a usable numeric
uncertainty was available for those records when this dataset was prepared.
