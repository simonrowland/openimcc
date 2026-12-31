# Trace components outside the eight-oxide melt model

`evaluate()` accepts registered unmodelled components outside the eight model
oxides at any finite fraction for which their source or fallback laws and the
melt solve remain finite. It solves the eight majors after renormalizing over
those majors. The 1 mol% per-component and 2 mol% total limits delimit the
calibrated dilute envelope; crossing either limit adds a flag that the class
envelope is extrapolated beyond its calibrated x. A typed
`trace_components_outside_melt_model` notice lists each trace mole fraction,
the total, and a per-major `bias_bound_dex`. Each row uses the strict
mass-balance bound `b = log10(1 + Σ((1 + ν) x_trace) / x_free)`, where `x_free`
is the solved free-major fraction and `ν` is the registered maximum binding
stoichiometry. The conservative mass-balance bound is reported even above
0.01 dex;
its interval scales with trace exposure and the extrapolated class envelope is
also recorded as unquantified. Activities remain available and scoring
eligibility is the caller's decision.

The MnO and Cr₂O₃ class calibration grids span 1400–2200 K and ΔIW −6 to +4.
The grids apply to helper-based activity estimates. The D066 `evaluate()` path
solves MnO as a full component with its MnSiO3, Mn2SiO4, and MnAl2O4 associates
alongside the majors; MnO does not enter the trace bound. `evaluate()` has no
fO2 input or calibrated-melt identity, so Cr₂O₃ helper estimates report
`DEPENDS` and use the strict bound. Call `evaluate_redox()` to request closed or
imposed oxygen and Fe/Mn redox bookkeeping. The calibration table and
derivation are beside the shared trace registration.

Each registered component uses the best available activity estimate: source
associate rows or helpers first, then a published `γ·x` guide, then ideal
mixing `a = x`. The final rung is flagged `ideal_mixing_assumption` and is an
estimate, not a bound. The current `γ·x` table uses γ(MnO) = 1.9 and
γ(CrO1.5) = 31.1 as guides from Sossi and Fegley (2018, Table 2,
pp. 409–410, [doi:10.2138/rmg.2018.84.11](https://doi.org/10.2138/rmg.2018.84.11)).
The shared registration table is in `openimcc.trace_components`.
Finite review-γ laws continue outside their declared temperature,
composition, and oxygen-fugacity evidence windows; their trace estimates carry
the violated axes and an unquantified extrapolation record. The CrO1.5
`γ·x` fallback also continues outside its 0.0008–0.0069 source range with an
extrapolation flag. Missing sources or standards and nonfinite conversions
still leave that trace estimate unavailable.
`melt.trace_activities()` returns a read-only mapping from trace oxide to its
existing `TraceActivityEstimate`. Refused estimates remain in the mapping with
`activity=None` and their refusal `code`.

In `evaluate_gas()`, Cl and F traces do not supply the Cl2 and F2 gas-parent
fugacities, and SO3 does not supply the S2 fugacity, so those channels are
refused unless the caller supplies the corresponding gas-standard activity.
Elemental S uses the sulfur helper to supply a(S2)=f(S2)/p° on the JANAF
1-bar gas standard. Na/K oxide and elemental vapours remain available at
all finite registered trace fractions; when Cl or F traces are present without their
corresponding fugacity, their flags identify omitted alkali halides and warn
that total alkali volatility may be underestimated.
When `composition_wt_pct` includes registered traces, gas channels retain
the conservative bounds of their major parents in their domain flags.
Nonzero or invalid composition keys outside the melt basis and registered
trace set are refused with the melt evaluator's typed error; registered traces
beyond their calibrated fractions are evaluated and flagged when finite. Finite
numeric zero-valued unsupported keys are ignored. Calls that supply activities without
`composition_wt_pct` do not enter this composition-validation path.

`openimcc.element_to_parent_oxide(element, amount_mol)` converts moles of a
registered element to its parent-oxide formula-unit amount and returns the
oxide name, amount in moles, and cations per oxide formula unit. The returned
value is an amount on the oxide basis, not an activity; use the melt model to
obtain the oxide activity.

The reported derived-property checks are documented in [Diagnostics](../data/diagnostics.md).

## Chromium: which rule applies, and what is untested

With iron present, the default redox solve gives both a(Cr₂O₃) and the
Cr(II)/Cr(III) split. If you know the oxygen fugacity, these calls use that
split even without iron:

- `evaluate_redox()` with an imposed oxygen fugacity returns the split.
- `openimcc.trace_components.resolve_trace_activity(..., fO2_bar=...)`
  returns a(Cr₂O₃).
- `evaluate_gas()` returns the vapour pressures when you pass `fO2`,
  `composition_wt_pct` and a datapack or profile.

`evaluate()` takes no oxygen fugacity. Without iron it counts all chromium
as Cr(III) and uses (31.1 × x(CrO₁.₅))². This switch can cause a jump.
At 1873 K in a melt with 49.6 wt% SiO₂, 20 CaO, 15 MgO, 15 Al₂O₃ and
0.4 Cr₂O₃, replacing just 0.000001 wt% SiO₂ with FeO lowered a(Cr₂O₃)
from 0.00920 to 0.00367, a factor of 2.5.

In one iron-free magnesian basalt at 1773 K, predicted Cr(II) shares
were within six percentage points of all four measurements at different
oxygen pressures (Schreiber & Haskin, 1976, Proc. 7th Lunar Science
Conference, p. 1221, Figure 4 on p. 1229). These data were independent of the
fit. The sample in pure oxygen also contained about 10% Cr(VI), which the model
omits, so that point tests only the small Cr(II) share. In
CaO–SiO₂–CrOₓ slags at 1803–1923 K, the model overpredicted
log₁₀(Cr(II)/Cr(III)) by 1.6 on average at up to 5 mol% total Cr
on a cation basis and 1.9 above that. These Ca-rich or Cr-rich slags
exceed the calibration range in composition and temperature
([Morita et al., 1999](https://doi.org/10.1002/srin.199905647), steel research
70, 319–324, and [Xiao et al., 2002](https://doi.org/10.1007/s11663-002-0039-9)).

At fixed oxygen fugacity and low loading, the redox activity rises almost
linearly with Cr₂O₃ content. The 1873 K slag series of Morita et al., which
starts at 1.6 mol% CrO₁.₅, favours this dependence over a square law. The
available data cannot distinguish the two at lower, lunar abundances. These checks
included no iron-bearing melts.

For a low-Ti mare melt with 0.4 wt% Cr₂O₃ at log₁₀(fO₂/bar) = −10.2,
applying the square law to just the predicted Cr(III) would lower the
partial pressures of Cr, CrO, CrO₂ and CrO₃ by a factor of 2.6 at
1873 K and 5.7 at 2100 K. These factors illustrate how much the choice
of law matters. The full uncertainty in chromium vapour remains unknown.
