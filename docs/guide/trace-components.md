# Trace components outside the eight-oxide melt model

`evaluate()` accepts registered unmodelled components outside the eight model
oxides when each is at most 1 mol% and their combined amount is at most 2 mol%.
It solves the eight majors after renormalizing over those majors. A typed
`trace_components_outside_melt_model` notice lists each trace mole fraction,
the total, and a per-major `bias_bound_dex`. Each row uses the strict
mass-balance bound `b = log10(1 + Σ((1 + ν) x_trace) / x_free)`, where `x_free`
is the solved free-major fraction and `ν` is the registered maximum binding
stoichiometry. The conservative mass-balance bound is reported even above 0.01 dex;
activities remain available and scoring eligibility is the caller's decision.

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
`melt.trace_activities()` returns a read-only mapping from trace oxide to its
existing `TraceActivityEstimate`. Refused estimates remain in the mapping with
`activity=None` and their refusal `code`.

In `evaluate_gas()`, Cl and F traces do not supply the Cl2 and F2 gas-parent
fugacities, and SO3 does not supply the S2 fugacity, so those channels are
refused unless the caller supplies the corresponding gas-standard activity.
Elemental S uses the sulfur helper to supply a(S2)=f(S2)/p° on the JANAF
1-bar gas standard. Na/K oxide and elemental vapours remain available at
all accepted trace fractions; when Cl or F traces are present without their
corresponding fugacity, their flags identify omitted alkali halides and warn
that total alkali volatility may be underestimated.
When `composition_wt_pct` includes registered traces, gas channels retain
the conservative bounds of their major parents in their domain flags.
Nonzero or invalid composition keys outside the melt basis and registered
trace set are refused with the melt evaluator's typed error; known traces
above their caps use its trace-limit error. Finite numeric zero-valued
unsupported keys are ignored. Calls that supply activities without
`composition_wt_pct` do not enter this composition-validation path.

`openimcc.element_to_parent_oxide(element, amount_mol)` converts moles of a
registered element to its parent-oxide formula-unit amount and returns the
oxide name, amount in moles, and cations per oxide formula unit. The returned
value is an amount on the oxide basis, not an activity; use the melt model to
obtain the oxide activity.

The reported derived-property checks are documented in [Diagnostics](../data/diagnostics.md).
