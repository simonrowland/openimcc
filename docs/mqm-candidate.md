# Opt-in Wu MgO–SiO₂ MQM candidate

Select this fixed-parameter candidate with
`evaluate(composition, T_K, profile="mqm-candidate")`. It is opt-in; the
default D066 pack and its outputs are unchanged. The public candidate is
binary-only: MgO and SiO₂ must both be positive, their combined amount must be
at least 0.98 of total parent moles, and every other parent must be below
0.01 of total parent moles. Other feeds raise
`ImccMQMCandidateOutOfScopeError` (`imcc_mqm_candidate_binary_only`) because
multicomponent melts need a multicomponent extension. If a feed also exceeds
the general composition envelope, that envelope refusal takes precedence;
allowing the envelope check does not bypass the MQM binary-only refusal. The
fixed binary
activities come from Wu, Eriksson, Pelton & Blander (1993),
*ISIJ International* 33, 26–35, Eqs. (7)–(8), p. 30,
[doi:10.2355/isijinternational.33.26](https://doi.org/10.2355/isijinternational.33.26).
They are transcribed as published and are not fitted to the multicomponent
results.

## Gibbs function

The candidate starts from default D066 with `Mg2SiO4` and `MgSiO3` inactive,
then adds

~~~text
G = G_D066(with Mg2SiO4 and MgSiO3 removed) + N_f * g_E(y)
y = n*(SiO2) / (n*(MgO) + n*(SiO2))
g_E = g_Wu(y,T) - R*T*((1-y)*ln(1-y) + y*ln(y))
mu*_Mg,E = g_E - y * dg_E/dy
mu*_Si,E = g_E + (1-y) * dg_E/dy
~~~

`g_Wu` is the existing binary pair-approximation mixing function, including
its ideal free-oxide entropy. D066 already supplies that ideal entropy, so the
embedded Gibbs function adds only the excess part. There is no Wu standard-
state sum in `G`: the binary join is reported in Wu standards before
conversion. Algebraically, a melt with no MgO has no MQM contribution, but the
public candidate refuses it as outside the binary scope. Only
`evaluate_mgo_sio2_mqm()` converts its returned binary activities to OpenIMCC
liquid standards.

The free-pool subsystem uses only MgO and SiO₂. It is not Wu's Toop extension,
and other oxides do not dilute `y`. Retained D066 associates—including
CaMgSi2O6, Ca2MgSi2O7, and Mg2Al4Si5O18—keep their coefficients and respond to
the corrected free-parent potentials. They were calibrated alongside the two
removed binary silicates. The solver normalizes the full Gibbs function by
`D = 1 + Σⱼ(Sⱼ−1)xⱼ`, the oxide formula units per total-species mole; the
candidate excess contributes `(xMgO+xSiO2)gE(y)` on that same basis. The
partial potentials are derivatives of the extensive `N_f*gE` term and enter
every active complex's mass-action equation. No Na interaction is added. The
earlier multicomponent integration allowed Na activities to move indirectly
through shared speciation and the changed `D`; those feeds are now refused by
the binary-only gate described above.

Before the scope gate, an exposed Na₂O–SiO₂ control (xNa2O=0.291,
xSiO2=0.709, 1673 K) returned the same parent activities and `D` as default,
with common species fractions within 1e-14. That historical result is no longer
returned by `profile="mqm-candidate"`, because the feed has no MgO. The exposed
lunar-mare basalt recipe contains several major oxides; an earlier
single-liquid calculation reported `D=1.99953→1.89853`,
`Δlog10 a(Na2O)=−1.85791`, and `Δlog10 a(SiO2)=+0.34398`. The current
candidate returns `ImccMQMCandidateOutOfScopeError` for that feed, not a
two-liquid refusal. These historical multicomponent results motivate keeping
the candidate binary-only. The Wu coefficients remain fixed and unfitted.

For accepted effectively-binary feeds, the loaded solve uses deterministic
multistart and adds the Wu-strength
continuation endpoint to the converged root candidates. It discards roots that
fail the projected speciation stability check or the free-pool split check,
then chooses the remaining root with the lowest Gibbs energy per feed formula
unit. With `x` denoting total-species mole fractions and `Sⱼ` the oxide units
in complex `j`, that comparison is
`[RT(Σᵢxᵢln xᵢ − Σⱼxⱼln Kⱼ) + (xMgO+xSiO2)gE(y)] / D`.
At fixed feed, the parent standard-state terms are common to every root and
cancel. The binary-join regression test compares the selected activities to
Wu's published mixing curve. The continuation follows the ideal association
root with the Wu term raised adaptively from zero to full strength, and its
endpoint is considered alongside direct roots. If neither path produces a
converged root, the solve raises a typed `ImccNonconvergenceError`.

For accepted effectively-binary feeds, the embedded solver checks each
converged free MgO–SiO₂ pool against the sampled lower convex hull of Wu's
binary Gibbs curve. A pool inside or within one hull-grid step of the
silica-rich two-liquid interval raises `ImccMQMCandidateNonconvexError`. The
other-parent threshold admits trace oxides; this remains a binary pool test,
not a multicomponent common-tangent calculation. A rootless solve alone is not
classified as proof of a miscibility gap. `evaluate_redox()` and
`equilibrate()` return the binary-only refusal for feeds outside this scope.
For effectively binary feeds with both MgO and SiO₂, `equilibrate()` retains
its separate typed `unsupported_nonconvex_model` refusal because its crystal
optimizer does not carry the MQM block through the liquid path.

## Exposed-source diagnostics

These are historical diagnostics from the previous multicomponent candidate
behavior; the current binary-only profile refuses the Hashimoto and Markova
feeds. Under the same self-buffered oxygen-balance flux calculation, Hashimoto's
Table 5 starting composition changes the predicted Fe/Si preference from
`+1.19` to `+0.50` dex. The previously reported Markova panel VI diagnostics
at the evolved residue compositions are Mg-first at `+1.18` and `+2.51` dex.
Replaying the gas calculation with this candidate's OpenIMCC-standard
activities gives `+1.16` and `+2.49` dex; both calculations remain Mg-first.
The Markova compositions come from a table transcription that has not been
checked against the page images, so these values and the observed direction of
loss are provisional. The calculation treats the charge as fully liquid, and
crystal saturation is unresolved. These are model diagnostics,
not fitted binary activities or independent validation of the gas calculation.

## Full residual replay

The pre-scope-change candidate was replayed against the full scored residual
set on the same rows as the default (melt activity 1,023, vapour 1,750, SiO
evolution 164; the default replay reproduces the stored predictions to
1.5e-13 dex). The table records historical multicomponent behavior; the
current candidate refuses feeds that fail the effectively-binary MgO–SiO₂
gate.
Median
|log10(model/measured)| per melt-activity cell, default → candidate:

| Cell | n | Median abs residual (dex) | Signed median (dex) |
|---|---:|---:|---:|
| binary silicate, 1700–1950 K | 102 | 0.371 → 0.268 | −0.334 → −0.029 |
| binary silicate, 1950–2200 K | 27 | 0.358 → 0.036 | −0.014 → +0.003 |
| ternary silicate, 1700–1950 K | 112 | 0.411 → 0.356 | −0.313 → −0.262 |
| Na-silicate, 1323–1700 K | 253 | 0.161 → 0.201 | −0.001 → −0.074 |
| CMAS, 1700–1950 K | 38 | 0.473 → 0.473 | −0.278 → −0.413 |
| CAS, 1700–1950 K | 364 | unchanged | unchanged |

The MgO–SiO₂ binary bias is removed. The earlier Na-silicate 1323–1700 K
regression, CMAS signed median, and mare-basalt Na₂O activity shift are
multicomponent results from the previous behavior and are now refused by the
binary-only gate. The CMAS regression remains unattributed: possible
mechanisms include the binary-only free-pool treatment, changes to retained
associate speciation, and root selection. No matched CMAS comparison isolates
those effects, and the scored rows were not inspected. No coefficient was
changed to reduce the residuals.

Before the root-selection, seed, and binary-only scope fixes, the candidate
refused 46 rows that the default scored: 32
`ImccSpeciesPairMultipleRootsError`, 11 `ImccMQMCandidateNonconvexError`, and
3 `ImccNonconvergenceError`. The post-scope-change full replay has not been
run, so these are historical counts, not current refusal totals. The
candidate remains opt-in and binary-only.

The opt-in profile uses the same packaged gas, condensate, and redox packs as
the default profile. The new Gibbs parameters and inactive-row reasons are
part of the candidate pack's binding digest and ancestry record.
