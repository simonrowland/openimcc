# Opt-in MQM candidates

| Profile name | Pack |
|---|---|
| `mqm-candidate` | `imcc-sf04-d066-mqm-candidate-v3.json`; the bare name tracks the newest candidate |
| `mqm-candidate-v3` | `imcc-sf04-d066-mqm-candidate-v3.json`; alias for the bare name |
| `mqm-candidate-v2` | `imcc-sf04-d066-mqm-candidate-v2.json`; preserves the earlier four-oxide candidate |

These profiles are opt-in. The default D066 profile and its outputs remain
unchanged. The binary-only v1 pack remains in the manifest as a historical
version.

## v2 CaO–MgO–FeO–SiO₂ candidate

The v2 scope gate accepts feeds whose CaO, MgO, FeO, and SiO₂ parent moles
sum to at least 0.98 of total parent moles, while each other parent is below
0.01. Feeds outside that set raise
`ImccMQMCandidateOutOfScopeError` with code
`imcc_mqm_candidate_binary_only`. The same gate applies to `evaluate_redox()`
and `equilibrate()`. An independent composition-envelope refusal can occur
first; allowing envelope extrapolation does not bypass this MQM scope gate.
The v1 pack and its binary-only rule remain available by loading the pack
directly. Closed-redox evaluation uses the selected MQM profile within its
scope. `equilibrate()` and liquid-boundary calculations apply the same scope
gate, then return `unsupported_nonconvex_model` for an in-scope feed with an
active MQM term because their crystal optimizer does not carry that term.

## Free-pool model

The pack starts from D066 v4 and deactivates the five simple binary silicate
associations `Mg₂SiO₄`, `MgSiO₃`, `CaSiO₃`, `Ca₂SiO₄`, and `Fe₂SiO₄`. All other
D066 rows and parent liquid standards are retained. The fixed Wu
pair-approximation term is added to the free CaO–MgO–FeO–SiO₂ oxide pool. The
D066 free-pool ideal entropy remains in the base Gibbs function; the embedded
term supplies the pair-model excess only.

For free-pool amounts `nᵢ` and coordination numbers `zᵢ`, the model uses
equivalent fractions `Yᵢ = zᵢ nᵢ / Σⱼ zⱼ nⱼ`. Pair fractions `pᵢⱼ` are symmetric,
sum to one, and satisfy `Yᵢ = pᵢᵢ + ½ Σⱼ≠ᵢ pᵢⱼ`. With `pᵢᵢ = uᵢ²`, pair
equilibrium gives `pᵢⱼ = 2 exp(−Δgᵢⱼ/(2RT)) uᵢuⱼ`, where
`Δgᵢⱼ = ωᵢⱼ − Tηᵢⱼ`. Solving these balances minimizes the pair Gibbs energy.
The excess per mole of free-pool oxide formula units is

```text
gE = [Σ zᵢnᵢ / (2Σ nᵢ)] *
     [RT Σᵢ≤ⱼ pᵢⱼ ln(pᵢⱼ / ((2−δᵢⱼ)YᵢYⱼ))
      + 1/2 Σᵢ<ⱼ pᵢⱼ Δgᵢⱼ]
```

The logarithm arguments are dimensionless; `ω` is in J/mol pair exchange,
`η` is in J/(mol K) pair exchange, and `gE` and the resulting excess
chemical potentials are in J/mol oxide. In the asymmetric Toop rule, each
silica–basic pair evaluates its binary polynomial at the full-pool
`Y_SiO₂`. Each basic–basic pair evaluates its polynomial at the pair-normalized
fraction of the named oxide: `Y_first/(Y_first+Y_second)`. There is no fitted
ternary coefficient.

The free-pool excess chemical potentials enter parent activities as
`aᵢ = aᵢ,D066 exp(μᵢ,E/RT)`. They also enter the mass-action equations for every
retained D066 associate. The same multicomponent excess Gibbs function is
included in root ranking. Deterministic multistart and continuation remain in
place. The model first selects the lowest-Gibbs eigenvalue-stable root. If
that root's pool TPD is below `−tolerance`, it evaluates the full-liquid TPD
at that root's own pool witness(es), re-equilibrating the retained associates
there. It refuses with `imcc_mqm_candidate_nonconvex` if the full-liquid TPD
is below `−tolerance` or a witness solve fails; it does not fall through to a
higher-Gibbs root.

The stability gate first uses a free-pool tangent-plane multistart as a screen.
Only when it finds a negative pool TPD, the model maps that pool minimizer to
parent composition, re-equilibrates retained associates, and evaluates the
full-liquid distance at the selected root's own pool witness(es). This is a
confirmation of the pool witness, not a certified global minimization. The
pool and full-liquid distances and tolerance are in J/mol oxide.
For an effectively binary MgO–SiO₂ pool, v2 routes through the original v1
binary evaluator and preserves its binary miscibility-gap check and numerical
behavior.

## Published binary parameters

The thesis equations below were transcribed from rendered page images. `Y`
means the silica equivalent fraction in the complete pair basis for a
silica–basic pair. The basic–basic expansion variable is the pair-normalized
equivalent fraction named in the table. All `ω` coefficients are J/mol pair
exchange; all `η` coefficients are J/(mol K) pair exchange.

| Pair | `ω` | `η` | Expansion variable and locator |
|---|---|---|---|
| MgO–SiO₂ | `−86090 − 48974Y + 328109Y⁷` | `−37.656Y + 125.52Y⁷` | `Y = Y_SiO₂`; Wu 1992 thesis, printed p. 114 / PDF p. 148, Eqs. 2-3-5/6; byte-identical to v1 and cross-checked against Wu et al. 1993 ISIJ Eqs. 7–8 |
| CaO–SiO₂ | `−158218 − 37932Y − 90148Y⁵ + 439893Y⁷` | `−19.456 + 133.888Y⁷` | `Y = Y_SiO₂`; printed p. 118 / PDF p. 152, Eqs. 2-3-7/8; cross-check: Hudon, Jung & Baker 2004, JGR 109 B03207, Eq. 14 at P = 0 |
| FeO–SiO₂ | `−17697 − 38528Y + 842570Y⁵ − 1549201Y⁶ + 962015Y⁷` | `−16.736 + 62.76Y⁷` | `Y = Y_SiO₂`; printed p. 122 / PDF p. 156, Eqs. 2-3-9/10; cross-check: Wu et al. 1993 ISIJ Eqs. 9–10; total Fe as FeO on the Fe-saturated basis |
| CaO–MgO | `45329 − 30583X_Ca` | `0` | `X_Ca = Y_Ca/(Y_Ca+Y_Mg)`; printed p. 181 / PDF p. 215, Eq. 2-3-48 |
| CaO–FeO | `−82362 − 40052X_Fe⁷` | `−20.92` | `X_Fe = Y_Fe/(Y_Ca+Y_Fe)`; printed p. 173 / PDF p. 207, Eqs. 2-3-40/41 |
| FeO–MgO | `3347` | `0` | constant; printed p. 183 / PDF p. 217, Eq. 2-3-50 |

The model-basis locator is Wu 1992 thesis, printed p. 59 / PDF p. 93. It uses
the Pelton–Blander 1986 variant with `z = 2`,
`b_SiO₂ = 1.3774`, and `b_MO = 0.6887` for MgO, CaO, and FeO. The stored
coordination numbers are `z_SiO₂ = 2.7548875` and
`z_MO = 1.37744375`, unchanged from the existing MgO–SiO₂ candidate. The
asymmetric interpolation is from Wu 1992 thesis Eq. 4-1-8a (printed p. 291 /
PDF p. 325). The CaO–SiO₂ expression matches Hudon et al. at zero pressure.
The FeO–SiO₂ expression agrees with Wu et al. ISIJ Eqs. 9–10. No
coefficients were fitted to benchmark or scored data.

Each two-oxide limit is tested against its published pair expression. In
particular, the MgO–SiO₂-only v2 path calls the original v1 evaluator, so that
limit remains numerically identical. A CaO–MgO–SiO₂ edge test checks
continuity as CaO tends to zero.

## Exposed Kume comparison

The exposed Kume 2000 ISIJ Table 1 CaO–SiO₂ measurements provide 12 binary
slag compositions at 1823 and 1873 K and two oxide activities per composition.
The measured values use pure-solid oxide standards; the comparison converts
them to pure-liquid standards with the existing benchmark conversion, then
reports `log10(model/measured)`. This is a diagnostic comparison only; these
rows were not used to adjust any parameter.

| Rows | Median absolute residual | Signed median residual |
|---:|---:|---:|
| 24 activities, 12 CaO–SiO₂ compositions | 0.19129 dex | +0.19129 dex |

## Limits

Wu 1992 Table 4-7 (printed p. 346) did not optimize CaO–MgO–SiO₂, so this
ternary is a binary-derived Toop prediction. Refusals below the 1687–1689 °C
MgO–SiO₂ and CaO–SiO₂ binary monotectics are metastable liquid-only unmixing
predictions, not observed two-liquid fields. Wu's table also marks CaO–FeO–SiO₂
as optimized, but the compatible ternary coefficients for this parameterization
are unavailable; the v2 values there do not reproduce that separate assessment.
The v2 model does not add alumina. Alkalis, TiO₂, MnO, and other parents
remain outside its stated scope.

The default profile does not select this candidate. The full test suite
retains default-output checks; focused candidate checks cover all six binary
limits, CaO–MgO–SiO₂ continuity, pool tangent-plane stability, the typed
basalt refusal, and the exposed Kume comparison.

## v3 alumina extension

Select this immutable pack with
`evaluate(composition, T_K, profile="mqm-candidate")` or the
`mqm-candidate-v3` alias. Both names load the v3 pack. Use
`profile="mqm-candidate-v2"` for the earlier four-oxide pack. The v3 model
component is AlO₁.₅;
each Al₂O₃ parent mole supplies two model-component moles. Its stored
coordination is `z_AlO1.5 = 2 × 0.75 × 1.37744375 = 2.066165625`, consistent
with v2’s `b_SiO2` and P2’s rounded `b_AlO1.5 = 1.0331`. The implementation
also corrects the free-pool ideal entropy from the D066 Al₂O₃ parent basis to
the AlO₁.₅ component basis.

SiO₂ is the asymmetric component; CaO, MgO, FeO, and AlO₁.₅ are the basic
group (P1, printed p. 808). The new pairs are:

| Pair | `ω` | `η` | Locator |
|---|---|---|---|
| CaO–AlO₁.₅ | `−121164 − 353674 Y_Al⁴` | `−27.196 − 115.06 Y_Al⁴` | P1, Eqs. 14–15, printed p. 810 |
| AlO₁.₅–SiO₂ | `4800 + 100784 Y_Si³ − 142068 Y_Si⁵ + 78571 Y_Si⁷` | `0` | P1, Eq. 16, printed p. 811 |
| MgO–AlO₁.₅ | `−79220 + 97424 Y_Al⁶ − 122913 Y_Al⁷` | `−19.665` | P2, Eqs. 11–12, printed p. 194 |
| FeO–AlO₁.₅ | `−64651 − 28738 Y_Al²` | `−47.698` | P2, Eqs. 20–21, printed p. 197 |

Silica pairs use full-pool `Y_SiO2`; basic–basic pairs use the pair-normalized
equivalent fraction of the named component, as in v2. P1’s two CaO–AlO₁.₅–SiO₂
terms (printed p. 812) modify `ω(CaO–SiO₂)` by
`−88144 (Y_Al/(Y_Ca+Y_Al))²` and `ω(AlO₁.₅–SiO₂)` by
`−48668 Y_Ca/(Y_Ca+Y_Al)`. The analytic ratio derivatives are included in the
pair-gradient calculation and checked against finite differences.

The associate rule is mechanical: deactivate an Al-bearing D066 liquid row
when every parent with nonzero stoichiometry is in
`{CaO, MgO, FeO, Al2O3, SiO2}`. This deactivates `MgAl2O4`, `Al6Si2O13`,
`CaAl2O4`, `CaAl4O7`, `Ca12Al14O33`, `CaAl2Si2O8`, `Ca2Al2SiO7`, `FeAl2O4`,
`CaAl12O19`, and `Mg2Al4Si5O18`; their ordering is represented by the free-pool
pair model. The eight active Al-bearing rows `NaAlSiO4`, `NaAlSi3O8`,
`NaAlO2`, `NaAlSi2O6`, `KAlSiO4`, `KAlSi3O8`, `KAlO2`, and `KAlSi2O6` remain
active because each contains Na₂O or K₂O outside the pool. `KCaAlSi2O7` also
contains K₂O and remains in its pre-existing inactive D066 state. The five
simple binary silicate rows deactivated by v2 remain inactive for the same
free-pool ordering reason.

P1’s printed checks reproduce from the binary equations: at 1500 °C and
`x_AlO1.5 = 0.60`, CaO activity is `0.036984` versus about `0.04` read from
Fig. 2 (printed p. 810); for AlO₁.₅–SiO₂ at 1890 °C, the maximum integral
excess Gibbs energy is `5014 J/mol` versus “about 5 kJ/mol” in the text
(printed p. 811). P2 Table II (printed p. 198), at 2200 °C and
`x_AlO1.5 = 0.5`, gives computed/printed `a_MgO = 0.309925/0.310` and
`a_AlO1.5 = 0.404657/0.405`; for FeO–AlO₁.₅, computed/printed
`a_AlO1.5 = 0.607814/0.608`. These are liquid-activity checks, not invariant
calculations, so no Table I solid data are needed. The reproducible derivation
is in `tests/test_mqm_candidate_v3.py`.

For the metastable AlO₁.₅–SiO₂ consolute, the image-checked Eq. 16
coefficients are used as printed: the calculated 1308.32 °C at 61.39 mol%
SiO₂ is 4.7 K below P1’s printed 1313 °C at 61 mol%, within its stated
±25 °C diagram uncertainty for `X_SiO2 < 0.8`.

Only those two CaO–AlO₁.₅–SiO₂ corrections are added. MgO–AlO₁.₅–SiO₂,
CaO–MgO–AlO₁.₅, FeO-bearing ternaries, and quaternaries remain binary-derived
Toop predictions. Jung, Decterov & Pelton 2004 MAS terms use a different,
newer formalism and are not used. The scope gate still requires the five
parents to total at least 0.98 and every other parent to be below 0.01; the
existing refusal codes remain. On feeds without Al₂O₃, v3 matches v2, including
the exposed Kume CaO–SiO₂ comparison. The v3 tests also cover all ten binary
limits, the ternary derivatives, scope, and a stable CMAS liquid at 1873 K.
