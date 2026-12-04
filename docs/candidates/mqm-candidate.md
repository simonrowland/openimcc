# Opt-in CaO–MgO–FeO–SiO₂ MQM candidate

Select the fixed-parameter candidate with
`evaluate(composition, T_K, profile="mqm-candidate")`. The named profile now
loads the immutable v2 pack, `imcc-sf04-d066-mqm-candidate-v2.json`. The
binary-only v1 pack remains in the manifest as a historical version. Neither
pack is the default: the default D066 profile and its outputs remain
unchanged.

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
The model also does not add alumina. An Al₂O₃ extension needs the
Eriksson–Pelton 1993 parameterization in *Metallurgical Transactions B* 24B,
807. Alkalis, TiO₂, MnO, and other parents remain outside the stated scope.

The default profile does not select this candidate. The full test suite
retains default-output checks; focused candidate checks cover all six binary
limits, CaO–MgO–SiO₂ continuity, pool tangent-plane stability, the typed
basalt refusal, and the exposed Kume comparison.
