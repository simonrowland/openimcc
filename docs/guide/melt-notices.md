# Melt notices

Melt notices report evidence limits or measured comparisons. They do not alter
the solved activities. The default melt pack is D066 v4. D066 v5 is the scored
identity for the pack-specific activity and crystal comparisons below; the
default D066 v4 receives their unscored notices. Hastie KEMS is separately
scored for identities including D066 v4 (−1.18 to −1.24 dex) and D066 v5
(−1.17 to −1.22 dex). The K–Al over-sequestration evidence is a measured result
for one illite melt, not a pack-specific residual.

For alkali-rich melts beyond the modeled silicate ladder, the existing
`species-coverage-edge` flag is the signal; it is based on solved
free-silica coverage.

| Code | Trigger | Evidence and meaning |
|---|---|---|
| `anorthite-row-sensitivity` (`anorthite-row-sensitivity-unscored`) | At least 0.002 (0.2%) of analytical Al₂O₃ is held in solved CaAl₂Si₂O₈ | Reason text: “anorthite-row-sensitivity: this is a model-sensitivity disclosure; the D066 v5 row was chosen on thermochemical consistency. Model-output shifts, not observed residuals: the isolated published FC87 row swap raises p(Na) and p(K) about 0.13–0.21 dex in basalt and regolith compositions, and p(Na) about 0.5 dex in a Na-bearing highland anorthosite at 1800–2100 K. On the alkali-free Stolyarova, Shornikov & Shultz (1996) CAS grid at 1933 K, log10 activities shift by up to 0.425 dex for Al2O3, 0.244 dex for CaO, and 0.291 dex for SiO2. Published activity comparisons are mixed. See docs/validation/anorthite-disposition.md. It is not a calibrated correction.” |
| Hastie KEMS bias notice (no stable code) | Any nonzero Na₂O or K₂O parent | Hastie (1981), KEMS case 4; the measured K pressure residual applies to scored pack identities. Other packs say that the comparison has not been evaluated. |
| `liquid-reference-source-construction-envelope` (`LiquidReferenceNotice`) | K₂O(g) pressure above 1765 K through 2473 K | `liquid_reference_status["K"].authority="extrapolated"`, `certified_T_K=(1765,2473)`, `band_value=0.33`, and `band_unit="dex log10 pK"`. Reason: the NASA Glenn/Gurvich and LH84 compilation bridge has an asymmetric source/construction spread, `envelope_dex=-0.15/+0.33`. The symmetric ±0.33 dex band is its outward bound, not a confidence interval or validated accuracy bound. |
| `low-temperature-uncertain` (`low-temperature-uncertain-unscored`) | Active Na₂Si₂O₅ association below 1700 K when using the scored D066 v5 identity | On D066 v5, Piacente & Matoušek (1973), MgO-cell p(Na), is about 0.54 dex low at 1278–1530 K; Richet, Bottinga & Téqui (1984) sodium-silicate calorimetric curvature misses its envelope by 1.5–3× at 1323–1700 K. Independent corroboration: Rego, Sigworth & Philbrook's (1985) transpiration data show D066 v5 low by 0.39 dex at 1573 K and 0.06 dex at 1673 K; at Na₂O·2SiO₂, Sanders & Haller's (1977) measurements, as quoted by Inoue & Suito (1982), are low by 0.57 dex at 1523 K and 0.50 dex at 1623 K. The low bias grows as temperature falls ([Rego et al.](https://doi.org/10.1007/BF02679722); [Inoue & Suito](https://doi.org/10.2355/isijinternational1966.22.514)). Other packs use `low-temperature-uncertain-unscored`. |
| `cao-sio2-activity-bias` (`cao-sio2-activity-bias-unscored`) | Effectively binary CaO–SiO₂, sub-basis x(CaO) 0.42–0.70, 1873–1933 K | Kume (2000) Table 1 and Omori & Sanbongi (1961) support low silica activity. Comparing D066 v5 with D066 v4, the refit shifts predicted log10(a(SiO2)) by 0.045–0.410 dex on x(CaO) [0.42, 0.56); on [0.56, 0.70] the shift is non-monotonic, spanning 0.076–0.479 dex and peaking near x(CaO)=0.614. These are v5−v4 changes; prior residual magnitudes are not inherited as v5 scores. Stolyarova (1991) Tables Ib/IIb give the stronger near-Ca₂SiO₄ comparison with the published closure caveat. Other packs use `cao-sio2-activity-bias-unscored`. |
| `cao-tio2-activity-bias` (`cao-tio2-activity-bias-unscored`) | Effectively binary CaO–TiO₂: (n_CaO + n_TiO2) / sum(n) ≥ 0.98, every other parent below 0.01 of total parent moles, and sub-basis x(TiO2) = n_TiO2 / (n_CaO + n_TiO2) in [0.379, 0.693]; temperature 2100–2315 K. Endpoints are inclusive. | Shornikov et al. (2020; DOI [10.1134/S0036024420070274](https://doi.org/10.1134/S0036024420070274)), Tables 3 and 5, report KEMS pressures and pure-liquid-standard activities at 2278 K; Table 5 uses a(CaO) from Eq. 23 and a(TiO2) from Eq. 22. On the scored D066 v5 identity, residuals log10(predicted/measured) across all ten Table 5 points range −0.790 to +0.499 dex for a(CaO) and −1.543 to −0.009 dex for a(TiO2). Over x(TiO2)=0.3791–0.4666, a(CaO) is high by +0.235 to +0.499 dex and a(TiO2) is low by 1.348 to 1.543 dex. Table 2 x(TiO2)=0.5 comparisons span 2100–2315 K and bound the notice window. A two-associate refit was tried and not adopted pending independent data. Other pack identities use `cao-tio2-activity-bias-unscored` and do not inherit D066 v5 residuals. |
| `multicomponent-activity-pattern` (`multicomponent-activity-pattern-unscored`) | Each of SiO₂, CaO, MgO, and Al₂O₃ exceeds 1 mol% of complete parent moles; 1700–3000 K | On D066 v5, Kume et al. (2000; DOI [10.2355/isijinternational.40.561](https://doi.org/10.2355/isijinternational.40.561)) synthetic CAS/CMS/CMAS slags measured at 1823–1873 K give SiO₂ residuals (log₁₀(predicted/measured), after solid-to-liquid standard conversion) that decrease with NBO/T in CAS (Table 2: slope −0.238 dex/NBO/T, n=47) and CMS (Table 3: −0.362, n=27); this direction is measured on CAS/CMS, not on four-oxide CMAS. The CAS+CMS+CMAS slice has RMSEs of 0.47 dex for SiO₂ (n=72), 0.59 for CaO (n=87), and 0.50 for MgO (n=43). Trigger-matching four-oxide CMAS (Table 4) has no SiO₂ rows; its CaO and MgO RMSEs are 0.81 and 0.57 dex (n=15 each). CaO and MgO residuals become more positive with NBO/T. Al-bearing association, temperature, and source method are confounded; NBO/T is descriptive and no cause is established. Effectively binary Kume CaO–SiO₂ slopes are near zero. A regression of binary CaO–SiO₂ KEMS activities from Stolyarova et al. (1991, 1933 K) gives a CaO slope of about +0.2 to +0.3 dex/NBO/T; their silica table conflicts with the paper's own closure, and this binary result does not establish the multicomponent pattern. Kume's evidence is limited to 1823–1873 K, not the full notice domain. Other identities use `multicomponent-activity-pattern-unscored` under the same gate. |
| `melt-composition-envelope` (`melt-composition-envelope-unscored`) | CMAS with CaO, MgO, Al₂O₃, and SiO₂ each above 1 mol%, no other parent oxide above 1 mol%, x(SiO₂) < 0.40, and 1700–1873 K; binary MgO–SiO₂ with only those oxides above 1 mol%, x(SiO₂) < 0.40, and 1873–1973 K; or CMAS+TiO₂ with those five oxides above 1 mol%, no other parent oxide above 1 mol%, at any temperature | On scored D066 v4, CMAS direct-activity RMSE is 0.860 dex across 35 rows inside versus 0.545 across 62 outside; matched-peer values are 0.533 across 35 versus 0.578 across 52. The binary is lower-confidence: 10 / 0.959 inside versus 62 / 0.295 outside, with matched-peer values 10 / 0.734 versus 62 / 0.851. Other packs use the unscored sentence without those figures. CMAS+TiO₂ is a coverage notice because there are no scored direct-activity rows for that family. |
| `k-al-over-sequestration` (`k-al-over-sequestration-unscored`) | At least half of analytical K₂O is held in solved K–Al associates: KAlO₂, KAlSiO₄, KAlSi₂O₆, KAlSi₃O₈, and active KCaAlSi₂O₇ | Reason text: “the one-particle mixing-entropy limit can over-sequester K in K-Al associates, biasing p(K) low; measured on one aluminous illite melt as about 1 dex or more (Hastie et al. 1981, NBSIR 81-2279 sec. 8.2, Beaver's Bend illite; https://doi.org/10.6028/NBS.IR.81-2279); not validated for basaltic or other compositions and not a calibrated correction.” It complements the broader Hastie KEMS bias notice (which reports the raw residual for any alkali-bearing melt) by naming the mechanism where K is mostly Al-bonded; it fires for most K-bearing basalts as well, where the magnitude is unvalidated. This is a speciation partition threshold, not a fitted correction. |
| `na2o-activity-bias` (`na2o-activity-bias-unscored`) | Positive Na₂O and either molar Na₂O/SiO₂ ≥ 1 or x(CaO+MgO) ≥ 0.30, with the latter measured on the complete parent-oxide mole basis | On D066 v5, held-out Mathieu (2009; PhD thesis, INPL Nancy, [docnum.univ-lorraine.fr](https://docnum.univ-lorraine.fr/public/INPL/2009_MATHIEU_R.pdf)) CMAS activity residual tiers at 1673 K: x(CaO+MgO) 0.30–<0.40, n=12, median +0.77 dex (range +0.37 to +1.20); x(CaO+MgO) ≥0.40 with Na₂O/SiO₂ <1, n=17, median +1.53 dex (range +0.81 to +2.67); Na₂O/SiO₂ ≥1, n=6, median +4.29 dex (range +4.03 to +4.46). The bins are disjoint; the Na/Si tier takes priority where the conditions overlap. The 0.30 threshold is the lowest observed basicity band with a consistently positive residual; below it the three Mathieu rows are mixed (−0.26 to +1.37 dex). Pak et al. (1989; DOI [10.2355/isijinternational.29.318](https://doi.org/10.2355/isijinternational.29.318)) report +2.76 and +1.74 dex at Na₂O/SiO₂ ratios 1.5 and 1, and +0.49 and +0.67 dex at Ca-bearing points with x(CaO) 0.32 and 0.42, while higher-silica Ca-free binary points are slightly negative. Independent corroboration: at Na₂O/SiO₂ = 1, D066 v5 is high against Kohsaka, Sato & Yokokawa's (1979) EMF-derived relative activity ratios by a mean +2.15 dex (median |r| 2.12 dex; n = 7, at 1455–1574 K), about 2.1 dex at that boundary ([J. Chem. Thermodyn. 11(6), 547–551](https://doi.org/10.1016/0021-9614(79)90093-4)). The Mathieu measurement method is described by Mathieu et al. (2008; DOI [10.1016/j.jnoncrysol.2008.07.004](https://doi.org/10.1016/j.jnoncrysol.2008.07.004)). The Mathieu and Pak evidence is at 1673 K only; temperature dependence is untested beyond the Kohsaka boundary rows. On D066 v5, the predicted a(Na₂O) and Na(g) pressures are high in these regions, and the cause remains unresolved. These numerical claims are pinned to its model ID and complete binding digest. Other identities, including excess-Gibbs candidates, use `na2o-activity-bias-unscored` under the same composition gate, stating that the evidence was measured on D066 v5 without inheriting its numerical claims. |
| `silicate-vapour-product-low-near-liquidus` (`silicate-vapour-product-low-near-liquidus-unscored`) | Normalize the candidate crystal's oxide-mole sub-basis to one. Require the sum of absolute differences from its stoichiometric fractions to be ≤0.02 (with 1e-12 comparison tolerance), the sub-basis to contain at least 98% of total parent moles, and every other parent to be below 1% of total parent moles. Temperature is within inclusive ±50 K of the measured melting point: diopside 1668 K, akermanite 1727 K, gehlenite 1823 K, anorthite 1826 K, wollastonite 1817 K. | For the scored D066 v5 identity, SI at the nominal melting points, using crystal data extended to those temperatures, is respectively −0.53, +0.11, −0.51, +0.044 and +0.0028. Negative values are low combined vapour-product residuals and positive values are high; the split remains unresolved. Diopside at 1668 K is an incongruent-melting onset and diagnostic, not a congruent coexistence. Crystal functions follow Berman (1988), Tables 2, 3a–3b and 5 (gehlenite disorder); melting anchors follow Robie & Hemingway (1995), and the diopside onset is also reported by Lange et al. (1991). The split between activities and liquid standards is unresolved. Other packs use `silicate-vapour-product-low-near-liquidus-unscored`. |
| `temperature-domain-extension` | An active association row is evaluated below its declared temperature domain | The model uses ΔrCp = 0 continuation; this is calculation authority, not validation, and no uncertainty band is available. |
| `pure-oxide-crystal-stable` | One in-basis oxide is present, and `exp((G_crystal − G_liquid)/RT) < 1` for the crystal and liquid thermochemistry served by `species_thermo` | The liquid-standard activity remains 1. The notice reports the stable crystal, calculated liquid-standard activity, and both served source IDs. |

The anorthite-row sensitivity gate fires on most Ca–Al–Si melts, like the
K–Al over-sequestration notice fires on most K-bearing basalts. The inclusive
0.2% gate is a permissive sampled onset, chosen so that no sampled melt with a
maximum parent log-activity shift ≥0.1 dex was missed. In the boundary-focused
216-condition grid (CaO 0.1–2 wt%, Al₂O₃ 0.1–3 wt%, with and without trace
alkali at 1700/2000/2400 K), 10 of 162 firings (6.2%) shifted by less than 0.1
dex; all 152 shifts ≥0.1 dex fired. These false alerts occurred at 0.1–0.2
wt% CaO and 0.1–1 wt% Al₂O₃. In the broader 80-condition alkali-bearing grid,
all 80 firings shifted by at least 0.1 dex. Across both grids, TP=232, FP=10, FN=0, TN=54;
rounding the trigger to 0.2% changed no firing. Firing means the row may
matter, not that it does, and 0.2% is not a physical crossover or an error
bound. A per-melt row-swap solve is not run: it would add a second speciation
solve, a cost a disclosure does not justify. Other pack identities receive
the unscored code.

Liquid gas-parent results expose `liquid_reference_status`, keyed by gas
channel, only for parent oxides present in the melt; reference flags follow the
same rule. Each status has a typed authority, inclusive `certified_T_K` endpoints, band and
structured `evidence_ref`. `liquid_reference_records()` returns the immutable
records and `liquid_reference_authority(species, T_K, composition=None)` resolves
one status. Inside K₂O's inclusive 1259–1765 K window the reference stays
certified; without a composition the returned status leaves the 25–40 wt% K₂O
evidence range unevaluated. Outside a
record's temperature window, status is `extrapolated`. A supplied composition
outside K₂O's 25–40 wt% evidence range keeps the certified temperature-window
authority and adds a notice: Plante (1979) residuals were about −0.13 dex at
25–40 wt% and about −0.38 dex at 12–20 wt%. The composition range describes
where the mixture model was checked; it does not exclude out-of-range results.
The same Plante mixture-model scope and residuals remain attached above 1765 K;
there they accompany the extrapolated compilation-bridge authority and band.
`evaluate_gas` accepts an optional `composition_wt_pct` mapping keyed by oxide
to resolve composition-scoped records; calls without it leave the scope
unresolved and retain the flag.
Nonzero or invalid keys outside the melt basis and registered trace set are
refused with the same typed error as `evaluate()`; registered traces above the
calibrated per-component or total fractions are evaluated and flagged when
their laws and the melt solve remain finite. Finite numeric zero-valued
unsupported keys are ignored. Supplying activities without a composition
mapping remains an activity-only path and does not run this validation.
SiO₂(l)'s certified range narrowed to the measured 1500–1800 K interval.
From 1200–1500 K and 1800–3000 K it is corroborated by calculation, with
respective ±0.05 and ±0.06 dex log₁₀-pressure bands and a notice; those process
temperatures still score. From 900–1200 K it remains extrapolated with a
±0.18 dex stress band, not a confidence interval. Below 900 K and above 3000 K
it remains extrapolated without a band. The pure-silica measurement is the
drop-calorimetry relative enthalpy of amorphous silica above its glass
transition reported by Richet, Bottinga, Deniélou, Petitet & Téqui (1982; DOI
10.1016/0016-7037(82)90383-0). Richet, Bottinga & Téqui (1984) measured a
81.37 J mol⁻¹ K⁻¹ partial-molar SiO₂ heat capacity in sodium-silicate liquids;
that value is not pure-liquid SiO₂ heat capacity.

CaO(l) is certified from 1323–2473 K; its record retains the evidence that two
independent calculations corroborate the fusion enthalpy, though no measured
fusion datum exists. It emits no notice inside that window and carries a
±0.07 dex pO₂ band there. Al₂O₃(l) has an extrapolated 1323–1801 K window
with a ±0.17 dex log₁₀-pressure model-envelope band; its low-temperature source
curves are extrapolated and do not validate that envelope. Above 1801 K and
below 2327 K, where the liquid is supercooled, authority is corroborated
calculation with a ±0.05 dex band: an independent CALPHAD liquid and continued measured
heat-capacity series stay within 2.6 kJ mol⁻¹, but nothing is measured
calorimetrically there. A window's band applies only inside that window;
extrapolated statuses outside every window carry no band.
Al₂O₃(l) is certified from its 2327 K
melting point through 2873 K, the end of Crochetet et al.'s measured liquid
heat-capacity range, with a ±0.036 dex log₁₀-pressure band. From 2873–3000 K,
the JANAF liquid fit and Crochetet heat-capacity continuation agree within
2.13 kJ mol⁻¹; this is calculated corroboration with the same band, not
measured coverage. Na₂O(l) has no certified interval because pure-liquid heat
capacity has not been measured. Its measured 1405.2 K melting point and
47.7 ± 2.5 kJ mol⁻¹ fusion enthalpy anchor the reference; calculated
continuations corroborate 1405.2–2473 K, so process rows in that interval
still score with a notice and ±0.21 dex stress band. The supercooled
1300–1405.2 K range remains extrapolated with the same stress band. These are
calculated continuations, not pure-liquid Cp measurements.
MgO(l) is extrapolated at every temperature. Its ±0.76 dex pO₂ band applies
only on 1323–2473 K and is JANAF Mg-009's printed fusion-enthalpy uncertainty,
±16.7 kJ/mol. With Tm = 3105 K, δG = δΔH(1−T/Tm) = 9.58 kJ/mol at 1323 K,
and Δlog₁₀ pO₂ = 2δG/(RT ln 10) for MgO(l) = Mg(g) + ½O₂. The same
uncertainty is 0.41 dex at 1800 K and 0.14 dex at 2473 K; the stored value is
the cold edge of the window. It is not a confidence interval. Assumed liquid
Cp and the unresolved melting-point dispute are outside it. DFT,
molecular-dynamics, binary-liquidus and CALPHAD fusion values are listed
conflicts and do not set the band. The extrapolation flag therefore shows the
band only within this window.

TiO₂(l) is extrapolated at every temperature; the JANAF O-044 and O-044-SC-CP
continuation flags both remain. Its extrapolated 2185–2473 K window carries
±0.11 dex log₁₀ pressure, the outward-rounded cross-assessment envelope from
NASA/Gurvich versus JANAF O-044 and a Barin-derived line. The NASA/Gurvich
residual is +4.28 to +4.44 kJ mol⁻¹ (+0.094 to +0.102 dex pO₂); the
Barin-derived line differs by +2.13 to −0.98 kJ mol⁻¹. For TiO₂,
Δlog₁₀ pO₂ = ΔG/(RT ln 10). This is not a measurement or a confidence
interval. JANAF O-044 estimates liquid Cp and fusion entropy, and the NASA
offset is one-sided. There is no band outside this window. These records
describe reference authority only and do not change calculated gas pressures.
Condensate G(T) interval flags remain in place even when the liquid reference
itself is certified.

For SiO₂(l), Connolly's (2016; DOI 10.1002/2016JE005059) metastable-liquid
function corroborates the 1200–1500 K interval below the glass transition.
Above 1800 K, Connolly's branches and Gurvich (1991), as transcribed in NASA
Glenn CEA (NASA/TP-2002-211556), corroborate the reference by calculation;
no pure-liquid measurement covers that range. K₂O(l) remains certified from
1259–1765 K on Plante (1979) measured K pressures. Above 1765 through 2473 K,
`liquid_reference_status["K"].authority` is `extrapolated`, with
`certified_T_K=(1765,2473)`, `band_value=0.33`, and
`band_unit="dex log10 pK"`. The compilation bridge from NASA Glenn/Gurvich and
LH84 carries the asymmetric `envelope_dex=-0.15/+0.33` log₁₀pK
source/construction spread. The symmetric ±0.33 dex band is its outward bound,
not a confidence interval or a validated accuracy bound, and it is reported by
the `liquid-reference-source-construction-envelope` `LiquidReferenceNotice`.
Plante's 25–40 wt% mixture-model scope and residuals (about −0.13 dex there and
−0.38 dex at 12–20 wt%) remain available above 1765 K; out-of-scope
compositions receive that notice alongside the bridge-band notice without
restricting the reference.
NASA Glenn's K₂O(L) card is in McBride, Zehe &
Gordon, *NASA Glenn Coefficients for Calculating Thermodynamic Properties of
Individual Species*, NASA/TP—2002-211556 (2002), Appendix D; it cites Gurvich,
Veyts, Medvedev et al., *Thermodynamic Properties of Individual Substances*,
3rd ed., Vol. IV, Book 1, p. 377 and Book 2, p. 406 (Moscow: Nauka, 1982).
These count as one assessment route. The independent liquid comparison is
Lamoreaux & Hildenbrand, “High-temperature vaporization behavior of oxides. I.
Alkali metal binary oxides,” *Journal of Physical and Chemical Reference
Data* 13(1), 151–173 (1984), Table 2, p. 154 ([DOI
10.1063/1.555706](https://doi.org/10.1063/1.555706)). Burcat & Ruscic's *Third
Millennium Ideal Gas and Condensed Phase Thermochemical Database for Combustion
with Updates from Active Thermochemical Tables* (ANL-05/20; TAE 960, 2005)
has a K₂O(g) entry but no K₂O(l) entry in the checked [ReSpecTh
mirror](https://respecth.elte.hu/burcat.php); it is source-inventory context,
not independent liquid evidence and is omitted from runtime evidence. This band and notice describe reference
authority only and do not change calculated pressures or activities. Outside
that high-temperature window, the previous authority rules apply. FeO(l) uses
Darken & Gurry (1946), as reported by Masson (1965), and
Hashimoto (1983) residue run 17c3-2 outside the window. Al₂O₃(l) follows
JANAF Al-100/Al-101 from the melting point, with drop-calorimetry liquid heat
capacity from Crochetet et al. (2026; DOI 10.1016/j.oceram.2026.101029) over
2327–2873 K; from 2873–3000 K the JANAF fit and continued Crochetet Cp agree
within 2.13 kJ mol⁻¹ by calculation. Below the melting point, Hallstedt's (1992; DOI
10.1111/j.1151-2916.1992.tb04216.x) CALPHAD liquid is an independent
calculation within 1.5 kJ mol⁻¹ of the reference. The liquid heat capacity of
Paradis, Ishikawa, Saita & Yoda (2004; DOI 10.1143/JJAP.43.1496) is an estimate
over 2120–2450 K that assumes a constant emissivity. Continued downward, it and
the Crochetet series stay within 2.6 kJ mol⁻¹ down to 1801 K. TiO₂(l) has no measured pure-liquid
data: JANAF O-044 assumes its fusion entropy (7.5 cal/mol/K, by analogy with
V₂O₄) and estimates its liquid heat capacity. Na₂O(l) has a measured fusion
anchor but no measured pure-liquid Cp interval; its JANAF function is
corroborated by the sodium-silicate partial-molar Cp of Richet, Bottinga & Téqui
(1984; DOI 10.1111/j.1151-2916.1984.tb19155.x) and the Gurvich (1982) liquid
function transcribed in NASA Glenn CEA (NASA/TP-2002-211556). Smith et al.
(2017; DOI 10.1016/j.jct.2017.04.003) reports the 47.7 ± 2.5 kJ mol⁻¹
fusion enthalpy. These liquid Cp continuations are calculations, not
pure-liquid measurements. CaO(l)'s two independent molecular-dynamics
calculations (2020, 2024) reproduce fusion enthalpy within 2.6 kJ/mol; neither
is measured fusion evidence. MgO(l)'s assumed fusion entropy and calculated
fusion values scatter by about 10–19 kJ/mol.

The silicate composition distance is evaluated only after renormalizing the
candidate crystal's oxide sub-basis. The temperature window is inclusive.
Notices do not establish a liquidus or identify the first stable crystal.

## Below the 1700 K association floor: heat-capacity continuation tested, not built

`temperature-domain-extension` marks association rows evaluated below their
1700 K run limit (the lower bound of `T_domain_K`; not a source-demonstrated range) with a zero reaction heat capacity (ΔrCp = 0), so
log10 K keeps its A + B/T form. A source-derived alternative was tested:
log10 K = A + B/T + C[ln(T/T0) + T0/T − 1] with C = ΔrCp/(R ln 10) and
T0 = 1800 K. The bracket and its first derivative vanish at T0, so log K and
its slope are unchanged there. Nonzero C values combined measured
formula-liquid heat capacities with the existing parent heat-capacity
references: anorthite, akermanite and ilmenite, plus fayalite from the
slope of the liquid enthalpies of Stebbins & Carmichael (1984; 11 points,
1520–1705 K). Fayalite gives 270 ± 16 J/(mol K), so its association has
ΔrCp = +50 ± 16 J/(mol K). These uncertainties are one standard error from
the enthalpy-slope fit; parent heat-capacity uncertainty is not included. Rows without a measured formula-liquid heat
capacity keep C = 0. Scored against the same measured rows as D066 v4, the
continuation moved the median FeO-activity and redox errors below 1700 K by
less than 0.004 dex. With fayalite included, the FeO error was slightly
worse. The continuation is therefore not used, and the 1700 K floor and the
ΔrCp = 0 notice stay.
