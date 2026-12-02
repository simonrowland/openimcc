# FeO(l) liquid re-anchor

**Decision: promote the D&G/Masson FeO(l) standard to the default.** Criterion 2 (primary measurements) selects Darken & Gurry's iron-saturated equilibria, reduced via Masson, over JANAF Fe-019's 1965 construction. Fe-019 assigns wüstite fusion to oxygen release at 1 bar. The existing correction, ΔG° = 27778.965828 − 10.961554232 T J/mol, is adopted without refitting; residuals are reported and never gate the source choice. The source has no formal pointwise uncertainty for the equilibrium gas ratio or oxide analysis, and the Distin composition extrapolation is method-dependent. The held-out scorecard is mixed: Aithala gets worse. The published unversioned v1 melt and redox candidate packs remain loadable. Their FeO re-anchor rows match the promoted standard; the melt candidate retains the earlier MgAl2O4 row. The candidate condensate matches FeO Gibbs values only and remains an older full-table snapshot.

## Declaring the FeO(l) standard for cross-engine comparison

The canonical reference is stoichiometric FeO(l) from JANAF Fe-019. Call
`feo_liquid_standard(profile=None)` to get the profile's `standard_id`, source
citations, the existing `certified_T_K` window, and its
`condensate_table_digest`. A scorer should compare that digest with the
`condensate_table_digest` on the result before using the offset. Call
`feo_liquid_standard_offset(T_K, profile=None)` for the live profile-minus-Fe-019
offset in J/mol; its `authority` is `"anchored"` on the inclusive 1649.15–1766.15 K
window and `"extrapolated"` outside it. The offset remains defined wherever
both shipped row functions are defined, but outside that window the D&G/Masson
anchor is extrapolated, consistent with the FeO(l) authority record.

For equal chemical potential,
\(\mu = G_A^\circ + RT\ln a_A = G_B^\circ + RT\ln a_B\), where A is the
profile standard and B is JANAF Fe-019. Rearranging gives
\(\ln a_B = \ln a_A + (G_A^\circ-G_B^\circ)/(RT)\), so the scorer uses
\(\log_{10}a(FeO)_{canonical}=\log_{10}a(FeO)_{openimcc}+
\text{offset}/(RT\ln 10)\). At 1649.15 K the live shipped-row offset is
+9.7017 kJ/mol, giving a +0.3073 dex activity correction; this verifies the
positive sign. The rounded D&G anchor target is +9.6546 kJ/mol there, and the
47 J/mol difference is the documented candidate-fit residual.

The offset subtracts the same runtime apparent \(G^\circ=H_{app}-TS\) for
stoichiometric FeO(l) on both tables. It uses the selected row through
`species_thermo`, rather than a pasted anchor table. Results carry `profile`
and `condensate_table_digest`; the digest identifies the exact condensate
table behind the standard and offset.

## Opt-in Fe-complex Hess candidate

`src/openimcc/data/packs/imcc-sf04-d066-feo-hess-candidate.json` is an opt-in refit loaded with `load_datapack(path=...)`. D066 v4 is the default; D066 v5 remains loadable by version or path. The pack changes only the Fe₂SiO₄ and FeTiO₃ association A values to −9.744444812 and −2.165573644; their B values and every other association row are unchanged. The FeTiO₃ change is ΔA = −2.165573644482091 − (−1.0825616596895684) = −1.0830119847925226. FeAl₂O₄ remains unchanged. The fit used Hess targets, not activity, redox, or vapour data.

### Hess results and limits

With the D066 v5 Fe₂SiO₄ associate, the liquid is 37–40 kJ per mole of fayalite formula too stable against the crystal-plus-fusion targets. Rebuilding those targets with the fayalite crystal heat-capacity polynomial printed by Robie & Hemingway (USGS Bulletin 2131, p. 60) uses 204.0 and 210.1 J mol⁻¹ K⁻¹ at 1300 and 1400 K; the earlier calculation had inherited 191 J mol⁻¹ K⁻¹. The rebuilt targets are −27.026, −25.524, and −24.553 kJ mol⁻¹ at 1600, 1800, and 2000 K.

The Fe₂SiO₄ A value reaches the fit's lower bound. This is the no-association limit, K → 0: at fayalite composition the liquid is ideal FeO–SiO₂ mixing. This is not a determined thermochemical correction; the Hess nodes identify neither a finite association constant nor its temperature slope. Target minus ideal-mixing ceiling is −1.623, +3.054, and +7.201 kJ mol⁻¹ formula at 1600, 1800, and 2000 K. The latter two values are the implied excess Gibbs energies, +3.054 and +7.201 kJ mol⁻¹ formula, which are not included; no association constant can reach those targets. The fitted B remains the v5 coefficient, and the old SiO₂ re-reference residual does not describe this new A.

Held-out fayalite crystal saturation indices at 1300 and 1400 K move from about −1.3 under v5 to +0.84 and +0.46 with this candidate, extrapolating to zero near 1520 K. Under v5, the fayalite-composition liquid is predicted stable about 200 K below fayalite's 1490 K melting point. Both checks are below the 1700 K association floor. The separate FeTiO₃ ilmenite fit leaves +0.5 and +3.8 kJ mol⁻¹ at 1800 and 2000 K.

### Held-out comparisons

For 14 olivine-saturated melts equilibrated with NiFe alloys at 1395–1562 K, Snyder & Carmichael's a(FeO) is referenced to crystalline Fe₀.₉₄₇O. Converting to the stoichiometric liquid standard uses supercooled wüstite fusion and Masson's N₀ = 0.888. The mean log₁₀ a(FeO) residual (model minus measurement) is −0.88 dex for the default and −0.46 dex for E′. Ferric treatment changes the mean by only a few hundredths of a dex. Most of the miss is from melt Fe association; the FeO(l) reference is extrapolated below its 1649 K anchor and has no accuracy band there ([Snyder & Carmichael (1992)](https://doi.org/10.1016/0016-7037(92)90135-6)).

For the 12 FetO–SiO₂ rows at 1673 K, the median |r| falls from 0.129 dex with the default to 0.037 dex with E′. All rows are at 1673.15 K, 27 K below the 1700 K association floor, so this comparison is not fully in-domain. The FetO–SiO₂ ferric/ferrous mean residual nearly vanishes (−0.553 to −0.053 dex), but the pooled ferric/ferrous ratios across the paper's systems remain underpredicted (E′ mean −0.323 dex). The scored source is Ban-ya, Chiba & Hikosaka (1980), *Tetsu-to-Hagane* 66(10), 1484–1493 ([paper](https://www.jstage.jst.go.jp/article/tetsutohagane1955/66/10/66_10_1484/_article); [12-row FetO–SiO₂ transcription](../feo-liquid-banya80-fetO-sio2.csv)).

E′ also scores worse than the default against Aithala et al.'s (2026) measured XANES Fe³⁺/Fe²⁺ ratios and against the Sossi et al. (2020) Eq. 4 regression grid and inferred mantle anchor (a regression, not raw run residuals), so E′ remains opt-in ([Aithala et al.](https://doi.org/10.7185/geochemlet.2617); [Sossi et al.](https://doi.org/10.1126/sciadv.abd1387)).

### Held-out activity and remaining checks

The full-composition Distin–Whiteway held-out comparison retains Fe₂O₃ and adds 1 mol of excess Fe metal to each final slag inventory. The closed redox solve reaches Fe-metal saturation, and its FeO activity is compared with the reported, non-stoichiometric-standard activity using log₁₀(model/observed); the measured activity does not set fO₂. Across all 24 rows, the median absolute residual falls from 0.149 dex under v5 to 0.018 dex with this candidate, and the mean signed residual changes from −0.153 to −0.009 dex. The O'Neill CMAS FeO activity bias is smaller but remains; those measurements are below the 1700 K association floor. The candidate's ferric-fraction held-out scores are listed below and alongside the earlier FeO re-anchor comparison.

The candidate still has no Greig two-liquid gap. Taniguchi's CAS-FeO activities improve but still fail. Basaltic-melt calculations at 1700–2000 K raise log₁₀ p(Fe(g)) by about 0.2–0.4 dex while leaving pO₂ unchanged. There is no separate Fe–Mg–Si silica-activity check.

A separate simulator battery on a closely related candidate, with these same Fe₂SiO₄ and FeTiO₃ refits and a changed FeAl₂O₄ row, found a worse measured ferric tier: RMS error rose from 0.114 to 0.188. Aithala XANES residuals moved another +0.12 to +0.15 dex and Sossi by +0.05; Volovetskii granite redox improved. On that related candidate, Costa Fe(g) median residual moved from −0.41 to −0.36 dex while RMS worsened from 1.16 to 1.20; Shornikov's 2000 K Fe residual worsened from 1.88 to 2.09 dex. Hashimoto evaporation-residue RMS worsened from 8.0 to 8.9 wt%. These are simulator-battery results for the related candidate, not direct results for the candidate documented here; the redox and residue directions are expected to carry over. The table below reports this candidate's direct ferric-fraction scores.

## Source transcriptions and uncertainty

[Darken & Gurry Table I transcription](../feo-liquid-dg-table-i.csv) records all 76 liquid-oxide measurements, the printed starting material and equilibration time, the imposed gas condition, the reported ratio r = (Fe²⁺ + Fe³⁺)/Fe²⁺, and the derived O/Fe value. Gas conditions are recorded as the source states them; for mixed CO₂/H₂ runs these are initial mixture ratios, not measured equilibrium gas ratios. Cells that the text extraction misread (times printed as fractions, and several oxygen-group temperatures and times) were re-read from the journal page image of p. 800 and are flagged in the CSV; none of them feeds the Gibbs-energy anchor.

[Darken & Gurry Tables IIIA, IIIB, and VI transcription](../feo-liquid-dg-anchor-data.csv) preserves the iron-saturated compositions, CO₂/CO ratios, and printed FeO activity coordinates used for the re-anchor.

Darken & Gurry report no pointwise uncertainty for r or O/Fe. Their methods describe the steam delivery calibration as agreeing within 1%; this is not a stated per-run uncertainty on the equilibrium gas ratio or oxide analysis. They say the low-oxygen results are more precise and the most oxidized results are less precise because gas impurity and quench oxidation become more important.

[Distin et al. Table I transcription](../feo-liquid-distin-activities.csv) contains all 24 FeO–SiO₂ activity measurements, final and initial SiO₂, FeO and Fe₂O₃ analyses, metal oxygen, equilibration time, reported activity, and the derived stoichiometric-standard activity. Distin et al. give no pointwise uncertainty for the activities or metal oxygen values. They report weighing tolerances of ±0.015 g for slag and ±0.09 g for iron; those tolerances are not a complete activity uncertainty.

The source papers are [Darken & Gurry (1946)](https://doi.org/10.1021/ja01209a030), [Masson (1965)](https://doi.org/10.1098/rspa.1965.0176), and [Distin, Whiteway & Masson (1971)](https://doi.org/10.1179/cmq.1971.10.2.73).

## Standard-state reduction

Darken & Gurry report the liquid oxide composition as

$$
r = (Fe^{2+} + Fe^{3+})/Fe^{2+}.
$$

With Fe²⁺ and Fe³⁺ as the only iron valences,

$$
O/Fe = 1/r + 1.5(r-1)/r = 1.5 - 0.5/r.
$$

The Temkin iron-sublattice count used by Masson is

$$
N_{Fe^{2+}} = 3 - 2(O/Fe).
$$

At the Darken & Gurry Table VI reference composition O/Fe = 1.07, this gives N_Fe²⁺⁰ = 0.86. Masson’s stoichiometric-standard transformation is

$$
a_{FeO}(stoich) = N_{Fe^{2+}}^0 \cdot a_{FeO}(nonstoich).
$$

Table VI prints −log₁₀ a_FeO; the sign is reversed to recover log₁₀ a_FeO(nonstoich), then log₁₀(0.86) is added. Distin’s pure-oxide, iron-saturated N_Fe²⁺⁰ is not tabulated. I estimate it for each temperature by calculating N_Fe²⁺ = n_FeO/(n_FeO + 2n_Fe₂O₃) from the first three low-silica analyses and linearly extrapolating against final SiO₂ wt% to zero. The inferred factors are 0.978696 at 1785 °C, 0.986138 at 1880 °C, and 0.996788 at 1960 °C. The first-three-analysis N values span 0.978478–0.981258, 0.986940–0.993659, and 0.993568–0.997943 respectively. Those ranges describe method sensitivity in the selected points; they are not confidence intervals.

Distin’s activities are multiplied by the inferred temperature-specific factor in the CSV. This reproduces Masson’s transformation but makes the extrapolation explicit. Gibbs–Duhem is not needed for this conversion: D&G’s own Table VI already integrates the gas-equilibrium data to activities relative to O/Fe = 1.07.

## D&G Fe-saturation anchor and coherent row transformation

The candidate anchors the standard FeO Gibbs energy to D&G’s iron-saturated boundary:

| T (K) | Table IIIA/B pCO₂/pCO | interpolated r | O/Fe | log₁₀ a(nonstoich) | log₁₀ a(stoich) | target ΔG° (kJ/mol) | default ΔG° | correction |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1649.15 | 0.268 | 1.085500 | 1.039383 | +0.021911 | −0.043590 | −156.5506 | −166.2052 | +9.6546 |
| 1709.15 | 0.233 | 1.060789 | 1.028653 | +0.027633 | −0.037869 | −154.2487 | −163.3895 | +9.1408 |
| 1766.15 | 0.199 | 1.055941 | 1.026489 | +0.026387 | −0.039115 | −152.3560 | −160.7255 | +8.3696 |

For CO + ½O₂ = CO₂, log₁₀ fO₂ = 2(log₁₀(pCO₂/pCO) − log₁₀K), using NIST-JANAF CO, CO₂ and O₂ functions. For Fe + ½O₂ = FeO(l),

$$
\Delta G^\circ = RT \ln(10) \left(\tfrac{1}{2}\log_{10} fO_2 - \log_{10} a_{FeO}(stoich)\right).
$$

The saturated compositions are interpolated from D&G Table IIIA, with the 1376 °C point extrapolated from the two nearest smooth values; the anomalous 1392 °C pair remains in the raw source record but is excluded from that interpolation. Table VI is interpolated in composition and in temperature, with the 1376 °C activity a small extrapolation below its first 1400 °C block. The resulting three-point correction is fit as

$$
\delta G_{FeO}(T) = 27{,}778.965828 - 10.961554232\,T\quad J\ mol^{-1}.
$$

The candidate-minus-target residuals at the three anchors are +0.047, −0.097, and +0.050 kJ/mol. This is a fit residual, not an uncertainty estimate. JANAF gas data are from the [NIST CO](https://janaf.nist.gov/tables/C-093.html), [CO₂](https://janaf.nist.gov/tables/C-095.html), and [O₂](https://janaf.nist.gov/tables/O-029.html) tables.

The correction is anchored from 1649 to 1766 K and is linearly extrapolated above 1766 K across most of the candidate melt-pack domain, which extends to 3000 K.

The same δG_FeO is propagated through every FeO-dependent standard state. In the redox rows, FeO(l) shifts by +δG; the FeO1.5 oxidation reaction shifts by −δG because FeO is its reactant while the FeO1.5 product standard remains unchanged. The gas FeO condensate row receives the same parent-standard shift. For each melt association with ν_FeO FeO parents, keeping the complex standard chemical potential fixed requires

$$
\Delta\log_{10}K = \nu_{FeO}\,\delta G_{FeO}/(RT\ln 10).
$$

That produces ΔA = −0.572561660·ν_FeO and ΔB = 1450.995948·ν_FeO K for log₁₀K = A + B/T. For the historical D066 v2 baseline, all three Fe-bearing melt associations were transformed:

| Complex | νFeO | D066 v2 A | Candidate A | D066 v2 B (K) | Candidate B (K) |
|---|---:|---:|---:|---:|---:|
| FeTiO₃ | 1 | −0.510000 | −1.082562 | 3569.000 | 5019.996 |
| Fe₂SiO₄ | 2 | −0.630000 | −1.775123 | 3103.000 | 6004.992 |
| FeAl₂O₄ | 1 | −1.760000 | −2.332562 | 5692.000 | 7142.996 |

The historical D066 v2 pack combined the measured Shornikov fusion enthalpy for MgAl₂O₄ row 3 with the FeO-parent transformation shown above. FeAl₂O₄ row 21 retains FC87 R21's own estimated melting entropy and liquid Cp; those estimates do not define a quantitative transfer from MgAl₂O₄'s measured fusion enthalpy. The published v1 FeO candidate melt pack remains frozen with its earlier MgAl₂O₄ row.

The earlier melt and redox FeO-liquid packs are marked `historical` in
`src/openimcc/data/packs/MANIFEST.json`; their `superseded_by` fields identify
the current candidate records. The gas condensate file remains an associated
historical snapshot and is outside the pack manifest.

For historical reproduction, select the redox and melt JSON paths together in `evaluate_redox(..., redox_pack_path=..., melt_pack_path=...)`; pass the historical candidate condensate file to the gas loader when reproducing its gas results. The current defaults are `imcc-sf04-d066-v4.json` and `openimcc-redox-v6.json`. The released historical model is D066 v1 paired with the condensate table shipped at f55617a. The retained gas-only `condensate-feo-janaf-legacy.csv` file uses the other rows from the 249fde5 condensate table and substitutes only the JANAF Fe-019 FeO(l) row; it restores gas only, not melt associations or redox. It remains useful for explicit Fe-019 gas comparisons and the source-pinned element-status regression. Pairing that file with the current defaults mixes standard states and does not recreate a historical model. The historical candidate condensate matches the FeO Gibbs row in that snapshot only; Ag2O(l), As2O3(l), MnO(l), and Sb2O3(l) still differ from the current condensate table.

## Held-out comparison for the FeO re-anchor

[Residuals for each scored row](../feo-liquid-heldout-residuals.csv) use prediction minus observation for ferric Fe / total dissolved Fe. MAE and RMSE are absolute fraction units, unweighted because the source uncertainty models are incomplete or not comparable. Candidate construction used D&G and the standard-state conversion above, not these validation data. The default Kress–Carmichael calibration has seen related calibration data, so that set is a useful held-out check for the re-anchor but is not independent of the default. The table below preserves that earlier FeO parent-standard comparison.

The held-out sources are [Kress & Carmichael (1991)](https://doi.org/10.1007/BF00307328), [Matzen et al. (2022)](https://doi.org/10.2138/am-2021-7682), [Aithala et al. (2026)](https://doi.org/10.7185/geochemlet.2617), and [Sossi et al. (2020)](https://doi.org/10.1126/sciadv.abd1387).

| Held-out set | n | Default MAE | Default RMSE | Candidate MAE | Candidate RMSE | Interpretation |
|---|---:|---:|---:|---:|---:|---|
| Kress–Carmichael | 32 | 0.07446 | 0.08478 | 0.05229 | 0.06183 | Improved; 32 additional runs below 1700 K were outside the melt-pack domain. |
| Matzen, conventional Mössbauer assignment | 11 | 0.09230 | 0.09899 | 0.07963 | 0.08770 | Improved; each reported result has ±0.03 uncertainty. |
| Matzen, Berry et al. (2018) assignment | 11 | 0.02387 | 0.02819 | 0.01278 | 0.01570 | Improved; each reported result has ±0.03 uncertainty. |
| Aithala | 8 | 0.04237 | 0.05201 | 0.07258 | 0.07868 | Worse; converted source standard deviations are about 0.015–0.031. |
| Sossi Eq. 4 regression grid | 4 | 0.01616 | 0.02150 | 0.00272 | 0.00372 | Improved against the reported fitted line, not raw run residuals. |

Kress entries use the source’s Table 1 iron analyses, converting Fe₂O₃/(FeO+Fe₂O₃) to ferric-iron fraction; unsupported minor oxides are omitted. The 32 retained points are at or above the 1700 K melt model floor. Matzen uses the reported Syn-MB1 as-weighed composition, with iron entered as FeO; unsupported trace oxides and measured alkali uptake are omitted. The conventional and Berry et al. (2018) Mössbauer assignments are scored separately; the run below 1700 K and two records without ferric ratios are excluded. Aithala uses the WDS compositions and Fe³⁺/Fe²⁺ data in its main and supplementary tables, omits unsupported P₂O₅, and excludes the below-liquidus / below-domain runs.

For Sossi et al. (2020), the locally available paper reports log₁₀(Fe³⁺/Fe²⁺) = (0.252 ± 0.015)ΔIW − 1.530 ± 0.053 at 2173 K, but the supplementary per-run table is not present in the corpus. The four residual rows evaluate that published regression at ΔIW −1.5, 0, +3, and +6.4; they are derived curve values, not four measured runs, and have no pointwise σ. The paper’s separate mantle-derived anchor Fe³⁺/ΣFe = 0.037 ± 0.005 at ΔIW +0.5 gives default residual −0.00510 and candidate residual −0.00011. The fO₂ conversion uses log₁₀ fO₂(IW) = −6.47 at 2173 K as reported in the [comparison literature](https://doi.org/10.3847/psj/ac67a9). Sossi’s two most reducing levitation glasses also lost 7% and 9% of their initial iron, a further limit on comparing those points to this closed-composition melt model.

### D066 v5 versus the Hess candidate

The next table uses the default redox pack and the explicitly selected D066 v5 melt pack as its baseline, then substitutes the opt-in Hess-refit melt pack. All predictions use the public loaders and `evaluate_redox`; the ferric-fraction data were not used to fit the candidate.

| Held-out set | n | v5 MAE | v5 RMSE | Hess candidate MAE | Hess candidate RMSE | Result |
|---|---:|---:|---:|---:|---:|---|
| Kress–Carmichael | 32 | 0.05159 | 0.06238 | 0.04283 | 0.04804 | Improved; 32 additional runs below 1700 K remain outside the melt-pack domain. |
| Matzen, conventional Mössbauer assignment | 11 | 0.08000 | 0.08784 | 0.03045 | 0.04389 | Improved; each reported result has ±0.03 uncertainty. |
| Matzen, Berry et al. (2018) assignment | 11 | 0.01269 | 0.01570 | 0.08210 | 0.09264 | Worse; each reported result has ±0.03 uncertainty. |
| Aithala | 8 | 0.07071 | 0.07632 | 0.13755 | 0.14092 | Worse; converted source standard deviations are about 0.015–0.031. |
| Sossi Eq. 4 regression grid | 4 | 0.00690 | 0.01004 | 0.01548 | 0.01988 | Worse against the reported fitted line, not raw run residuals. |
| Sossi mantle-derived anchor | 1 | 0.00290 | 0.00290 | 0.00781 | 0.00781 | Worse; target is 0.037 ± 0.005. |

Row predictions and residuals are in the added `pred_v5_default`, `residual_v5_default`, `pred_fe_hess`, and `residual_fe_hess` columns of the linked CSV; its earlier `pred_default` and `pred_candidate` columns retain the FeO re-anchor comparison above. The candidate improves the Kress set and conventional Matzen assignment, and worsens the Berry assignment, Aithala, and both Sossi checks. The four Sossi Eq. 4 values are derived regression points rather than individual measurements; the separate mantle anchor is one inferred value.

The earlier re-anchor comparison uses redox and melt candidate packs together. The Hess-candidate table uses the default redox pack and changes only the melt pack; the gas file does not enter ferric-fraction scoring. Tests cover omitted/None equivalence, re-anchor candidate selection and digest reporting, missing and mismatched packs, pinned default redox outputs, and the new Hess pack's row, notice, and Distin checks.

## Why JANAF Fe-019 is offset

The 4th edition's Wüstite table (Fe-001, printed p. 1219) and FeO(l) table (Fe-019, printed pp. 1237–1238) are both marked current June 1965. The FeO(l) notes assign Wüstite's fusion enthalpy and entropy to

$$
\mathrm{Fe}_{0.947}\mathrm O(\mathrm{cr})=0.947\,\mathrm{FeO}(l)+0.0265\,\mathrm O_2(g),
$$

with oxygen at its 1-bar standard fugacity. The 3rd edition repeats this construction, says the liquid Wüstite composition was not identified, and carries Coughlin et al.'s $C_p(l)=16.3\ \mathrm{cal\,mol^{-1}K^{-1}}$ to 4000 K. See the [JANAF Fe-001](https://janaf.nist.gov/tables/Fe-001.html), [Fe-019](https://janaf.nist.gov/tables/Fe-019.html), [Fe-007](https://janaf.nist.gov/tables/Fe-007.html), and [O-029](https://janaf.nist.gov/tables/O-029.html) tables; the 4th-edition page images are in the [iron volume](https://janaf.nist.gov/pdf/JANAF-FourthEd-1998-Iron.pdf). The 3rd-edition locator is Chase et al., *JANAF Thermochemical Tables*, 3rd ed., *J. Phys. Chem. Ref. Data* 14, Suppl. 1 (1985), FeO(l) entry (“Enthalpy of Formation,” “Heat Capacity and Entropy,” and “Fusion Data”; [NIST edition record](https://janaf.nist.gov/janbanr.html)).

**Premise.** Fe-001 gives $\Delta_fG_W(1650)=-157.393\ \mathrm{kJ\,mol^{-1}}$ by interpolation between 1600 and 1700 K. At Fe saturation, with unit solid Wüstite activity, its formation reaction gives

$$
\log_{10} f_{O_2}=\frac{2\Delta_fG_W}{RT\ln 10}=-9.965,
$$

or about $1.08\times10^{-10}$ bar. The 1-bar oxygen standard used in JANAF's construction therefore has a different oxygen chemical potential from the Fe-saturated melt.

**Algebra.** Assume Wüstite melts near-congruently at $O/Fe=1/0.947=1.05597$. The Temkin/Masson site count is $N_{Fe^{2+}}=3-2(O/Fe)=0.88807$. Taking unit nonstoichiometric activity at that liquid composition gives $a_{FeO}^{stoich}=N_{Fe^{2+}}a_{FeO}^{nonstoich}$. The oxygen and composition corrections at 1650 K are

$$
\delta G_{O_2}=-\frac{0.053}{0.947}\Delta_fG_W=+8.809\ \mathrm{kJ\,mol^{-1}},\qquad
\delta G_N=-RT\ln N_{Fe^{2+}}=+1.629\ \mathrm{kJ\,mol^{-1}}.
$$

Thus $\delta G_{corr-J}(1650)=+10.437\ \mathrm{kJ\,mol^{-1}}$. Wüstite's fusion entropy is 4.539 cal mol$^{-1}$ K$^{-1}$ (18.991 J mol$^{-1}$ K$^{-1}$). Combining it with JANAF's formation entropies gives an oxygen-term slope of −2.473 J mol$^{-1}$ K$^{-1}$; the fusion-entropy assignment adds +1.062 J mol$^{-1}$ K$^{-1}$ relative to the solid-Wüstite slope alone. The fixed $N_{Fe^{2+}}$ term adds +0.987 J mol$^{-1}$ K$^{-1}$. The corrected shift is

$$
\boxed{\delta G_{corr-J}(T)=12{,}889.834-1.486432T\quad\mathrm{J\,mol^{-1}}.}
$$

**Unit check.** $RT\ln f_{O_2}$ is energy per mole O$_2$; multiplication by 0.0265/0.947 gives energy per mole FeO. $N_{Fe^{2+}}$ is dimensionless, so $RT\ln N_{Fe^{2+}}$ is also energy per mole FeO.

**Sanity check.** At the Fe-saturation fugacity, oxygen release contributes +8.34 kJ per mole Fe$_{0.947}$O, or +8.81 kJ per mole FeO. Adding the composition term gives +10.44 kJ/mol, close to the D&G/Masson candidate's +9.69 kJ/mol at 1650 K (see [the re-anchor derivation](#standard-state-reduction), based on [Darken and Gurry](https://doi.org/10.1021/ja01209a030) and [Masson](https://doi.org/10.1098/rspa.1965.0176)).

| T (K) | JANAF Fe-019 (kJ/mol) | Corrected (kJ/mol) | D&G/Masson candidate (kJ/mol) | Corrected − candidate (kJ/mol) |
|---:|---:|---:|---:|---:|
| 1650 | −166.202* | −155.764 | −156.509 | +0.745 |
| 1700 | −163.826 | −153.463 | −154.682 | +1.219 |
| 1800 | −159.160 | −148.946 | −151.112 | +2.166 |
| 1900 | −153.831 | −143.765 | −146.879 | +3.114 |
| 2000 | −148.452 | −138.535 | −142.596 | +4.061 |
| 2200 | −137.741 | −128.121 | −134.077 | +5.956 |

*The 1650 K Fe-019 transition row is nonnumeric; its value is inferred from Fe-001 using JANAF's 1-bar construction.* The component split is:

| T (K) | O$_2$ term before fusion-entropy slope (kJ/mol) | Fusion-entropy increment (kJ/mol) | $-RT\ln N_{Fe^{2+}}$ (kJ/mol) | Net corrected − JANAF (kJ/mol) |
|---:|---:|---:|---:|---:|
| 1650 | +8.809 | 0.000 | +1.629 | +10.437 |
| 1700 | +8.632 | +0.053 | +1.678 | +10.363 |
| 1800 | +8.278 | +0.159 | +1.777 | +10.214 |
| 1900 | +7.925 | +0.266 | +1.875 | +10.066 |
| 2000 | +7.571 | +0.372 | +1.974 | +9.917 |
| 2200 | +6.864 | +0.585 | +2.171 | +9.620 |

JANAF's constant liquid $C_p=68.199\ \mathrm{J\,mol^{-1}K^{-1}}$ contributes common curvature relative to the 1650 K tangent of 0, −0.051, −0.452, −1.231, −2.369, and −5.654 kJ/mol at these temperatures. The correction keeps this heat capacity, so the curvature cancels from corrected-versus-JANAF and corrected-versus-candidate differences. The corrected shift's slope, −1.486 J mol$^{-1}$ K$^{-1}$, differs from the D&G/Masson fit's −10.962 J mol$^{-1}$ K$^{-1}$. That remaining slope gap is consistent with the candidate's temperature-varying Fe-saturated composition and activity versus this fixed-composition Wüstite approximation; JANAF's fusion inputs do not separate those effects further.
