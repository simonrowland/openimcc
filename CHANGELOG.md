# Changelog

## Unreleased

### Changed default values

These corrections change results without any change to your input. Recalculate
stored values that depend on them. The figures compare the packaged defaults
of 14 October 2026 with today's.

**Main oxides, changed between mid-October and mid-November.** Activity today
divided by activity then, as the range over four melts (lunar mare, highland,
iron-free basaltic, and one with 50 wt% Al2O3 and 25 wt% MgO):

| Oxide | 1573 K | 1873 K | 2300 K |
| --- | --- | --- | --- |
| SiO2 | 1.01–3.50 | 1.02–1.83 | 1.00–1.08 |
| TiO2 | 0.78–0.91 | 0.89–0.93 | 0.98–1.00 |
| Al2O3 | 0.46–0.68 | 0.64–0.79 | 0.90–0.96 |
| FeO | 0.55–0.60 | 0.74–0.76 | 0.93–0.94 |
| MgO | 0.24–0.93 | 0.45–0.94 | 0.89–0.99 |
| CaO | 1.11–2.06 | 1.00–1.41 | 0.99–1.05 |
| Na2O | 0.95–1.68 | 0.81–1.23 | 0.89–0.96 |
| K2O | 0.98–1.64 | 0.87–1.27 | 0.95–1.02 |

- The largest shifts come from corrected liquid MgAl2O4 thermochemistry, which
  binds MgO and Al2O3 more strongly. They occur in the melt rich in both.
- FeO activities also refer to a new liquid, anchored to measured
  iron-saturated FeO equilibria (Darken and Gurry, reduced by Masson's method)
  instead of the JANAF table. Do not compare them directly with older values.
  Fe and FeO pressures rose, by 7 to 43% in three test melts at 1573–2300 K.

**Trace oxides, changed in December.**

- Gallium and indium activities in silicate melts are several thousand times
  higher at 0.02 wt% oxide. See the first entry below.
- In iron-free melts, Cr2O3 activity is 33 times lower at 0.05 wt% Cr2O3,
  5.5 times at 0.3 wt% and 2.7 times at 0.6 wt% (1873 K). The fallback rule now
  uses the CrO1.5 basis of its source. Melts with iron are unchanged.

**Pure liquids, changed in October and November.** At equal oxide activity and
2300 K, As4O6 pressure is 2.6 times higher, Sb4O6 2.1 times and Ag 1.2 times. MnO
pressure is 14% lower at 1300 K and within 3% from 1873 K. Over crystalline
SiO2, SiO pressure is 1.2 to 1.4 times higher at 1000–1873 K.

No gas species present in both tables changed its Gibbs energy by more than the
equivalent of 5% in pressure.

**Oxygen balance.** If you pass activities without a `parent_oxides` list,
`evaluate_gas_oxygen_balance()` now counts the oxygen in the gases of every
recognised oxide, for example Cr2O3. The oxygen fugacity moved by about 0.2% in
two melts with Cr2O3 activity 0.01.

### Recent changes

- Correct the gallium and indium concentration basis in silicate melts.
  Their oxide activities now vary linearly with oxide mole fraction.
  At 695 ppm Ga in anorthite–diopside melt this raises Ga pressure about
  29-fold and Ga2O pressure about 840-fold. Results outside the content
  intervals chosen for this rule now carry an extrapolation warning.

- Honour replacement digest functions and manifest encoders during pack
  validation. Decode the default redox pack only once on first load.

- Explain when chromium activity changes with the first trace of iron and how
  the choice of activity law affects predicted vapour pressures.

- Report positive trace channels excluded by an explicit parent list in
  `omitted_channels`, even for a single requested channel that previously
  raised an error. Explain how to pass melt activities on invalid input.

- Speed up melt evaluations with trace oxides by reusing the default pack and
  fixed stoichiometry within redox solves.

- Recover melt activities when several oxides approach zero together, including
  melts with MnO. Some cold extrapolations that previously failed now return
  values flagged as extrapolated. Preserve trace results when only rounding blocks
  certification. Ce2O3 overflow messages now show how far the silica ratio lies
  outside the measured range.

- Keep the inner melt balance tolerance at float64 precision when a vanishing
  oxide makes the closed oxygen root approach an endpoint.
- A closed Fe-free melt can now return its main activities even when a trace
  such as Yb2O3 requires imposed oxygen fugacity. Check `trace_activities()`
  for `trace_activity_unavailable` and a missing activity. Gas calculations
  report `trace_parent_not_evaluated` in `omitted_channels`, also for a
  requested ion. Standalone trace resolution
  still raises the original error.
- Require pandas 2.2.2 for gas tables on Python 3.12 and later. Older releases
  fail read-only object comparisons or emit a deprecation warning on table copies.

- State the low bias of the default FeO activity in basaltic melts at
  1473–1700 K in the validation guide. No values changed.
- Set `OPENIMCC_TEST_WORKERS=8` to run the local CI tests in parallel by file.
  The default remains serial.

- Trace redox calculations are faster, outputs unchanged.

- Gas table lookups are faster, outputs unchanged.

- Make trace-bearing melt and gas outputs independent of `PYTHONHASHSEED`.
  Fixed summation order may change earlier results by one ULP; one was seen in
  a trace uncertainty bound.

- Expose pack-declared parent liquid standards and Gibbs offsets to JANAF in
  `openimcc.liquid_reference`, including a typed result for K2O and MnO without JANAF liquids.

- Return configured phosphorus gas pressures with an incomplete-associates notice; PS still requires S2 fugacity.

- Retain alkali vapour channels with sulfur and halogen traces; report missing activities or fugacities per channel instead of substituting zero.

- Return major activities and gas pressures above the advisory trace bias cap, retaining conservative mass-balance uncertainty flags.

- Attach named dex uncertainty records to melt activities and gas pressures, including caller fO2 and temperature propagation and a separate class-weighted trace-bias interval.

- Evaluate finite registered trace loads above the dilute calibration cutoffs and flag the extrapolated class envelope while retaining exposure-scaled major-activity intervals.

- Warn when a silica-poor CaO–MgO–Al2O3–SiO2 or MgO–SiO2 melt lies where
  activity errors were larger in validation, and when CaO–MgO–Al2O3–SiO2–TiO2
  has no scored activity data. The notices do not change values.

- Evaluate sparse high-alkali melts made only from some of the eight standard
  oxides by default. They remain marked as outside the validated composition
  range.

- Report missing spinel solid solution when MgO, FeO and Al2O3 occur together
  and crystals are selected automatically. Such results are marked `DEPENDS`
  within the temperature and composition range of the liquid model.

- Continue finite trace review-γ and CrO1.5 fallback laws outside their evidence windows, with violation flags and unquantified trace-activity uncertainty.

- Record explicitly requested ion channels as omitted when ion opt-in is off, while returning other requested gas channels.

- Flip the library and CLI defaults to return finite temperature and full-basis composition continuations with flags; default receipts record `allow_extrapolation=True` and `allow_out_of_envelope=True`.

- Retain returned trace and parent activities above the pure-liquid standard with an explicit flag and unquantified `law_breakdown` uncertainty.

### CaSiO3 Hess candidate

- Added the opt-in `casio3-hess-candidate` profile and pack, based on D066 v4
  with only the CaSiO3 association row replaced by the Hess-derived D066 v5
  row. The default profile and pack remain unchanged.

### CaO–MgO–FeO–SiO₂ MQM candidate

- Published the opt-in v2 MQM candidate with Wu's six fixed binary parameter
  sets and the asymmetric silica-based Toop interpolation on the free-oxide
  pool. The binary-only v1 pack is immutable and retained as historical;
  default D066 selection and outputs are unchanged.
- Expanded the typed candidate scope to feeds whose CaO, MgO, FeO, and SiO₂
  parents make up at least 0.98 of total parent moles, with each other parent
  below 0.01. Added a multicomponent pool tangent-plane stability check.
- Added v3 with Al2O3 and v4 with Na2O and K2O as separate opt-in packs.
  `mqm-candidate` selects v3; use `mqm-candidate-v4` for alkalis.
- Recorded the thesis image locators, units, expansion variables, binary
  cross-checks, Kume 2000 exposed-row comparison, and the unavailable
  CaO–FeO–SiO₂ ternary correction in the candidate documentation.

### ATcT SiO(g) gas candidate

- Added the opt-in `gas-shomate-sio-atct-candidate.csv`, which uses the ATcT
  v1.222 SiO(g) formation enthalpy (−97.20 ± 0.54 kJ/mol) with JANAF O-012
  thermal functions unchanged. The default gas table remains unchanged.

### Melt-model known limits

- Documented the ideal-mixing stoichiometric ceiling on default-model silica
  activity in binary MgO–SiO₂ melts, its measured comparison, and the
  implication for Mg/Si vapour-loss predictions.

### Wu MgO–SiO2 MQM candidate v1 (historical)

- The immutable v1 pack carries Wu's fixed MgO–SiO2 binary pair-approximation
  Gibbs block. Its feed gate remains binary-only. The profile
  `mqm-candidate-v2` uses the CaO–MgO–FeO–SiO2 extension described above.
- Under the previous multicomponent behavior, Hashimoto's starting composition
  changed the Fe/Si flux preference from +1.19 to +0.50 dex. For the
  transcribed Markova panel VI residues, the model favored Mg loss. The
  transcribed table indicates Si-first loss, but it has not been checked
  against page images. The current v2 scope still refuses these feeds because
  their Al2O3 parent is outside the four-oxide pool.
- `equilibrate()` returns the typed out-of-scope refusal outside the expanded
  CaO–MgO–FeO–SiO2 scope. For in-scope feeds with an active MQM term it retains
  the typed `unsupported_nonconvex_model` refusal because its crystal path
  does not carry the candidate block.
- `evaluate_redox(profile=...)` speciates on the selected profile's melt pack
  for in-scope feeds. Candidate redox follows the profile's scope gate: v2
  uses the expanded four-oxide gate while v1 retains the binary gate. The
  `openimcc` profile remains bit-for-bit identical to the prior default-pack
  behavior.

### CaO–Al2O3 aluminate candidate

- Added the opt-in `cao-aluminate-candidate` profile and pack
  `imcc-sf04-d066-cao-aluminate-candidate-v1.json`. It applies one shared `A`
  shift to CaAl4O7 and CaAl12O19, scaled by 0.889630787. That factor is the
  minimum of an equal-source mean-squared-dex objective over 14 Allibert and
  345 exposed Stolyarova 1996 rows. `B` and every other row are unchanged, and
  the default profile is unchanged.
- The candidate builder writes or verifies the pack's liquid-standard
  declaration, and a test checks that every manifest melt pack resolves one.
- Full residual replay improves the fitted Allibert rows (0.258 → 0.123 dex)
  but not the two independent sources (Stolyarova 1995 vapour flat, Cho and
  Suito 1994 +0.035 dex), so the pack stays opt-in.

### Mg-silicate activity candidate

- Added the opt-in `silicate-candidate` profile with a D066 v4 based pack that
  refits only the Mg₂SiO₄(l) and MgSiO₃(l) association A intercepts. Both B
  slopes and both Ca-silicate rows remain at v4; default and published packs
  are unchanged.
- On the full 84,107-row score, the held-out weighted median improves 0.035 →
  0.020 dex across two validated cells (5.1% validated share). FIT-source
  rows (n=511) improve in median |dex| from 0.336 to 0.324; combined held-out
  RMS (n=13) improves 0.272 → 0.247. All 12 Zaitsev rows improve, and no
  melt-activity cell worsens by more than 0.05 dex. The 111
  default-replay mismatches are excluded; faithful rows agree within
  1.5e−13 dex. The candidate corrects only about 10% of the SiO₂ bias in
  SiO₂-poor Mg melts (Arutyunyan's signed residual −0.377 → −0.337 dex);
  A shifts large enough to remove all of that bias would over-move a(MgO).
  For the transcribed high-temperature Markova residues, the model still
  favors Mg loss. That table has not been checked against page images.

### MgO–SiO2 minimal-associate candidate

- Added the opt-in `mgsio-candidate` profile with MgSiO3 inactive and Mg2SiO4
  A and B jointly refit on exposed MgO–SiO2 activities. The training joint RMS
  improves from 0.279390 to 0.132483 dex unweighted and from 0.265585 to
  0.124698 weighted; the default profile remains unchanged.
- Held-out Zaitsev 2006 median absolute residual improves from 0.202337 to
  0.109047 dex (n=12). The candidate remains opt-in.

### Subsolidus decomposition ceilings

- Added source-bounded ceilings for `Fe2(SO4)3`, `FeSO4`, brucite
  (`Mg(OH)2`), and portlandite (`Ca(OH)2`). The sulfate reactions use JANAF
  formation-Gibbs rows for hematite and SO2, with oxygen as a fugacity; the
  hydroxides release H2O.
- Added absolute-Gibbs ceilings for calcite, magnesite, siderite, and the first
  dolomite decomposition stage, with R&H carbonate rows and JANAF oxide and gas
  rows. Siderite consumes O2 in `FeCO3 + 1/4 O2 → 1/2 Fe2O3 + CO2`; dolomite's calcite
  intermediate uses the calcite reaction for its second stage. Mg(ClO4)2 stays
  a typed gap because the permitted sources lack a usable high-temperature
  condensed-phase Gibbs or H/S table.
- Kept gypsum and bassanite as `unknown_host` because neither has a usable
  temperature-dependent formation-Gibbs grid; goethite has only one
  OCR-disputed reference row, and jarosite has no table in these compilations.
  Na2SO4 has no useful oxide-decomposition ceiling before melting. NaCl, KCl,
  and CaCl2 remain unsupported because their ceilings are melting followed by
  chloride vaporization; MgCl2 remains a gap because its active air reaction
  consumes oxygen and has different stoichiometry. Chlorapatite is absent from
  these tables, while fluorapatite and hydroxyapatite have formation grids but
  no closed decomposition assemblage or printed melting limit.

### P2O5 candidate

- Added an opt-in nine-parent P2O5 melt pack with Mg3(PO4)2 and Ca3(PO4)2,
  per-row source windows, and parameter-level coefficient ancestry. The
  default and published packs remain unchanged.
- Put the phosphate associate and oxide Gibbs energies on one JANAF elemental
  reference for Mg. Rebuilt the Ca3(PO4)2 association from absolute Gibbs
  functions anchored at the 1600 K Whitlockite row, avoiding a calcium
  liquid-to-gas elemental reference mismatch near 1757 K. The corrected KREEP
  a(P2O5) rises with temperature and stays well below x(P2O5); P-bearing gas
  channels remain gated because formal fixed-composition P2 pressure exceeds
  1 bar at 2000 K and the incomplete associate model has no held-out
  phosphate-capacity or volatility score.
- Enabled the MnO association graft for candidate packs whose D066 core rows
  and common-parent liquid standards match v4 by content digest. Standard IDs
  resolve through the shared packaged tables.

### Sr candidate coefficient ancestry

- Added ancestry artifacts for both Sr candidate packs, with source records and
  provisional flags for each added row parameter and their parent standards.

### Sr candidate composition gas path

- Resolve composition-based gas inputs through the selected Sr candidate melt
  profile and reuse the shared SrO molar mass while preserving default trace
  handling.
- Clarify the candidate thermochemistry checks and uncertainty in its report.

### SrO candidate source records

- Added transcribed Jacob–Shreyas Sr-aluminate formation Gibbs energies and
  Brisi–Abbattista Sr-aluminate formation enthalpies for the opt-in SrO melt
  candidate.

### SrO candidate melt pack

- Built and digest-pinned an opt-in nine-parent, 45-complex candidate melt
  pack with seven Sr associations re-referenced to the v4 liquid standards.
  The default pack remains unchanged.
- Added v2 with the same seven Sr rows refit over 1700–3000 K. The original v1
  pack is unchanged and remains available through `load_profile("sr-candidate-v1")`;
  `load_profile("sr-candidate")` selects v2.

### SrO candidate profile

- Added the opt-in `sr-candidate` profile and a nine-parent loader identity so
  SrO is a full melt and gas parent only when the candidate is selected.

### SrO candidate documentation

- Documented the provisional fusion and formation estimates, source checks,
  phase-diagram gaps, candidate served values, and unchanged default profile.

### SrO candidate gas test

- Check the returned Sr pressure through the gas result mapping.

### Gas composition validation

- Nonzero or invalid unsupported components in
  `evaluate_gas(composition_wt_pct=...)` now use the melt evaluator's typed
  refusal. Callers that relied on unsupported keys being dropped will now
  receive refusals; finite numeric zero-valued unsupported keys remain ignored.

### Pure-oxide phase notice

- Pure in-basis oxides with crystal activity below 1 on the served liquid
  standard keep a liquid-standard activity of 1 and report the stable crystal
  and both thermochemistry source IDs in a melt notice.

### Gas formula coverage

- Added `gas-shomate-default-v2.csv` as the packaged gas default. It copies the
  v1 table byte for byte and adds 515 fitted intervals for 173 formulas from
  NIST-JANAF gas tables, noble-gas reference tables, and the vendored B2 and
  Cs2 sources. No fit exclusions were needed; the `evaluate_gas` reaction set
  is unchanged. The v1 table remains available for explicit loading.

### Tabulated species heat capacity

- Crystal and liquid fallback tables now interpolate their printed Cp columns
  linearly within the selected phase segment. Sources without printed Cp
  coverage retain the existing enthalpy secant; fitted functions are unchanged.

### Liquid species thermochemistry

- `species_thermo(..., "l", T)` now serves vendored non-parent JANAF and
  Robie–Hemingway liquid segments when no condensate row exists, within each
  source's printed temperature range.
- Recovered JANAF rows inside a liquid segment are retained, including the
  printed 1000 K V2O5 node.
- Added 12 JANAF element liquid fallbacks with their printed temperature windows.
- Added 10 JANAF compound liquid fallbacks with their printed temperature windows.
- Corrected seven elemental liquid fallbacks to use their dedicated JANAF liquid tables.

### Gas formula spelling

- `species_thermo("HO", "g", T)` now resolves the existing `OH(g)` row by
  the explicit `HO` to `OH` spelling alias. Other gas formulas must match a
  packaged row exactly.

### Refractory melting limits

- Documented the low liquidus bias against measured refractory crystal melting.

### Crystal phase names

- Robie and Hemingway thorium, uranium, and silver phases accept ASCII
  `alpha`, `beta`, `gamma`, and `face-centered cubic` names, and refusals at
  shared transition temperatures report the half-open interval that is
  enforced.

### JANAF element crystals

- Added indexed NIST-JANAF crystal datasets for titanium, nickel, chromium,
  calcium, silicon, cobalt, tantalum, and copper with separate polymorphs and
  source-row locators.
- Added indexed NIST-JANAF reference and crystal tables for barium, magnesium,
  strontium, aluminum, phosphorus, sulfur, potassium, zinc, and lead.

### JANAF salt crystals

- Added indexed NIST-JANAF crystal datasets for potassium sulfate, sodium
  sulfate, and aluminum fluoride with their printed phase names and limits.

### Crystal thermochemistry

- Public Berman mineral service now starts at 298.15 K for the supported
  low-temperature phases; beta-quartz and beta-cristobalite use their printed
  848 K and 535 K alpha-beta transitions from Table 3b. High-tridymite and
  pseudowollastonite keep the 1323 K fusion-domain floor because no printed
  lower stability limit is shipped. Fusion-node assemblage ranges are unchanged.

### Robie and Hemingway crystals

- Added the Bulletin 2131 carbonate and sulfide crystal tables with their
  printed phase identities and melting limits.
- Added the Bulletin 2131 grossular and Ca-Al pyroxene crystal tables.
- Added the complete Bulletin 2131 perovskite, silver, thorium, and uranium
  tables with printed phase ranges, melting limits, and PDF row locators.
- Added the Bulletin 2131 rankinite, pyrophyllite, margarite, prehnite, and
  zoisite tables with printed ranges and PDF row locators.
- Added the Bulletin 2131 niter, soda niter, and herzenbergite crystal tables
  with printed phase ranges, melting limits, and PDF row locators.
- Added the Bulletin 2131 arsenic, antimony, tin, tellurium, and cerium
  element tables with printed phase boundaries, liquid source rows, and PDF
  row locators.

### JANAF phase selection

- Crystal refusals show the capped source windows, and the tin note no longer
  treats its liquid header as a transition.
- Dedicated phase tables retain their title identity through metastable
  extensions so short polymorph names select the matching table.
- Unnamed elemental selection now follows the reference melt for matching
  phase families while named tables retain their printed metastable rows.
- Gap refusals list each source window, and transition notes reflect the rows
  in each source table; margarite keeps its printed formula brackets.

### Crystal phase interpolation

- JANAF crystal functions now use each phase's printed endpoint below an
  equal-temperature transition and the transition row at the next segment.


- Added the Bulletin 2131 carbonate and sulfide crystal tables with their
  printed phase identities and melting limits.
- R&H crystal tables enforce printed melting footers, and pyrite/marcasite
  notes no longer report sulfur reference-state text as a transition.
- Added the Bulletin 2131 grossular and Ca-Al pyroxene crystal tables.
- Analbite remains capped at the p. 374 footer's “Melting T 1391 K” (PDF
  text line 18610), although its phase description and final row reach 1400 K
  (lines 18582 and 18608). Unnamed NaAlSi3O8 at 1395–1400 K selects ALBITE:
  p. 373 gives its range to 1400 K at line 18523 and leaves the melting-T
  value blank at line 18561.

### Elemental reference crystals

- Packaged the vendored low-temperature Burcat and Pankratz crystal functions
  for Au, Pd, Pt, Rh, Ir, Os, and Ru as a fallback outside condensate coverage.
- Serve Os's empirical card data through 3300 K above its condensate fit maximum
  of 3000 K and below its printed melting point.

### Numeric representability

- Suito-Inoue P2O5 activity reports a typed refusal when extreme composition
  or temperature inputs make its result unrepresentable.
- Boulliung-Wood sulfur capacities now refuse non-finite results, and Smythe
  or O’Neill SCSS overflow remains a model-specific typed notice.
- P2O5 and sulfur trace-law refusals stay on the affected trace, while Ga and
  In NASA parent-standard conversion failures refuse the affected gas channel.
- Solid-to-liquid benchmark activity conversion now reports an unrepresentable
  measured value on its row and continues with later points.
- MgO–SiO2 MQM refuses activity derivatives when dilute-composition stencil
  spacing loses precision; underflowed P2O5 activities are refused and sulfur
  comparison outputs are reported as unavailable.

### MnO full-component solve

- The default D066 evaluation now solves MnO with its liquid silicate and
  aluminate associates alongside the major oxides. For MnO-bearing
  compositions, major activities come from D066 plus the Mn associates; FeO
  is about +0.002 to +0.003 dex relative to the former closed-redox result.
- For MnO-bearing D066 evaluations, P2O5 and other redox-only parents are
  absent from `parent_oxides`; the P2O5 helper activity is reported in the
  trace notice. Ferric fractions and metal amounts require an explicit
  `evaluate_redox()` call.

### Trace gas parent standards

- Gas trace filling now uses the sulfur fugacity helper for S2, refuses
  SO3/Cl/F melt fractions on gas-phase parents without a fugacity model, and
  converts elemental Li/Zn to their oxide formula-unit basis.
- Exported `element_to_parent_oxide()` for converting elemental mole amounts
  to registered parent-oxide formula units.
- Ag2O, Sb2O3 and Tl2O review-γ estimates remain reportable, while their gas
  channels are refused when the source and gas parent standards differ.
- Gas P channels fail closed when supplied a(P2O5) differs numerically from
  the Jung-Hudon P2O5(l) helper estimate. Because numeric activities carry no
  provenance, this can also refuse an already-converted value; a provenance-
  based identification may refine the check later.
- Sulfur trace activity notices label the S2 fugacity basis as JANAF 1-bar
  S2(g), matching the gas reactions' standard state.

### Trace activity coefficients

- Review-γ composition screens now refuse out-of-domain rows before evaluating
  their laws, and non-finite or overflowing gamma and activity values become
  typed trace refusals.
- Review-γ trace activity estimates now carry the selected fragment row id.
- Added a source-bounded MoO3 review-γ estimate on the pure-liquid MoO3
  standard using O'Neill & Eggins (2002), Table 8's CMAS composition law.

### Input validation

- Boolean values are no longer accepted as numeric inputs by
  `evaluate_p2o5_activity`, `evaluate_sulfur`,
  `evaluate_subsolidus_reactions`, or `equilibrate`. `trace_fractions_from_wt`
  also refuses a negative amount for a known major oxide.
- Datapack open I/O errors and numeric overflow now raise
  `ImccMalformedDatapackError`; the CLI exits with status 2. Malformed liquid-
  standard overrides are refused instead of being silently omitted.

### Gas channels and oxygen closure

- Ion closure preserves neutral-species `domain_flags`, and
  `gas_species=()` returns an empty result without adding electrons.
- Corrected the Cs2O+ oxygen-balance coefficient; the ion-only oxygen closure
  now counts its actual oxygen stoichiometry.
- Default-path VapoRock table selection now emits a warning.
- Side-oxide gas channels, including AlSiO, MgF, and CaCl, now carry the same
  continuation sentence as their parent oxide in `domain_flags`; pressures
  are unchanged.

### Gas thermochemistry

- Crystal selection accepts elemental reference-state aliases, tracks JANAF
  reference segments, and maps the shipped periclase, rutile, beta-Ti3O5, and
  troilite aliases without crossing phase identities.
- `species_thermo(..., phase="cr")` now falls back to shipped JANAF pure-oxide,
  Barin aluminate, and Berman/Robie–Hemingway crystal data when a formula has no
  condensate row. Existing condensate selection and refusal behavior stays
  intact; dataset polymorph selection is limited to one source, with intervals
  and solid limits enforced.
- Crystal fallback now uses generated JANAF tables for PbO, ZrO2, TiO, Ti3O5,
  Ti2O3, Cr2O3, LiAlO2, and Ta2O5, retaining source titles,
  transition rows, and phase identity for each temperature segment.
- Crystal fallback keeps forsterite and enstatite on the Berman source, accepts
  source phase labels as polymorph selectors, parses dotted hydrates, and
  recovers finite JANAF rows previously marked as ambiguities. Focused tests
  now check the generator's packaged output.
- Crystal fallback adds the indexed Zr, Hf, Fe, Fe2O3, FeS, Mn, W, B, V, Mo,
  and Nb JANAF tables with source hashes and row locators.
- Crystal fallback adds the indexed JANAF B2O3 and WO3 tables, preserving the
  B2O3 fusion cap and WO3 phase transition.
- Crystal fallback adds Robie and Hemingway (1995) printed node tables for
  Al2SiO5, Ca2SiO4, KAlSiO4, kaolinite, and boehmite with page and row locators.
- Crystal fallback adds Robie and Hemingway (1995) spodumene, feldspar, and
  tephroite tables with printed phase identities, page locators, and stability ranges.
- Crystal dataset fallback now matches formula aliases by canonical element counts.
- Added curated crystal phase identities for shipped condensate rows, bounded
  constant-Cp continuation for eligible crystal phases, and 298.15 K formation
  enthalpy fields on `SpeciesThermo` results.
- Gas `formation_enthalpy_298_kJ_mol` now uses the source table's 298.15 K
  anchor regardless of the selected Shomate segment; the LAM1987 cristobalite
  anchor identifies its quartz reference phase. Temperature-domain refusals
  expose the selected row's declared interval.
- Added JANAF 298.15 K formation enthalpy anchors for 60 gas tables supplied
  as vendored tab-delimited text.
- Added opt-in `species_thermo(..., allow_extrapolation=True)` using the same
  row selection and continuation as `evaluate_gas`, with `extrapolated`,
  `declared_interval_K`, `continuation`, and authority provenance.
- Changed `species_thermo(...).H_app_kJ_mol` to report formation-anchored
  enthalpy, preserving its documented identity with `G_J_mol` for rows with
  nonzero Shomate H. Packaged gas-table values are unchanged.

### Equilibrium solver labels

- Inner melt arithmetic errors from `equilibrate()` now use the
  `arithmetic_failure` refusal code. `kkt_residual` continues to mean that
  the independent KKT recheck failed.
- A direct root accepted after analytic Newton polishing now reports
  `solver_path="direct-newton-polish"` instead of `"direct"`.
- `evidence_class="unresolved"` is reserved for genuinely unranked authority
  tokens and early refusals with incomplete source sets. The restored
  `compilation_assessed` authority rank keeps ordinary compiled-crystal
  results ranked.
- The MnO-triggered stage fills previously unlabelled entries across the
  redox result, including FeO1.5(l) and Li2O, with the selected redox species'
  source lineage while retaining existing melt coverage entries. Labels for
  inputs without MnO are unchanged.
- Duplicate-candidate refusals retain the validated bulk composition, and the
  certified K2O label reports its 25–40 wt% scope.

### Redox and selected-pack behavior

- Malformed liquid-standard declarations with non-string standard ids or citations now raise `ImccMalformedDatapackError`.
- MnO redox results no longer expose the P2O5 crystal-standard proxy as a
  gas-ready activity. When P2O5 is a trace component, `evaluate()` returns the
  trace helper estimate on the Jung-Hudon liquid standard and retains its
  typed validity axes.
- `active_liquid_standards` and `check_pack_standards` report the melt, gas,
  and extension-parent standards for `published`, omitting only redox-derived
  entries such as FeO1.5. `evaluate` raises `ProfileRedoxUnavailableError`
  for that profile when a redox-associate trace is present.
- Gas FeO(l) source flags now follow the selected profile's redox FeO fit when
  one is available.
- Closed Fe-free redox calculations without an oxygen-changing couple now
  raise `RedoxNoLiveCoupleError`; internal seed range failures now raise
  `RedoxNumericalError`.
- The MnO stage now solves with the selected melt and redox packs, or refuses
  mixed FeO bases such as melt Fe-019 with redox DG46-MASSON65.

### Gas saturation oxygen closure

- `evaluate_gas_oxygen_balance(profile=...)` now passes the selected profile
  through its gas trials. The returned `ImccGasResult` carries that profile's
  pack-standard notices and refuses ambiguous custom liquid-table setups (for
  example, two recognized MgO tables) like `evaluate_gas(profile=...)`.
  Pressures and roots are unchanged.
- Corrected saturation weights for gas-parent channels that also consume a
  melt oxide, including halide channels such as NaCl. Their side-oxide oxygen
  demand now contributes to the saturation balance, changing oxygen pressure
  and vapor pressures for affected mixtures. For activities SiO2 0.45, MgO
  0.12, FeO 0.15, CaO 0.11, Al2O3 0.07, Na2O 0.03, K2O 0.01, and Cl2
  1.51e-9 at 2137 K, pO2 changes from 0.137671 to 1.361265 bar and P_sat
  from 9.757156 to 6.486159 bar; the metadata oxygen residual changes from
  -5.193366 to approximately 0 O-atom·bar. At a 7 bar ambient pressure, the
  saturation temperature changes from 2247.865 to 2096.721 K. This affects
  the 75 halide channels whenever any halogen (Cl2, Br2, F2, or I2) is active;
  oxide-only and zero-halogen compositions are bit-identical. See
  `docs/guide/gas-saturation.md`.

### Redox FeO(l) standard

- `evaluate_redox()` now refuses melt/redox pack pairs whose FeO(l) standard
  states differ. `RedoxResult.feo_liquid_basis` reports the verified standard.

### SiO accuracy

- Added an observed SiO(g) pressure summary for liquid charges at
  1700–1950 K, with source and phase limitations. See
  `docs/validation/sio-accuracy.md`.

### Documentation

- Clarified liquidus extrapolation, default-pack species counts, and scored
  notice identities.

### Coefficient ancestry

- Added a packaged ancestry manifest and `coefficient_ancestry()` lookup for
  the default thermochemical data. Rows retain source work IDs and provenance
  roles; unresolved citations are listed explicitly and make the artifact
  incomplete. See `docs/data/coefficient-ancestry.md`.

### Declared crystal assemblages

- Added `evaluate_declared_assemblage()` to report oxide chemical potentials
  and parent-liquid-reference activities constrained by caller-stated crystals,
  with optional gas pressures or an oxygen-balance calculation. The result
  reports non-identifiable activities and does not select or certify a stable
  phase assemblage. Pure JANAF crystals are converted onto the runtime apparent
  Gibbs basis, using printed transition thermochemistry at inclusive crystal-
  liquid caps. See
  `docs/model/declared-assemblage.md`.

### Pure-oxide standard checks

- Added separate JANAF-pair closure, packaged liquid-minus-crystal residual,
  and in-range switch predictions for the supported pure parent oxides. Results
  include source rows, pack digest, range and extrapolation labels, and typed
  no-switch and unresolved-sign results. See `docs/data/pure-oxide-standard-checks.md`.

### Melt and crystal equilibrium

- Added a fixed-pressure ideal-melt and stoichiometric-crystal equilibrium
  solver with feasible active-set updates, independent KKT rechecks, and a
  dual-optimal-face liquid-absence certificate. Liquid claims are restricted
  to 1700–3000 K; redox-sensitive phases and active excess-Gibbs packs return
  typed refusals. See docs/guide/equilibrium.md.
- Added independent dual-potential and primal-amount ranges, invariant
  lever-rule extents, warm temperature sweeps, and scanned solidus/liquidus
  brackets with Brent refinement. Non-unique liquid scales remain unresolved,
  and liquid-dependent crossings stay out of domain below 1700 K.
- `equilibrate()` can attach fixed-activity vapour pressures at caller-stated
  `fO2`, forwarding only identifiable activities. `to_dict()` now includes
  phase-state contract version 1, with phase ranges, liquid-fraction
  certification, refusal and receipt fields, and a vapour block. The vapour
  output makes no oxygen closure, mass-balance, rate, extent, or depletion
  claim. See docs/guide/equilibrium.md.

### Gas oxygen balance

- Added multi-parent oxygen-demand metadata for mixed gas products. The
  single-parent side-reactant rule is unchanged; mixed products need every
  parent oxide listed so each element carries its source oxide's oxygen demand.

### Opt-in candidate

- Added an experimental, binary-only Wu 1993 MQM evaluator for MgO–SiO₂.
  It refuses other positive oxides, reports OpenIMCC liquid-standard
  activities, and does not change the default model. See
  `docs/candidates/mgo-sio2-mqm-candidate.md`.
- Arutyunyan et al. (2005) is the sole genuinely independent activity check
  for this candidate. Chen and Presnall remeasured the Bowen and Andersen
  peritectic fitted by Wu, so that comparison is a consistency check.

### Default combination

| Kind | File | SHA-256 |
| --- | --- | --- |
| Melt | `imcc-sf04-d066-v4.json` | `5ad550f626a49ebd683211b6f5fd6d0269eb3f2eec93d714bf7ccb2475e82d29` |
| Redox | `openimcc-redox-v6.json` | `a52b899af7fc93b5d950a82dabd6e6eaa89948b6bd45ab65c7f629969bc3c57e` |
| Gas | `gas-shomate-default-v2.csv` | `36bce1368cd67457d61c48658a50ea5e584cddadc56ef4ae050a86664af33d72` |
| Condensate | `condensate-default-v1.csv` | `1913f0c5d48b24f61576f75d4ae845f4ddf7943d40d517f62ce8dc1e9af5018b` |

- The versioned gas default includes the Bulletin 672 1 atm-to-1 bar entropy
  correction and the Si₂O₂(g)/AlSiO(g) channels. The versioned condensate
  default uses the O-035 SiO₂(cr) correction.

- The redox v6 default retains the Cr correction and adds Sr, Li, Zn, and Yb
  association rows. Ni, P, S, and Co activity helpers load their fragment data
  through one shared registry.

- Released `openimcc-redox-v6.json` as version `1.8.0`, reissuing the selected
  v5 data under a release identity. Reaction and species thermochemistry rows
  are unchanged; v5 remains available for reproduction. The raw file SHA-256
  and canonical content digest change because the pack version and version
  history changed.

- Added source-based Si₂O₂(g) and AlSiO(g) channels. Si₂O₂ is covered from 298
  to 3000 K; AlSiO is source-based through 2200 K and is flagged when
  extrapolated.

- Promoted the Cr redox pack as the default. Its effective Cr(II)/Cr(III) row
  is limited to 1 bar, calibrated at 1673 K with variable-temperature evidence
  through 1773 K, and flagged outside the demonstrated CMAS and basaltic range.
  The Cr₂O₃(l) parent remains formula-only in redox; the default condensate
  retains the JANAF Cr-015 liquid estimate, its labelled constant-Cp
  supercooled continuation, and its 2603 K fusion marker. Cr-Ti remains opt-in.

- `evaluate_redox()` computes Fe-free inventories without an Fe sentinel.
  Inventories with no available oxygen-changing redox row use associate
  speciation directly, and closed mode checks oxygen against oxide
  stoichiometry. An imposed fO2 is required only when the selected pack has an
  available oxygen-changing row for a present component. Unmodelled valences
  carry per-state flags with the supplied fO2 and an `ELEVATED` marker at
  oxidising fO2 or below 1773.15 K. Extension parent activities from the
  selected redox pack remain available through this melt-first path.

- `evaluate()` accepts registered unmodelled components outside the eight-oxide
  melt model at up to 1 mol% each and 2 mol% combined. It renormalizes the major
  oxides and reports the typed `trace_components_outside_melt_model` notice with
  per-major `bias_bound_dex`. Each row uses the strict mass-balance bound
  `b = log10(1 + Σ((1 + ν) x_trace) / x_free)`, where `x_free` is the solved
  free-major fraction and `ν` is the registered maximum binding stoichiometry.
  The bound is capped at 0.01 dex; rows above the cap refuse that major's
  `activity()` request while preserving the other rows. Because `evaluate()`
  has no fO2 input or calibrated-melt identity, the
  `mn_calibrated_envelope_v3` and `cr_calibrated_envelope_v3` flags report
  `DEPENDS` and use the strict bound. Modeled associates such as MnO remain
  full components. Trace activities use source-grounded rows or helpers,
  published `γ·x` guides, or a flagged ideal estimate. In gas evaluation, Cl,
  F, S, or SO3 above 0.1 mol% refuses Na/K and sulfur-bearing channels. The
  `γ·x` guide values (MnO 1.9 and CrO1.5 31.1) are cited to Sossi and Fegley
  (2018), Table 2, pp. 409–410, doi:10.2138/rmg.2018.84.11.

- The trace-component activity ladder uses registered Ni, Co, P, and S helpers
  before published γ·x guides or ideal mixing. It also uses the redox-v5
  associate rows for Sr, Li, Zn, Yb, Mn, and Cr when available.

- Gas, gas-saturation, and redox results now expose typed liquid-standard
  notices when pack declarations conflict with active tables or are missing.
  `strict_pack_standards=True` refuses known conflicts; disclosed
  `reference-unknown` rows remain predicted-and-flagged notices and never cause
  refusal. D066 v4 has no correctness-mismatch notices and retains its four
  K2O reference-unknown notices. Non-source-basis records remain informational.
  Numeric results and published pack and table bytes are unchanged.

- Switched the default melt pack from D066 v5 to D066 v4 after standard-consistent
  configurations favored v4 on five of six metrics at and above 1700 K and tied
  or favored it below; v5 leads only on in-domain redox by 0.010 dex. Default
  activities and downstream gas and redox outputs move with the pack. D066 v5
  remains loadable by version or path.

- Added a content-bound liquid-reference standards registry and public lookup
  and check APIs for all shipped melt and redox packs. Active table IDs follow
  the selected profile's existing FeO and gas metadata. FeO1.5 identifies its
  metastable Fe2O3(l) construction; declarations do not change `evaluate*`
  behavior.
- Non-source basis checks are informational, with an optional source-only
  requirement and disclosed unknown row references.
- `evaluate()`, `evaluate_redox()`, and `evaluate_sulfur()` now expose frozen
  `pack_row_participation` records for rows present by composition, including
  their activation state, gating reason, and solved mole fraction. Rows absent
  because a required parent oxide is zero are omitted. Existing calculated
  values and pack digests are unchanged.

- Added `feo_liquid_standard()` and a live Fe-019 Gibbs offset API for
  cross-engine FeO(l) activity comparisons. The declaration includes the
  selected source, certified window, and condensate-table digest; offsets label
  the anchored window and extrapolation region. Calculation results and pins
  are unchanged.

- Added the `anorthite-row-sensitivity` notice (`anorthite-row-sensitivity-unscored`)
  with an inclusive 0.002 (0.2%) threshold on analytical Al₂O₃ held in solved
  CaAl₂Si₂O₈. It fires on most Ca–Al–Si melts, like the K–Al
  over-sequestration notice fires on most K-bearing basalts. The threshold is
  a permissive sampled onset: no sampled melt with a maximum parent
  log-activity shift ≥0.1 dex was missed. In the 216-condition
  boundary-focused grid, 10 of 162 firings (6.2%) shifted by less than 0.1
  dex; the broader 80-condition alkali-bearing grid had no false alerts.
  Across the 296 sampled conditions, TP=232, FP=10, FN=0, TN=54. Rounding the
  threshold changed no firing. A firing means the row may matter, not that it
  does; 0.2% is not a physical crossover or an error bound. No per-melt
  leverage solve is run because its second speciation solve is not justified
  for a disclosure. Reason text: “anorthite-row-sensitivity: this is a model-sensitivity disclosure; the default row was chosen on thermochemical consistency. Model-output shifts, not observed residuals: the isolated published FC87 row swap raises p(Na) and p(K) about 0.13–0.21 dex in basalt and regolith compositions, and p(Na) about 0.5 dex in a Na-bearing highland anorthosite at 1800–2100 K. On the alkali-free Stolyarova, Shornikov & Shultz (1996) CAS grid at 1933 K, log10 activities shift by up to 0.425 dex for Al2O3, 0.244 dex for CaO, and 0.291 dex for SiO2. Published activity comparisons are mixed. See docs/validation/anorthite-disposition.md. It is not a calibrated correction.” Other pack identities use the unscored code; calculated values are unchanged.

- Added the `k-al-over-sequestration` notice when at least half of analytical
  K₂O is held in solved K–Al associates. Reason text: “the one-particle mixing-entropy limit can over-sequester K in K-Al associates, biasing p(K) low; measured on one aluminous illite melt as about 1 dex or more (Hastie et al. 1981, NBSIR 81-2279 sec. 8.2, Beaver's Bend illite; https://doi.org/10.6028/NBS.IR.81-2279); not validated for basaltic or other compositions and not a calibrated correction.”
  It is unscored and does not change calculated values. It fires for most
  K-bearing basalts too, including the README example, where its magnitude is
  unvalidated; it complements the broader Hastie KEMS bias notice.

- Added lifecycle roles, candidate-family links, and successor references to
  the datapack manifest. The checker validates defaults against runtime loads
  while leaving pack bytes and runtime selection unchanged.

- `evaluate_redox()` accepts an already-loaded melt pack through `melt_pack`.

- `saturation_indices()` and `liquidus_bracket()` use the default core pack
  when `pack` is omitted; unsupported P2O5 is reported in the dropped-parent
  notice. Passing the extension pack explicitly preserves the previous P2O5
  results. The Mars feed in `tests/test_diagnostics.py` moves from no supported
  crossing to a forsterite crossing at about 1428.85 K.

- Return a per-host `numeric_out_of_range` result when an equilibrium pressure
  cannot be represented as a finite positive float.

- Added row-level source references for legacy melt packs in a sidecar,
  preserving the published pack bytes.

- Added calculation receipts with caller inputs, data digests, code and dependency versions, and solver settings to calculation results and CLI JSON.

- Added checked full transcriptions of the FC87 and SF04 melt coefficient
  tables, with published-profile and D066 lineage checks.

- Preserved the FC87 R35 printed operator in the transcription.

- Added a checked LH87 Table 2 transcription and the Table 3 anchors used by
  its packaged condensate rows; packaged coefficients are unchanged.

- Corrected gas and condensate provenance joins and measured-Cp construction
  records; no thermochemical coefficients changed.

- Added matched `openimcc` and `published` data profiles for melt, gas, and
  condensate evaluation. The published profile refuses redox because SF04
  includes no redox model.

- Added extrapolated MgO(l) and TiO₂(l) source-accuracy windows with bands
  limited to their reviewed temperature ranges; gas pressures are unchanged.

- Added K₂O(l) authority above 1765 K through 2473 K:
  `liquid_reference_status["K"].authority="extrapolated"`,
  `certified_T_K=(1765,2473)`, `band_value=0.33`, and
  `band_unit="dex log10 pK"`. Its evidence carries
  `envelope_dex=-0.15/+0.33`; the symmetric band is the outward bound, not a
  confidence interval. The `LiquidReferenceNotice` compilation bridge from
  NASA Glenn/Gurvich and LH84 uses code
  `liquid-reference-source-construction-envelope` and reason text “source/
  construction spread is asymmetric, envelope_dex=-0.15/+0.33 log10 pK;
  band_value=0.33 dex is the symmetric outward bound, not a confidence interval
  or validated accuracy bound.” Plante's 25–40 wt% mixture-model scope and
  residuals (about −0.13 dex there and −0.38 dex at 12–20 wt%) also remain
  available above 1765 K; out-of-scope compositions receive both notices.
  Pressures and activities are unchanged. The new status, band and notice enter
  the canonical result hash, so every K-bearing result above 1765 K gets a new
  result hash with an unchanged numeric hash: 22 of the 50 pinned
  oxygen-balance cases in `tests/test_gas.py` (all with K₂O > 0, at
  1900–2400 K) were re-pinned.

- Documentation corrections.

- Sulfur results now forward excess-Gibbs and composition-bias melt notices
  with explicit family codes; unscored bias notices use distinct
  `*-unscored` codes while their public melt notice text remains unchanged.

- Added a digest-scoped `multicomponent-activity-pattern` notice for CMAS
  compositions on the default D066 v5 pack. It distinguishes CAS/CMS silica
  slopes and combined-slice RMSEs from four-oxide CMAS scores without changing
  calculated values. See `docs/guide/melt-notices.md`.

- Added the opt-in D066 v5 Fe₂SiO₄/FeTiO₃ Hess candidate; the v5 default and
  published packs stay unchanged. The fayalite fit reaches the no-association
  limit, and the 1800/2000 K targets exceed the ideal-mixing ceiling. The
  full-composition, Fe-saturated Distin comparison improves; ferric held-out
  scores are mixed, with the Berry Matzen assignment, Aithala, and Sossi worse.
  The candidate emits a pack-specific notice. See
  `docs/candidates/feo-liquid-candidate.md`.

- Rebuilt the Cr, Ti, and combined redox opt-ins on the redox v4 SiO2(l)
  standard; earlier candidate packs remain available for historical reproduction.

- Scoped the Na₂O activity-bias evidence to the measured default D066 v5
  identity. Other packs, including excess-Gibbs candidates, receive a neutral
  `na2o-activity-bias-unscored` notice under the same composition gate.
  Default-pack notice text and calculated values are unchanged.

- Added a composition-scoped notice for likely Na₂O activity and Na(g)
  pressure overprediction when molar Na₂O/SiO₂ is at least one or the
  parent-mole fraction x(CaO+MgO) is at least 0.30. The notice reports the
  unresolved Mathieu (2009) and Pak et al. (1989) evidence; it does not change
  calculated values. See `docs/guide/melt-notices.md`.

- Added opt-in analytical-parent excess-Gibbs terms for uniquely identified
  candidate packs. Results derive parent activities and all excess potentials
  from one extensive function, disclose active empirical interactions, and
  expose their Gibbs and enthalpy contributions. Published packs are unchanged;
  redox evaluation refuses candidates with active terms. See
  `docs/data/datapack-format.md`.

- The weighted net-flux oxygen root accepts an optional caller-named
  `bulk_plane` label for its bulk pressures and echoes it in the result.

- Added engine-neutral weighted net-flux oxygen closure and selected gas-channel
  stoichiometry/charge/availability metadata. The new root validates signed
  closure, reports net and gross equilibrium/bulk transfer scales and
  clipped-applied residuals, and gives typed refusals for numerical underflow
  or overflow; simulator control, transport and inventory policy remain
  caller-owned. See `docs/guide/gas-saturation.md`.

- Added opt-in fixed-composition saturated-vapor equilibrium and a boiling-
  temperature solver. The saturation closure uses pressure-weighted oxygen
  stoichiometry and supports the existing equilibrium charge closure with
  `include_ions=True`; the boiling helper holds caller activities fixed. See
  `docs/guide/gas-saturation.md`.

- Added opt-in ion fluxes to the Knudsen oxygen balance with charge closure at
  every trial oxygen pressure, per-element ion-fraction diagnostics, and an
  ambipolar ion/electron-pair mass approximation. Enable `include_ions=True`
  for high-temperature rail calculations above about 4000 K.

- Added a separately opt-in v2 high-temperature gas and liquid candidate.
  JANAF Cp shapes replace the v1 CEA shape for 16 corroborated gas species;
  SiO2(l) and MgO(l) switch from JANAF to CEA at 4500 K and 5000 K. Candidate
  flags now include each row's tier and source-comparison band. Defaults and v1
  files remain unchanged. See `docs/candidates/high-temperature-candidate.md`.

- Added opt-in gas and liquid-parent candidate tables with rough 3000–6000 K
  extensions. They preserve the existing thermochemistry at 3000 K and flag
  results that use a candidate interval. See `docs/candidates/high-temperature-candidate.md`.

- SiO₂(l)'s certified range narrowed to the measured 1500–1800 K window.
  The 1200–1500 K and 1800–3000 K ranges now have corroborated-calculation
  authority and emit a notice while process temperatures still score; 900–1200 K
  has a ±0.18 dex extrapolation stress band. The 1984 value of 81.37 J mol⁻¹ K⁻¹
  is identified as a partial-molar SiO₂ heat capacity in silicate liquids.

- Al₂O₃(l) now reports an extrapolated 1323–1801 K window with a ±0.17 dex
  model-envelope band. The low-temperature source curves are extrapolations, so
  the band is not validation; the existing higher-temperature windows remain.

- Na₂O(l) no longer has a certified interval because pure-liquid heat capacity
  has not been measured. Its calculated continuations corroborate 1405.2–2473 K
  with a ±0.21 dex stress band, so process rows still score with a notice; the
  supercooled 1300–1405.2 K interval is extrapolated. Al₂O₃(l)'s certified
  interval now ends at 2873 K, the end of measured liquid heat capacity, and
  2873–3000 K is corroborated by calculated continuations with a ±0.036 dex band.

- Gas results now report liquid-reference statuses and parent-reference flags
  only for oxide parents present in the melt. Gas pressures and other numeric
  results are unchanged.

- Al₂O₃(l) is now certified from its 2327 K melting point (previously from
  2500 K), with a ±0.036 dex pressure band from measured liquid heat capacity.
  The supercooled liquid at 1801–2327 K has corroborated-calculation authority,
  with a ±0.05 dex band, from an independent CALPHAD liquid and continued
  measured heat-capacity series. Liquid-reference records can now carry more
  than one authority window. Pressures are unchanged. See
  `docs/guide/melt-notices.md`.

- A liquid-reference band now applies only inside its own temperature window;
  extrapolated statuses outside every window carry no band unless the record
  itself is extrapolated.

- K₂O compositions outside the 25–40 wt% evidence range keep the certified
  liquid-reference authority and receive a notice with the Plante (1979)
  residual basis. The composition scope no longer adds a source-validity flag.

- Added typed, public certification records for the eight liquid-oxide gas
  references. Certified windows no longer contribute source-validity flags;
  CaO(l) keeps its independent-calculation evidence in the record, while
  extrapolated references retain flags with known bands. The records describe
  authority metadata only, so default melt and gas thermodynamic values are
  unchanged.

- Promoted five constant association-A refits to D066 v5: Mg2SiO4 −1.106834,
  CaSiO3 −0.276518, CaAl2Si2O8 −0.941619, Ca2MgSi2O7 −0.814553, and MgAl2O4
  −0.670272 log10 K; all B values and all other association rows are unchanged.
  The shifts come from Hess cycles using Berman (1988) and Robie & Hemingway
  (1995) crystal formation functions, measured fusion enthalpies (Richet,
  Leclerc & Benoist 1993 for forsterite and spinel; Richet & Bottinga 1984 for
  anorthite; the reviewed pseudowollastonite anchor; Proks, Eliášová & Kosa
  1977 for akermanite), and liquid Cp. The fit uses independent
  mineral-composition liquid formation energies at 1600, 1800 and 2000 K with
  B fixed; activity and vapour data were not fitted. The JANAF CaO/MgO liquid
  fusion terms are assumed (±16.7 kJ/mol per oxide); wollastonite and akermanite
  shifts fall inside that band. D066 v4 remains loadable by version. Identity-
  scoped CaO–SiO2, Hastie, low-temperature and crystal-closure evidence is
  keyed to or re-scored for v5; see `docs/guide/melt-notices.md`.

- Refreshed the Hastie case-4 K pressure residual pins and derived gas-status
  estimates after same-reference gas seams closed. K residuals move by less
  than 3.6e-7 dex; the rounded notice ranges remain unchanged, and published
  melt-pack files remain byte-identical.

- Promoted Richet, Bottinga & Tequi (1984) measured liquid heat capacities
  for SiO2(l) and Na2O(l) to D066 v4 and redox 1.7.0. Default liquid Cp changes
  from 85.772 to 81.37 J mol^-1 K^-1 for SiO2 and from 104.6 to 100.6 J mol^-1 K^-1
  for Na2O; the largest reported activity move is +0.10460 dex for Na2O at
  1323 K. Load the previous melt and redox defaults from
  `imcc-sf04-d066-v3.json` and `openimcc-redox-v3.json`; pair the melt pack
  with `gas/condensate-sio2-na2o-janaf-legacy.csv` to restore its condensate
  rows.

- Added an identity-scoped crystal–melt vapour-product notice near measured
  Ca/Mg silicate melting points and updated the sodium-silicate low-temperature
  notice with Piacente–Matoušek and Richet–Bottinga–Téqui evidence. Solved values
  are unchanged; see `docs/guide/melt-notices.md` for gates and citations.

- Added source-bounded subsolidus equilibrium calculations for troilite,
  anhydrite, and crystalline anhydrous magnesium sulfate, with balanced
  stoichiometry, one driving-gas pressure, typed refusals, and no rate model.
- Added opt-in dilute-solute P2O5 activity using Suito-Inoue Eq. 14, with
  typed domain notices, separate Turkdogan comparison regressions, and
  gas-layer integration through the existing P2O5 parent channels.

- Added the opt-in sulfur capacity, species-split, and sulfide-liquid saturation
  estimate with calibrated-domain notices. See `docs/guide/sulfur.md` for equations,
  input behavior, and model limits.
- Added a `cao-sio2-activity-bias` melt notice for effectively binary
  CaO–SiO2 melts with x(CaO) in [0.42, 0.70] at 1873–1933 K. Moderate and
  strong severities cite the silica-activity evidence and apply only to the
  scored default D066 pack identity. Other packs inside that gate carry
  `cao-sio2-activity-bias-unscored`. Solved values are unchanged.
- Added a reported implied heat-capacity diagnostic with corrected calorimetry scoring, a CSV receipt, and a non-gating CI artifact.
- Added a reported crystal melting-point closure diagnostic with source-bounded fusion functions, pure-oxide controls, and a non-gating CI artifact.
- Added a reported liquid mixing-enthalpy diagnostic for silicate-liquid excess enthalpies and CMAS oxide-dissolution partial enthalpies, with source uncertainties and a non-gating CI artifact.
- Exposed source-bounded crystal saturation indices, liquidus brackets, and a typed liquid-only coexistence notice for Python callers.
- Added sourced Robie and Hemingway (1995) Fe/Ti crystal Gibbs nodes and typed notices listing unsupported composition parents and their input wt% for crystal SI and liquidus results.
- Rebuilt Fe/Ti crystal fusion nodes on the packaged liquid-parent and JANAF elemental-reference Gibbs scale, and included adjacent printed fayalite and hercynite crystal rows.

- Added TeO(g) with caller-supplied TeO2(l) activity, fitted from NUREG/CR-4308
  Table 30 Gibbs nodes and anchored to the primary 2005 TeO formation-enthalpy
  measurement. Te+(g) remains declined because its Burcat/Gurvich candidate
  misses the NIST Saha check; Se+, As+, Sb+, and U+ remain declined for lack of
  evaluated thermochemical functions.
- Added source-rated P2O5(l) and phosphorus gas channels through 3000 K,
  including JANAF PS(g), which also requires caller-supplied S2 activity.
- Included JANAF Cs-007 Cs- in the Cs C3 ion-share bound, screened JANAF B2(g)
  and Cs2(g) below the gas-share cutoff, and recorded the Ba/Sr dimer coverage
  audit and updated Wave 3 ion bounds.
- Added opt-in Au+, Au-, Hg+, Pd+, Pt+, and Pt- gas channels from JANAF and
  Burcat/Gurvich source rows. NIST Saha checks and C3 results are recorded in
  the element status table: Hg and Pd pass; Au and Pt exceed the share bound.
  No Ru, Rh, or Ir ion functions were found in the checked source rail.
- Added flagged, derived opt-in La+, Ce+, Pr+, Nd+, Sm+, Eu+, Gd+, Tb+, Dy+,
  Ho+, Er+, Tm+, Yb+, Lu+, Y+, U+, Ru+, Rh+, and Ir+ thermal functions from
  NIST ASD levels
  and first ionization energies. Promethium is omitted because the project has
  no Pm(g) neutral thermal function to use as the parent. C3 joint-share screens
  and source gaps are recorded per included element in the roadmap and provenance.
- Added a caller-visible melt notice for allowed temperatures below active
  association-row domains. It records the ΔrCp = 0 continuation, the declared
  domains of active rows below their lower bounds, and that the uncertainty
  band is unavailable.
- Flagged source-tabulated supercooled liquid branches below their recorded
  fusion markers and glass cells below their glass/liquid joins: FeO, TiO2,
  Na2O, WO3, BaO, SrO, ZrO2, Li2O, Cu2O, NbO2, Cr2O3, V2O3, MgO, and CaO.
- Added the runtime liquid-from-solid construction flag for K2O's JANAF
  K-012 reference.
- Unified oxygen-balance demand for every supplied gas parent and condensed
  parent C unless named in `imposed_parents`. Dict-only S2 and halogen calls
  now include their oxygen-carrying species in the demand.
- Added Ta(g), TaO(g), and TaO2(g) channels with caller-supplied Ta2O5(l)
  activity and fO2, fitted from the NIST-JANAF tables on their elemental
  reference states.
- Added NASA Glenn Be(g), BeO(g), Be2(g), Be2O(g), (BeO)2(g), (BeO)3(g), and
  (BeO)4(g) channels with caller-supplied BeO(l) activity and fO2. The liquid
  card starts at 2851 K and uses a labelled constant-Cp continuation below.
- Added Pankratz Bulletin 672 Tl(g) and Tl2O(g) channels with a caller-supplied
  Tl2O(l) activity and fO2. The liquid parent uses the printed 852 K melt
  branch through 1000 K and a labelled constant-Cp continuation above.
- Unified oxygen-balance demand for every supplied non-oxide gas parent and
  condensed parent unless named in `imposed_parents`. Dict-only S2 and halogen
  calls now include their oxygen-carrying species in the demand.
- Added Hg(g), Au(g), and Pd(g) channels with caller-supplied `a(Hg)`, `a(Au)`,
  and `a(Pd)` relative to each stable metal phase. Burcat gas and reference
  rows provide each element's paired functions; Au and Pd retain their crystal
  to liquid fit steps, while the Hg liquid continuation above 629.839 K is
  flagged. These monatomic metal gases carry no oxygen demand.
- Added Pt(g) and PtO2(g) with caller-supplied `a(Pt)` and stable Pt(cr)/Pt(l)
  reference phases. PtO2 has an `fO2` exponent of +1 and a flagged continuation
  above the Burcat card's 2000 K source limit.
- Added Pankratz Bulletin 672 Ru(g) with caller-supplied `a(Ru)` and stable
  Ru(cr)/Ru(l) reference phases, switching at 2607 K.
- Added Pankratz Bulletin 672 Rh(g) with caller-supplied `a(Rh)` and stable
  Rh(cr)/Rh(l) reference phases, switching at 2237 K. The gas continuation
  above 2000 K and liquid-parent continuation above 2500 K are flagged and
  banded.
- Added Burcat Ir(g) with caller-supplied `a(Ir)` and stable Ir(cr)/Ir(l)
  reference phases, switching at 2720 K.
- Added Burcat Os(g) with caller-supplied `a(Os)` relative to stable Os(cr);
  the source liquid branch begins above the 1200-3000 K runtime interval.
- Added Pankratz Bulletin 677 Re(g)/Re(cr) with caller-supplied `a(Re)` and a
  flagged held-Cp continuation above the 2000 K source limit; the Re(cr)
  reference extends down to 298 K for the measured Re2O7(g) intervals. Added a flagged
  Re2O7(g) construction with separate Smith measured-pressure and Battles
  equilibrium intervals, B677 Re2O7 condensed functions, a labelled held-Cp
  continuation above 1087 K, and propagated pressure-scatter/fit uncertainty.
  ReO3(g),
  OsO4(g), and OsO3(g) remain declined because the required temperature-
  dependent pressure/equilibrium or gas Gibbs/Cp functions are unavailable.
- Added caller-supplied Br2, I2, Cl2, and F2 gas-parent inputs with elemental
  and Na/K halide gas channels on the JANAF 1-bar standard state. Alkali-halide
  pressures use the caller's Na2O(l) or K2O(l) activity; NaI channels pair
  NASA gas functions with JANAF partners.
- Added alkaline-earth monohalide, dihalide, and available dimer gas channels
  for Ca, Mg, Sr, and Ba, plus Li, Rb, and Cs monohalides and dimers where
  existing liquid oxide parents are available. Mixed NASA/JANAF channels carry
  a computed parent-scale inconsistency band.
- Added H2, graphite C, and N2 gas families with caller-supplied elemental
  reservoirs, plus conditional HCl, HF, HBr, and HI channels when both H2 and
  the matching diatomic halogen activity are supplied. Added imposed gas
  reservoirs to oxygen-balance calculations; their pressures remain reported
  while their oxygen flux is excluded from the melt-derived balance.
- Cl−/F− dissolution and Br− dissolution remain outside the gas-parent
  implementation.
- Added optional Tb, Dy, Ho, Er, Tm, Yb, and Lu element and monoxide gas
  channels with caller-supplied E2O3(l) activities. Konings Tables 42, 88, and
  89 supply the gas and parent functions. Printed liquid Cp branches are
  flagged below fusion; the distinct polymorph chains and solid transitions
  are retained, and Yb2+ melt speciation is not modeled.
- Aligned the TSIV Table 2026 NiO 298.15 K enthalpy and entropy anchors with the
  tabulated function row (6.720 kJ/mol, 37.820 J/(mol K)); the same page's
  constants table prints 6.736 and 37.89, a source-internal difference; regenerated optional NiO(l) coefficients,
  which change by approximately 16 J/mol, and refreshed the derived Ni ion
  status estimates. Corrected the Pankratz Se(g) locator to printed page 367.
- Added optional La(g) and LaO(g) channels with caller-supplied La2O3(l)
  activity. Konings Part 1 Table 42 and Part 2 Tables 88–89 supply the gas and
  phase-chain functions; the printed constant-Cp liquid branch is flagged as
  supercooled below its 2577 K fusion marker.
- Added optional Ce, CeO, CeO2, Pr, PrO, Nd, and NdO channels with caller-supplied
  liquid parent activities. Konings Tables 42, 88, and 89 provide the elemental,
  oxide-gas, and sesquioxide functions. CeO2(g) uses CeO2(l), the same-oxidation-
  state liquid in Table 88; PrO2 and PrO1.833 remain crystal-only because they
  decompose and have no liquid parent. Supercooled liquid branches are flagged.
- Added optional Sm(g) and SmO(g) channels with caller-supplied Sm2O3(l)
  activity. Konings Part 1 Table 42 and Part 2 Tables 88–89 supply the gas and
  phase-chain functions; the complete B-form anchor is used because the C-form
  entropy is not tabulated, and the printed liquid branch is flagged as
  supercooled below 2613 K.
- Added optional Eu(g), EuO(g), Gd(g), and GdO(g) channels with caller-supplied
  sesquioxide liquid activities. Eu2O3 uses its printed C-to-B step; the EuO
  and Eu3O4 records remain crystal-only, and the oxide-parent convention does
  not represent Eu2+ melt speciation. Gd's C branch ends at its 1473 K
  transition and its unanchored B Cp function continues above that point.
- Added optional Hf(g) with caller-supplied HfO2(l) activity and opt-in Hf+
  and Hf- JANAF rows. Pankratz Bulletin 672 p. 188 supplies HfO2(cr), extended
  by the labelled constant-Cp rule and used in the tier-4 liquid construction.
  Hong et al. (2018) supplies the measured HfO2 fusion enthalpy and melting point.
  The Hf gas/parent source-scale difference is banded; no HfO(g) or HfO2(g)
  table was found in the checked compilations.
- Added optional Th, ThO, and ThO2 channels with caller-supplied ThO2(l)
  activity. Pankratz Bulletin 672 supplies the gas rows and ThO2 crystal;
  the liquid standard is a flagged tier-4 construction using the reviewed
  fusion inputs and continued crystal heat capacity. The opt-in Th+ row uses
  the Burcat card based on Gurvich (1992); its NIST ASD Saha source offset is
  recorded and banded in provenance.
- Added optional Sc, ScO, ScO2, U, UO, UO2, and UO3 channels with caller-supplied
  Sc2O3(l) and UO2(l) activities, plus opt-in Sc+. NASA Glenn cards supply both
  gas and liquid functions. Sc2O3(l) is fitted directly from its liquid card
  above 2762 K and uses labelled constant-Cp continuation below it; UO2(l) uses
  the labelled continuation from its 3123 K liquid card throughout 1200–3000 K.
  The Sc2O3 liquid branch differs from Bulletin 672 by its apparent-G difference,
  including both formation anchors; the 13.792 kJ/mol fusion-enthalpy gap (140.792 kJ/mol
  from Bulletin 672 versus 126.999 kJ/mol from the NASA cards) is recorded separately,
  not as a Gibbs band. The NASA liquid-versus-crystal apparent-G separation is recorded
  as a comparison. U(g)'s apparent-G gap
  against Bulletin 672 is disclosed from both source records. No evaluated U+ thermo
  function was located.
- Added computed source-gap disclosures for the Na2O(g) parent and gas anchors
  and the K2O(g) gas anchor. The compilation-pair check now uses each runtime
  liquid parent and records the remaining named exceptions with reasons.
- Added optional Ba, Sr, and Zr gas channels with caller-supplied BaO(l),
  SrO(l), and ZrO2(l) activities, plus opt-in Ba+, Sr+, Zr+, and JANAF Zr-.
  JANAF supplies the gas and liquid branches; the three liquid fits reproduce
  their printed nodes within the 10 J/mol gate. Ba-035's glass cells below
  1600.010 K and printed supercooled-liquid cells from 1700 through 2200 K are
  retained. NASA comparisons are
  recorded on G_app, including the ZrO(g) disagreement; JANAF remains selected.
- Added optional Mo, MoO, MoO2, MoO3, and (MoO3)2–5 gas channels with
  caller-supplied MoO3(l) activity, plus opt-in Mo+ and Mo−. JANAF supplies the
  monomers, ions, and parent liquid through 2000 K; NASA Glenn supplies the
  oxide clusters JANAF does not list. The MoO3(l) continuation above 2000 K is
  labelled and is not source data.
- Added optional W, WO, WO2, WO3, (WO3)2–5, and W3O8 gas channels with
  caller-supplied WO3(l) activity, plus opt-in W+ and W−. JANAF supplies the
  measured gas and liquid rows except (WO3)5, which uses NASA Glenn. O-066's
  printed supercooled liquid cells below its 1745 K marker are retained as
  source data.
- Disclosed the NASA-cluster/JANAF-parent card-G scale gaps in provenance
  bands per cluster formula. NG-1701 and NG-2013 liquid comparisons report the
  fitter's card-G value separately from the header-anchored comparison; the
  JANAF MoO3(l) and WO3(l) parents remain selected. The MoO3(l) held-Cp
  continuation now carries the existing continuation envelope.
- Added Mo+ and W+ to the NIST-level Saha audit, and Mo− and W− to the
  NIST-affinity attachment audit. Measured JANAF source offsets are pinned in
  tests and recorded in provenance.
- Added optional Ag(g) with caller-supplied Ag2O(l) activity and opt-in Ag+ and Ag-.
  NASA Glenn supplies the atomic and cation cards; Bulletin 672's independent
  Ag(g) row is compared by apparent Gibbs energy through 2000 K. Ag2O(l) is a
  flagged tier-4 construction from the crystal table, which marks decomposition
  near 500 K and provides no liquid function. Its construction band extends the
  +800 K-calibrated tier-3 slope about 1500–2500 K past that decomposition
  region. The oxide-parent convention does
  not represent silver dissolved as metal in reduced melts; Ag2(g) and AgO(g)
  had no source table in the checked records.
- Added optional Sb, Sb2, Sb4, SbO, and Sb4O6 gas channels with caller-supplied
  Sb2O3(l) activity. Bulletin 672 supplies Sb, Sb2, Sb4, and Sb4O6; Kelley
  Bulletin 584 heat/entropy increments plus the NBS Table 21 anchor and Sohn
  et al. reaction function supply SbO. NUREG Table 12's SbO curve conflicts by
  132.0-149.4 kJ/mol and is retained as a non-statistical disagreement band;
  its underlying reference 289 is unidentified. SbO has a labelled constant-Cp
  continuation above 2000 K. The tier-4 hypothetical liquid parent remains
  flagged because the fusion enthalpy and liquid function are unavailable.
  Sb+ remains declined because no evaluated thermal function was located in
  JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV/IVTAN, NIST WebBook,
  OECD/NEA, or Burcat.
- Added optional As, As2, As4, and As4O6 gas channels with caller-supplied
  As2O3(l) activity. Pankratz Bulletin 672 supplies the gas channels and the
  As2O3 crystal function. As2O3(l) is a flagged tier-4 construction using the
  repository's tier-3 liquid_from_solid estimate and leave-one-out band.
  As(g), As2(g), and As4(g) continue by constant Cp above 1200 K; As4O6(g)
  continues above 1000 K. The NBS tables provide an AsO(g) 298.15 K anchor but
  no evaluated temperature-dependent function; no AsO(g) function was located
  in JANAF, NASA Glenn/CEA, Pankratz 672/677/696, TSIV/IVTAN, NIST WebBook,
  OECD/NEA, or Burcat. As+ remains declined across the same evaluated routes.
- Added optional Se, Se2, SeO, and SeO2 gas channels with caller-supplied SeO2(l)
  activity. Pankratz Bulletin 672 supplies the gas rows. SeO2(l) is a flagged
  tier-4 construction using the OECD/NEA reviewed fusion inputs and the
  documented crystal-Cp carry-over estimate; its crystal Cp equation extends
  above the printed 602 K range. The Se2 entropy transcription was checked
  against the published Cp equation. SeO(g) uses the Bulletin 672 gas table.
  A second Se+ search found only ionization/appearance data on NIST WebBook;
  JANAF has no selenium table, and no evaluated temperature-dependent Se+
  function was located in NASA Glenn/CEA, Pankratz 672/677/696, TSIV/IVTAN,
  OECD/NEA, or Burcat. SeO2(g)'s 1000–1500 K nodes are transcribed from the
  printed reaction table.
- Added optional Te, Te2, and TeO2 gas channels with caller-supplied TeO2(l)
  activity. Pankratz Bulletin 672 supplies the selected rows; the TeO2(l)
  liquid branch is fitted through its printed nodes, with a flagged, banded
  constant-Cp continuation above them. TeO(g) and Te+(g) had no source in the
  checked Bulletin 672, JANAF, NASA Glenn/CEA, NIST WebBook, or Gurvich/IVTAN
  routes.
- Refit the elemental iron reference functions directly to the JANAF phase
  tables. The earlier Fe(l) row carried a 76–79 J/mol fusion-anchor offset,
  and the earlier single-polynomial Fe(cr) row missed its delta-phase source
  nodes by −63 to +77 J/mol; the direct fits remove the anchor correction
  and retain a 2.345 J/mol Fe(cr)/Fe(l)
  seam, within the 10 J/mol fit gate. Fe(cr) now separates alpha, gamma, and
  delta at 1184 and 1665 K, with an additional 900 K alpha fit split for the
  source-node residual gate. The recorded Fe reference bands are fit/seam
  residuals, not thermochemical accuracy estimates.

  Closed Fe-only inventory `{Fe: 1, O: 1}` changes from the prior pack are:

  | T (K) | Δλ | Δmetal (mol) | ΔFeO (mol) | ΔFeO1.5 (mol) |
  |---:|---:|---:|---:|---:|
  | 1700 | -0.008884 | -1.9345e-5 | +5.8036e-5 | -3.8690e-5 |
  | 2200 | +0.008404 | +2.6463e-5 | -7.9388e-5 | +5.2925e-5 |
  | 3000 | +0.006080 | +3.6994e-5 | -1.1098e-4 | +7.3987e-5 |

  At imposed `λ = -4`, the Fe-only species and metal outputs are unchanged at
  these temperatures. The FeO(l) reaction row has Δln K′ values +0.004482,
  -0.004258, and -0.003122 at 1700, 2200, and 3000 K; its largest absolute
  change is 0.004482 at 1700 K.

  For the basalt cation inventory used by the redox regression fixture, the
  closed oxygen inventory is 0.050 mol below the parent-oxide oxygen total.
  The imposed comparison fixes λ to the prior-pack closed result at each
  temperature. Changes are:

  | T (K) | Mode | Δλ | Δmetal (mol) | ΔFeO (mol) | ΔFeO1.5 (mol) | ΔO (mol) |
  |---:|---|---:|---:|---:|---:|---:|
  | 1700 | closed | -0.008952 | -4.7777e-7 | +1.4333e-6 | -9.5555e-7 | — |
  | 1700 | imposed | 0 | -0.0011766 | +0.0011743 | +2.2570e-6 | +0.0011777 |
  | 2200 | closed | +0.008486 | +1.2012e-6 | -3.6035e-6 | +2.4023e-6 | — |
  | 2200 | imposed | 0 | +0.0012060 | -0.0012000 | -5.9622e-6 | -0.0012090 |

  Across the default redox test fixtures, the largest absolute change in
  log10 fO2 is 0.012012 at 3000 K in a closed manganese-bearing case. Its
  reaction evidence domain is unchanged, so the result remains flagged as an
  extrapolation. All reaction evidence domains are unchanged.

- Added the Mn evaporation channel with caller-supplied MnO activity. Mn(g) and
  Mn+(g) use JANAF; MnO(g) uses IVTAN Table 1436. MnO(l) is generated from the
  same `liquid_from_solid` construction and input record as the redox pack,
  using the TSIV Table 1435 crystal function and measured 2120 ± 20 K melting
  temperature. Its 1673–2000 K supercooled runtime band carries the tier-3
  fusion-input uncertainty; the fitted Gibbs residual is 0.186 J/mol. Mn+
  remains opt-in, and existing coefficients and default gas results are
  unchanged.

- Added optional Zn, Cd and Bi gas channels with caller-supplied ZnO, CdO and
  Bi2O3 activities. JANAF Zn(g), Zn+(g) and Zn-(g) remain selected; source
  G_app comparisons are recorded for the NASA Zn and Zn+ cards. The JANAF
  catalogue has no Cd table, so NASA Glenn supplies Cd(g) and Cd+. Published
  tables supply ZnO(g), Bi(g), Bi2(g), BiO(g) and estimated CdO(g). ZnO(l) and
  CdO(l) are flagged tier-4 `liquid_from_solid` constructions with fitted
  crystal-Cp extensions and measured input bands; Bi2O3(l) uses its printed
  Pankratz liquid branch and a flagged constant-Cp upper continuation. Added
  opt-in Zn+, Zn-, Cd+ and Bi+ channels. All new condensate fits pass the
  10 J/mol source-node gate, the computed C3 ion shares remain below 1e-4, and
  default gas results and existing coefficient rows are unchanged. Source
  hashes, locators, G_app differences, bands and residuals are in the
  provenance ledger.

- Refit the seven JANAF constant-Cp liquid continuations with Cp-constrained
  polynomials. Cr2O3 and SiO2 use two continuation segments; Al2O3, MgO and CaO
  use three. Across all segments, the largest Gibbs residual is 1.618 J/mol,
  the largest Cp deviation is 1.043 J/(mol K), and the largest seam mismatch is
  4.322 J/mol in G and 0.194 J/(mol K) in S. The high-temperature source fits
  and all other condensate rows are unchanged.
  The maximum old-to-new parent Gibbs differences and their largest
  per-metal-atom pressure equivalents are:

  | Parent | Max absolute ΔG (J/mol) | Max absolute Δlog10 p per metal atom |
  |---|---:|---:|
  | TiO2(l) | 1.102 | 0.0000464 |
  | Cr2O3(l) | 2.757 | 0.0000551 |
  | V2O3(l) | 1.376 | 0.0000266 |
  | SiO2(l) | 0.868 | 0.0000361 |
  | Al2O3(l) | 36.748 | 0.0006082 |
  | MgO(l) | 5.670 | 0.0002029 |
  | CaO(l) | 2.949 | 0.0001094 |

  At fixed caller activities and oxygen fugacity, each gas channel using a
  parent has `Δlog10(p) / n_metal = (G_new − G_old) / (n_parent_metal R T ln 10)`.
  Values below are signed `log10(p_new/p_old)` per metal atom; they apply to
  Ti/TiO/TiO2, Cr/CrO/CrO2/CrO3, V/VO/VO2, Si/SiO/SiO2/Si2/Si3,
  Al/AlO/AlO2/Al2O/Al2O2/Al2, Mg/MgO, and Ca/CaO, grouped by parent. A zero
  means the continuation is no longer selected at that temperature.

  | Parent | 1200 K | 1400 K | 1600 K | 1933 K |
  |---|---:|---:|---:|---:|
  | TiO2(l) | −0.00000083 | −0.00000302 | 0 | 0 |
  | Cr2O3(l) | −0.00001039 | −0.00002865 | +0.00002679 | 0 |
  | V2O3(l) | −0.00001083 | +0.00002319 | −0.00001298 | 0 |
  | SiO2(l) | −0.00000421 | −0.00002088 | +0.00001794 | 0 |
  | Al2O3(l) | −0.00040938 | +0.00031001 | −0.00038286 | +0.00026990 |
  | MgO(l) | −0.00008941 | +0.00000598 | −0.00009668 | +0.00005784 |
  | CaO(l) | −0.00004768 | +0.00000201 | −0.00005056 | +0.00002944 |

  Default oxygen-balance numeric and result digests were re-pinned for cases
  0–31, 33, 36–37, 39–42 and 45–49 because those cases select a changed parent
  continuation. Cases 32, 34–35, 38 and 43–44 retain their pins because they
  select unchanged high-temperature rows. The published-pack digests are
  unchanged. The derived AlO2−/AlO pressure-ratio pin at 2100 K and
  fO2 = 1e-12 was updated from 5.051482184349738 to 5.051477362451509 as the
  Al2O3 continuation changes the default parent Gibbs energy. The derived C3
  status pins that moved are:

  | Status value | Old | New |
  |---|---:|---:|
  | Si isolated bound | 635.770885325284 | 635.773963217761 |
  | Ca isolated bound | 12.157887783887084 | 12.158555162056784 |
  | Al isolated bound | 30240.015809492263 | 30254.271715108043 |
  | Ti isolated bound | 143063233.9706761 | 143063370.34002876 |
  | Cr isolated bound | 0.0675715822588812 | 0.0675723903092475 |
  | V isolated bound | 244.3406917318666 | 244.34373945658453 |
  | Ti, V, Nb electron pressure | 4.969104777497582e-06 | 4.96912101530768e-06 |

- Added optional Ga, Ge, B and In gas channels with caller-supplied Ga2O3,
  GeO2, B2O3 and In2O3 parent activities. JANAF remains selected where it has
  tables, including the directly fitted B2O3 liquid branch; NASA CEA supplies
  the remaining gas and liquid functions. Labelled constant-Cp continuations
  extend the Ga2O3, GeO2 and In2O3 parents to 1200 K. Added Ga+, Ge+ and B+,
  Ga−, B−, BO− and BO2− to opt-in charge closure. Source Gibbs comparisons,
  row hashes, locators and fit residuals are recorded in the provenance
  ledger. Direct NASA parent-liquid fits pass the 10 J/mol source-node gate;
  continuation fit residuals are recorded separately.
  Activities remain caller-supplied, and default gas outputs are unchanged.
  The source-based ion screen passes for Ga and Ge; B exceeds the C3 threshold.
  The published NASA In+ card gives an anomalously low formation enthalpy and
  fails C3 unchanged; its source function is retained without adjustment.
- Added optional Cs, Cu and Sn gas channels with caller-supplied Cs2O(l),
  Cu2O(l) and SnO(l) activities, source-fitted 1200–3000 K rows, and opt-in
  Cs+, Sn+, Cs2O+, Cs− and Cu− channels. JANAF liquid cells are used for
  Cu2O(l) through 2000 K, with a NASA H/S-increment tail; NASA liquid cards
  supply Cs2O(l) and SnO(l), with a labelled SnO constant-Cp continuation from
  1250 K to 1200 K. SnO is selected over the later-starting SnO2(l) card.
  Cs exceeds the recorded C3 ion-share limit at the caller activity screen;
  Cu and Sn remain below it. Default neutral results and existing coefficient
  rows are unchanged.
  The published NASA In+ card is declined after its fitted Kion/Saha ratios
  are 1.510e28 at 1500 K and 9.143e16 at 2500 K. The source card is retained
  without adjustment, and neutral In channels remain available.
  Cu− is available on the opt-in ion path: corrected attachment-Saha ratios
  against [NIST's 1.23578 eV copper affinity](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7440508&Mask=1020) are 0.941424 and 0.958988 at
  1500 and 2500 K, consistent with the older Cu-007 evaluation within 10%.
  Cu+ remains declined because the JANAF Cu-006 entropy gives fitted/Saha
  ratios of 1666.15 and 1656.61 at those temperatures.
- Switched default SiO2(l), Al2O3(l), MgO(l), and CaO(l) parent rows to the
  generated JANAF fits and labelled constant-Cp liquid continuations through
  1200 K. The former LAM1987 default rows, including SiO2(cr), are preserved
  in the opt-in `sf04-published` pack. Published-SF04 reference tests now use
  that pack. Retired `gas-janaf-parent-liquids-research` because it would
  duplicate the new default. The melt activities and FC87/SF04 complex log K
  coefficients are unchanged; the gas reaction code computes K from the
  active parent Gibbs row. The unchanged melt constants have not been jointly
  assessed against this particular JANAF parent dataset.
- Measured default SF04 comparison values and per-metal vapor-pressure shifts
  are recorded below under “Changes that can break callers.” They are report
  values and do not tighten the existing test gates.

- The default SiO2(l) parent now covers 1200–3000 K, but Si2(g) and Si3(g)
  still begin at 1500 K; Al2(g) also begins at 1500 K. Si and Al therefore
  remain C4 gas-partial. Mg and Ca now have C4 coverage and move to `complete`.
  SiO2(cr) has no gas-reaction consumer, but the public `species_thermo` solid
  phase query uses the row, so it remains in both default and compatibility
  tables. Gas reactions continue to use liquid SiO2. JANAF has K2O(cr) but no
  K2O(l) table; the default K2O(l) row is constructed from the K-012 crystal,
  while `sf04-published` retains LAM1984.
- Added optional Li, Rb and Pb gas channels with caller-supplied Li2O(l),
  Rb2O(l) and PbO(l) activities. NIST-JANAF rows are preferred, with NASA
  Glenn cards used for Rb oxides and the PbO high-temperature tail. Li2O(l)
  is fitted on the printed JANAF liquid-branch cells from 700 K and served
  from 1200 K. Added Li+, Rb+, Pb+, Li-, LiO-, Rb- and Pb- to opt-in ion
  closure. Activities remain caller-supplied; openimcc has no
  trace-element activity model. Source disagreements, fits and coverage screens
  are recorded in provenance and the roadmap.
- Vendored the NIST-JANAF crystal tables Al-096 (corundum), Ca-027 (CaO) and
  O-035 (high cristobalite) as reference solids for converting oxide
  activities between solid and liquid standard states. They are not runtime
  inputs; a test checks the fusion Gibbs energies they give against the
  vendored liquid tables.
- Added generated, labelled constant-Cp supercooled-liquid intervals for the
  default JANAF-fitted TiO2(l), Cr2O3(l), and V2O3(l) rows. Added matching
  intervals for the JANAF-fitted MgO(l), CaO(l), Al2O3(l), and SiO2(l) rows
  initially in the opt-in research pack. The latest entry above moves those
  four parent rows into the default. Continuation use is visible in gas domain
  flags; the README and provenance record residuals, illustrative Cp
  sensitivity, and interval seams.
- Refit the default V2O3(l) high interval from the 1700–2300 K and 2500–3000 K
  liquid nodes only and extend its generated constant-Cp continuation through
  1700 K. The high interval is selected at the shared boundary; V gas results
  change over 1500–<1700 K and at fit-residual scale from 1700 K onward. The
  then-current research pack used these same generated V2O3(l) rows, so its V
  results changed too.
- Added opt-in JANAF-fitted Na+, K+, Ca+, electron and negative-ion gas
  channels, including O2−, AlO2−, KO−, Cr−, V− and Nb−, with melt-buffered
  electroneutrality. Neutral defaults remain unchanged. The completeness screen
  now uses fitted channels for Na, K and Ca; Na and K move to
  `complete-except-ions`, while Ca was then gas-partial because its parent row
  started at 2900 K. The former research pack included the default gas table
  and supported ion evaluation before it was retired above.
- Replaced the corrected LH84 Na2O(l) parent with the JANAF Na-013 fit. Added its supercooled-liquid interval, moved Na into the
  JANAF-fitted condensate and C4 gates, and re-pinned Na-sensitive SF04,
  quickstart, species-set, and oxygen-balance results. Recovered the intact
  1500 K JANAF thermal cells for both Na2O(l) fits and re-pinned Na-bearing
  outputs to the resulting node-anchored fit.
- Added fitted optional JANAF phosphorus and sulfur gas rows. Sulfur channels
  accept caller-supplied S2 fugacity. No public evaluated P2O5(l) G(T) function
  was found; JANAF lists P4O10(cr) only, so P channels need an external,
  source-rated P2O5(l) standard state. Default outputs stay fixed.
- Exported `species_thermo` for row-level Cp, S, apparent enthalpy and Gibbs
  energy, plus `default_gas_channels` for stable access to channel selection.
  Added JANAF in-interval fidelity gates, pinned the remaining LAM/JANAF
  parent-liquid source differences, and proved the prior Na2O(l) and Al2O3(l)
  rows fail their source gates.
- The interim Na2O(l) correction replaced a prior NaO2(l) row copy with LH84;
  the default now uses JANAF Na-013. Corrected
  Al2O3(l)'s anchor to the LH87 solid 298 K value, removing the fusion
  enthalpy that had been counted twice. Updated gas comparison results.
- Documented that the default v4 pack's 38 `T_domain_K` intervals are
  1700–3000 K run limits, not accuracy certificates; 34 rows carry the
  2500–3500 K paper interval and none has an accuracy band.
- Extended element completeness screening to 1200–3000 K, recomputed C2/C3
  maxima, and recorded C4 gaps in gas and parent-liquid coverage below 1500 K.
- Added 500–1500 K interval 2 rows for Na2O(g) and K2O(g), using LH84
  formation/entropy anchors with piecewise NASA Glenn heat-capacity functions;
  added a 1200–1500 K NbO2(l) interval while preserving its existing row.
- Recorded the JANAF glass-branch limits for TiO2(l) and V2O3(l). Their parent
  liquid intervals now include labelled constant-Cp continuations; Ti and V
  retain C4 gaps because their gas rows begin at 1500 K.
- Below every declared gas interval, extrapolate from the lowest interval rather than the first row in file order.
- Made Na2O and K2O gas channels optional when alternate tables lack their rows, and report each skipped channel.
- Added a second JANAF-fitted Shomate interval for the battery gas species over
  500–1500 K. It uses at least ten complete 100 K JANAF nodes per species,
  preserves the existing interval 1 rows, and selects interval 1 at 1500 K.
- Added opt-in research pack `gas-janaf-parent-liquids-research` with JANAF-fitted
  SiO2(l), Al2O3(l), MgO(l) and CaO(l) rows. At that time the LAM1987 rows
  remained the default; the first entry above records the later default switch
  and retirement of this pack.
- Added JANAF-fitted Al2, Si2, and Si3 gas channels after a magnitude screen at
  melt temperature; their parent-reaction stoichiometry and source
  residuals are covered by the gas-layer tests and provenance ledger.
- Added JANAF-fitted Cr, CrO, CrO2, and CrO3 gas channels with a fitted Cr2O3(l)
  parent. Cr2O3 is caller-supplied because it is outside the IMCC melt basis;
  the parent uses its liquid branch from 1900 K, with lower temperatures
  flagged or refused; transition-marked Cr-015 nodes are omitted rather than
  assigned a phase branch. Cr(g) is fitted over the complete Cr-005 rows from
  1500-2900 K; JANAF's 3000 K row is parse-ambiguous after the element
  reference switches at the 2952 K boiling point.
- Added JANAF-fitted V, VO, VO2, Nb, NbO and NbO2 gas channels with fitted
  caller-supplied V2O3(l) and NbO2(l) parents. Transition-marked liquid nodes
  are omitted rather than assigned a phase branch; candidate liquid records
  remain vendored for source and transition coverage evidence.
- Wired the Ni and Co channels to public TSIV liquid parents. NiO(l) and CoO(l)
  use their estimated phase-paired functions from Volume IV Tables 2026 and
  1334, with labelled liquid-function continuations below their 2228 K and
  2090 K source limits. Added optional NiO(g) from the tier-2 NASA Glenn card
  with a measured Bulletin 672 disagreement band, and CoO(g) from TSIV Table
  1335 (accuracy class 4-F). Opt-in Ni+/Ni− and Co+/Co− use JANAF; parent
  activities are supplied by callers.
- Added Na2O(g) and K2O(g) channels from the NIST evaluation using LH84
  formation anchors (entropy converted from LH84's 1 atm standard state to
  1 bar) and NASA/Gurvich heat-capacity shapes; the roughly
  15 kJ/mol LH84-vs-NASA/Gurvich disagreement remains an open certification
  item.
- Added JANAF-derived gas tables with tracked provenance and fit checks.
- Scored the bench `partial_pressure` observable through the analytical gas
  layer, including the bar-to-Pa conversion.
- Added non-finite input guards with typed refusals.
- Raised kernel and model test coverage to 99%.
- Documented the datapack format and loader checks.
- Added the independent Schaefer & Fegley (2004) published reference and
  comparison tests.
- Narrowed the data licence to what the project can license.
  Documented the Schaefer & Fegley (2004) DOI erratum: the wrong DOI
  sits in the hash-verified SF04 core that both shipped packs carry, so
  that core is left unchanged. Re-issued the ext-v4 research pack as
  `1.0.2-ext-sp-2` with its private working paths removed; its core and
  rows are unchanged. Retired the ext-v1 to ext-v3 packs, which could not
  be loaded, and added a test that loads every shipped pack.
- Results are flagged instead of refused when they fall outside what the
  model covers: the species-coverage edge on the acid-sink ratio, a
  temperature outside the source paper's demonstrated window, and a
  notice on Na- and K-bearing results about the known low alkali bias.
- The bench reports by slice (dataset, observable, standard state)
  instead of one RMSE across incompatible standard states, and names
  every extrapolation or envelope override. The text report still prints
  the arithmetic total, labelled as not an accuracy figure.
- `evaluate_gas` returns `ImccGasResult`: partial pressures in bar with
  per-species domain flags and provenance classes. It predicts and flags
  outside the tables' temperature bands by default;
  `allow_extrapolation=False` refuses instead.
- Pinned the accuracy contract against the published SF04 reference as
  signed median residuals, and made the test suite fail on any warning.
- Added a quickstart, and a test that runs every documented Python and
  shell command and checks its output. The pip install commands are
  text-checked against the package extras, not run.
- Stated the Na species-set sensitivity jointly: removing every
  Na-bearing complex overshoots the SF04 Table 9 Na miss, so the
  single-family shifts do not add.
- Added CONTRIBUTING, with the provenance rule for proposing a datapack
  row.
- Added the Ti(g), TiO(g) and TiO2(g) gas channels of the TiO2 parent.
  Their Shomate rows are fitted from NIST-JANAF Ti-006, O-022 and O-046
  over 1500-3000 K the same way as the existing rows (max residual
  0.88-1.20 J/mol). The missing piece was the parent, not only the gas
  side: a TiO2(l) condensate row is now fitted from the JANAF liquid table
  O-044 over the same interval (max residual 6.9 J/mol, 1.6e-4 dex; the
  1500-2130 K part of that interval is JANAF's supercooled liquid). The
  generator in `tools/build_gas_tables.py` builds both and leaves every
  transcribed condensate row untouched. The Ti channels appear in a
  default `evaluate_gas` call when they are available: TiO2 is among
  `parent_oxides` and the active tables carry the Ti gas rows and the
  TiO2(l) row. Under `OPENIMCC_VAPOROCK_ROOT` (no TiO2(l) row) or with a
  `parent_oxides` list without TiO2, a default call returns the same 22
  channels as before; naming a Ti channel there refuses with
  `ImccGasSpeciesNotFoundError`. `IMCC_GAS_UNAVAILABLE_SPECIES` no
  longer lists Ti, TiO or TiO2. Every pre-existing channel's pressures,
  flags and provenance are unchanged bit for bit. The one TiO2 point in
  the Schaefer & Fegley (2004) reference (Allende B1 CAI, 2375 K) is now
  comparable, at +0.382 dex.
- A `parent_oxides` list that omits a parent no longer raises `KeyError`
  in `evaluate_gas`: a default call skips that parent's channels, and an
  explicitly requested one refuses with `ImccGasSpeciesNotFoundError`.

### Changes that can break callers

- Benchmark standard states, gas compilation classes, and migration evidence use exact controlled vocabularies; unlisted values use each classifier's conservative class (`unspecified`, `other`, `none`, `fit_only`, or `held_out_or_candidate`).
- Malformed-pack research-overlay fallback is limited to the listed datapack version/model pairs; unknown pairs are rejected.
- Unsupported observable points retain `unsupported_observable` attribution and carry a concurrent melt refusal as a secondary notice.
- Gas provenance for mixed-parent channels now follows the least-authoritative
  active parent row; equilibrium pressures are unchanged.
- Ion and electron provenance now follows the least-authoritative ionization,
  neutral-parent, and charge-balance contributors. In the default tables this
  changes `e-`, `K+`, `K-`, and `KO-` to `estimated_systematic`; these are the
  only ion labels changed at 1200, 2000, and 3000 K. Pressures are unchanged.
- Conflicting oxygen inputs now refuse only reactions that depend on oxygen.
  Troilite proceeds with a supplied S₂ pressure and reports missing S₂ when it
  is absent.
- `load_activity_fragment()` now returns an independent deep copy, so caller
  mutations do not alter cached data or later loads.
- Weighted oxygen transport closure uses its original relative criterion and
  refuses near-equilibrium closures below float64 pressure resolution with an
  explicit diagnostic. The generic oxygen solver refuses unresolved
  sub-resolution flux scales and negative or non-finite aggregate scales.
- `crystal_closure()` rows and CSV output add `fusion_anchor_used_in_fit` to
  identify comparisons that reuse a fitted fusion anchor. The SF04 benchmark
  aggregate now reports 278 evidence residuals with RMSE `0.39421436539170723`
  dex; 36 O2 pin identities are excluded because their reference pressure is
  the engine input.
- Added the caller-visible `cao-tio2-activity-bias` notice and its
  `-unscored` identity-scoped form for effectively binary CaO–TiO₂ melts in
  the evidenced 2100–2315 K range. Both are included in the typed validity
  notice path; solved activities are unchanged. A two-associate refit was
  tried and not adopted pending independent data.
- Omitting `total_pressure_bar` from `evaluate_sulfur()` now identifies the
  1-bar calculation as assumed and marks pressure-calibration validity as
  dependent on the undeclared pressure. The echoed pressure value and solved
  numbers are unchanged; explicit pressure inputs keep their prior behavior.
- Trace activity estimates now carry review-gamma, redox, and helper
  calibration axes and limitations into melt labels and gas channel flags.
  P2O5 helper validity depends on the unverified MgO-saturation condition and
  reports out-of-domain when its existing checks identify a failed condition.
  Missing redox models and associations, unknown pressure or oxygen checks,
  and unsupported helper components are reported as dependencies; failed
  checks retain their named axes, while descriptive limitations affect no
  validity bit. Passing Ni and Co checks remain source-grounded. Manganese
  redox messages appear once in melt labels. `ImccGasSaturationResult` now
  exposes the evaluated gas channels' `provenance_class` map. Callers matching
  exact flag strings or saturation result fields should account for these
  additions.
- Wood & Wade (2013) W, Pb, and Cu review-γ activities now use the source's
  single-cation oxide mole fractions. In Al- or alkali-bearing melts, those
  source activities change from the former formula-unit values by the
  composition-dependent `N_f/N_c` factor; the source γ values are unchanged.
  Since openimcc reports Cu₂O from two CuO₀.₅ units, its Cu₂O parent activity
  changes by `(N_f/N_c)^2`.
- Trace-aware `evaluate_gas(..., composition_wt_pct=...)` now validates a
  composition even when it has no positive major oxide. Trace-only inputs that
  exceed the melt trace limits, such as 100 wt% Cr₂O₃, raise
  `ImccTraceLimitExceededError` instead of returning gas pressures.
- `evaluate_redox(..., melt_pack=...)` now raises
  `ImccUnprovenDatapackError` when a loaded wrapper contains an unbound raw
  melt datapack.
- Basic-monoxide and amphoteric trace bounds now use the strict mass-balance
  bound when the calibration melt and oxygen conditions are not evidenced.
  `evaluate()` has no fO2 input, so these cases carry a `DEPENDS` flag and use
  the 0.01 dex cap; rows beyond that cap keep the existing activity refusal.
  Envelope identifiers now include the `v3` calibration revision.
- Ni, Co, P2O5 and sulfur helper estimates now report failed declared checks
  as out-of-domain and unknown checks as `depends_helper_activity`; descriptive
  limitations affect no validity bit. Redox-backed trace estimates report
  typed out-of-domain axes and depend on missing redox evidence. Estimates
  remain available with the failed or unknown axes and limitations carried to
  their labels.
- Redox composition flags now include every positive unsupported cation,
  including fractions at or below the former 1% cutoff.
- Default-path Ga/In converted activities now use the
  `nasa_standard_converted_activity_v1` code and a reference naming the NASA
  parent standard. The conversion recommendation identifies the full
  `a_NASA/a_KEMS` factor as `nasa_standard_activity_ratio_v1`, and the KEMS fit
  status checks temperature, An-Di composition and oxygen fugacity.
- The benchmark pure-solid to pure-liquid conversion now reports the versioned
  `pure-liquid (converted from pure-solid; Gibbs conversion v2)` standard-state
  label. Its convention names the packaged liquid condensate and crystal
  Gibbs source used for each oxide; consumers matching the previous exact
  label should update that match.
- Ce2O3 review-γ activity now converts the solid-A standard to the Ce2O3(l)
  parent with the temperature-dependent Gibbs difference. At 1873 K the
  activity changes by less than 1e-9 relative; off that temperature the result
  changes by up to about ±5% versus the former frozen-residual calculation
  (−4.8% at 1700 K, +3.8% at 2100 K). Ce and CeO partial pressures shift by
  about half as much.
- `evaluate_gas(..., composition_wt_pct=...)` now raises
  `ImccCompositionIncompleteError` for negative or non-finite declared major
  oxide weights instead of dropping them during trace-fraction conversion.
- Review-gamma family screens now include declared review-gamma parents and
  non-oxide components in source-composition checks. An-Di target comparisons
  remain major-only, and An-Di failures are included in published trace-activity
  flags.
- Review-gamma family distance now uses declared oxide moles, excludes
  non-oxides, and flags missing listed family oxides. An-Di target checks now
  renormalize declared target majors alone, so trace parents and non-oxides do
  not dilute the source's printed target. References identify both revisions.
- Ce review-gamma references now identify the Ce2O3 liquid-standard Gibbs
  conversion revision, and Ag, Co, Ga, In, Ni, Pb, Rb, Sb, Tl, and V gamma-range
  references identify the printed-point estimator. Row ids, central activities,
  and endpoint bands are unchanged.
- A review-gamma selector no-match now returns the nearest-row estimate with
  an explicit DEPENDS flag instead of silently presenting that row as a match.
- Ni and Co trace-activity flags now publish FeO/MgO weight-window violations
  from the declared composition and disclose unsupported components omitted
  from the helper activity calculation.
- Default-path composition-derived Ga/In gas pressures now apply the Bischof
  KEMS-to-NASA parent-standard ratio to the review-γ activity. The default
  condensate table remains `condensate-default-v1.csv`, and
  `species_thermo` is unchanged; pure Ga2O3/In2O3 condensation still uses NASA
  G. At 1550, 1674 and 1740 K, the parent-activity factors are Ga 0.006116,
  0.04619 and 0.1224, and In 3.029e-4, 1.126e-3 and 2.126e-3. Partial
  pressures scale as that factor to the power `1/n_gas`: the exponent is 1/2
  for Ga, GaO, In and InO, and 1 for Ga2O and In2O. At 1674 K, monatomic Ga
  and In pressures scale by about 0.215 and 0.0336; Ga2O and In2O pressures
  scale by the activity factor itself. Only a selected parent row whose `Ref`
  is `BISCHOF-KEMS-2023` skips the conversion. In the shipped opt-in candidate
  that row is selected from 1550 K through 1740 K inclusive; NASA continuation
  rows receive the ratio once.
- Trace-limit refusals in `evaluate()` (an unmodelled trace oxide above 0.01
  mole fraction, or above 0.02 in total) now raise
  `ImccTraceLimitExceededError`, a subclass of
  `ImccComponentOutsideDomainError`, with code `imcc_trace_limit_exceeded`
  instead of `imcc_component_outside_domain`. Its message keeps the previous
  `component(s) outside IMCC-SF04 domain: [...]` prefix and adds details after
  a semicolon. `except ImccComponentOutsideDomainError` still catches it.
  Callers that compare `.code` or the full message text must accept the new
  code and suffix. Unknown-component and major out-of-domain refusals are
  unchanged.
- A non-scoreable major-row trace bias refusal from `ImccResult.activity()` or
  `evaluate_gas()` now raises `ImccTraceMajorBiasError`, also a subclass of
  `ImccComponentOutsideDomainError`, with code `trace_major_activity_bound`
  instead of `imcc_component_outside_domain`, and the refused parent in
  `major_oxide`. The message text is unchanged.
- Changed the default K2O(l) reference from LAM1984 to a construction from the
  JANAF K-012 crystal, using `liquid_from_solid` inputs in
  `data-src/liquid-from-solid-inputs.json`: fusion temperature 1013 K (band
  919–1190 K), fusion entropy 33.74 ± 0.21 J/(mol K), and liquid heat capacity
  97.75 ± 5.5 J/(mol K). The combined selected-tier Gibbs band samples are
  7.420, 14.626, and 35.823 kJ/mol at 1013, 1313, and 1813 K. The apparent
  Gibbs energies are:

  | T (K) | G_app (kJ/mol) |
  | ---: | ---: |
  | 1200 | −555.309542 |
  | 1500 | −637.722336 |
  | 2000 | −787.694272 |
  | 3000 | −1122.178019 |

  Relative to LAM1984 this lowers K pressure by about 0.35 dex per K atom at
  1200–1500 K and 0.26 dex at 3000 K. The `sf04-published` pack retains its
  LAM1984 row. Potassium complex constants are being re-derived against this
  reference in a separate change; coupled gas and oxygen balances use the new
  parent Gibbs energy with the current constants. Default gas-binding and
  oxygen-balance hashes and golden values were re-pinned for cases containing
  K2O; SiO results are unchanged. The three Hastie K pressure residuals are
  now −1.20 to −1.26 dex.
- Python 3.12 is now the minimum supported version. Python 3.11 is no longer
  tested.
- Default parent changes raise vapor pressures relative to the previous
  LAM1987 rows by these measured amounts. Values are log10 pressure shifts per
  metal atom; Si covers Si, SiO, SiO2, Si2, Si3; Al covers Al, AlO, AlO2, Al2O,
  Al2O2, Al2; Ca covers Ca/CaO; Mg covers Mg/MgO. A multi-metal molecule's
  total pressure shift is its per-atom value multiplied by its metal-atom
  count. These are comparison values, not regression gates.

  | T (K) | Si | Al | Ca | Mg |
  | ---: | ---: | ---: | ---: | ---: |
  | 1400 | +0.097374 | +2.772603 | +1.115757 | +0.635302 |
  | 1600 | +0.090826 | +1.403291 | +0.825530 | +0.422368 |
  | 1933 | +0.079586 | +0.312060 | +0.504033 | +0.199772 |
  | 2200 | +0.070464 | +0.045960 | +0.338890 | +0.099171 |
  | 2600 | +0.055522 | +0.000113 | +0.183019 | +0.025963 |

- Parent Gibbs differences and the remeasured default SF04 comparison are in
  the README and roadmap; published-reference tests gate only `sf04-published`.
- With `allow_extrapolation=False`, Cr, CrO, CrO2 and CrO3 now return at
  1500-1900 K using the labelled Cr2O3(l) continuation instead of raising
  `ImccGasTemperatureOutsideDomainError`. Ti and V strict calls below 1500 K
  still raise because their gas rows start there. With the default
  `allow_extrapolation=True`, temperatures below 1200 K now follow the new
  parent polynomials; at 1100 K, ΔG changes by -466 J/mol for TiO2, -1216
  J/mol for Cr2O3, and -393 J/mol for V2O3.
- Omitting the pack now loads the packaged SF04 pack: `--pack` is
  optional on the CLI, and `load_datapack()` and `evaluate(..., pack=None)`
  default to it. A command that used to exit with a usage error now
  solves.
- `result.labels.trust` is removed. Labels gain `flags`, `notices` and
  `acid_sink_ratio`, and the `trust` key is gone from `--json` output.
- `evaluate_gas` returns `ImccGasResult`, a read-only `Mapping`, not a
  `dict`. Indexing still works; item assignment, `isinstance(x, dict)`
  and `json.dumps(result)` do not, so use `dict(result)`. A non-positive
  fO2 raises `ImccGasInvalidFugacityError`, an `ImccRefusal`, where it
  used to raise `ValueError`.
- The solve transcript's `basis = ...` line is now `basis type = ...`
  followed by the mole total, labelled `(from wt%)` for wt% input.
- The X(Me2O) envelope admits values up to 0.5 × (1 + 1e-5), so a
  printed X = 0.5 composition converted from wt% is no longer refused.
- The bench JSON no longer carries `rmse`, `flagged_rmse` or
  `median_abs_residual` across slices, and its `per_population` and
  `per_species` groupings are replaced by `per_slice` and
  `binary_slices`.
- ext-v1 to ext-v3 are removed. The ext-v4 file is re-issued as
  `1.0.2-ext-sp-2`, so a pin of its previous file digest no longer
  matches; the SF04 core it carries is unchanged.
