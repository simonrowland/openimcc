# API

This reference describes the public Python API and its result fields.

## Supported trace components

`openimcc.supported_trace_oxides()` returns a frozen, name-sorted tuple with
each component's class, activity source, full-component flag, and applicable
dilute-calibration cutoffs. Crossing a cutoff flags extrapolation; it does not
by itself prevent a finite melt solve.
Keep the loaded melt parents and supported names present in the feed in one composition: `composition = {name: feed[name] for name in (*load_datapack().parent_oxides, *(item.oxide for item in supported_trace_oxides())) if name in feed}`; then run `result = evaluate(composition, 1800, basis_type="mol")`.
Read activities with `dict(zip(result.parent_oxides, result.parent_activity, strict=True))`; this includes MnO's full-component activity when MnO is supplied.

## Liquid-standard compatibility

`evaluate_gas()`, `evaluate_gas_saturation()`, and `evaluate_redox()` compare
the selected melt and redox pack declarations with the active liquid tables.
Their results expose typed `PackStandardNotice` objects through `notices`;
each notice reports the oxide, declared and active standard IDs, check kind,
and row key when the declaration is row-specific. Gas evaluation uses the
melt pack and tables selected by `profile`. When evaluating a standalone gas
datapack without a profile, no melt pack is selected, so no pack-standard check
is available. Use the same profile that selected the melt pack when evaluating
its gas.

The keyword-only `strict_pack_standards=True` option refuses known standard-ID
mismatches and missing or inactive declarations with
`ImccLiquidStandardMismatchError`. The default is `False`. Rows marked
`reference-unknown` are predicted and flagged with typed notices; they do not
cause strict refusal. The default D066 v4 pack has no correctness-mismatch
notices, while its four disclosed K2O `reference-unknown` rows remain flagged.
Non-source-basis records remain informational and are not notices.
Plain `evaluate()` has no gas table to compare, so it does not run this check.

## Melt pack-row participation

When a melt solve succeeds, `evaluate()`, `evaluate_redox()`, and
`evaluate_sulfur()` return a frozen `pack_row_participation` tuple. Each record
reports `row_key`, `active`, `gating_reason`, and
`equilibrium_mole_fraction`. The key is the pack species formula; if formulas
repeat, it is the zero-based pack row index. Rows whose required parent oxide
is absent are omitted. Active rows report their solved mole fraction without a
threshold; gated rows report their reason and a zero fraction. Ferric fractions
and metal amounts are available only from an explicit `evaluate_redox()` call.
Sulfur forwards the fractions from its internal melt solve.

The `[gas]` extra exports per-row thermochemistry and the default channel
selection:

```python
from openimcc import default_gas_channels, species_thermo

props = species_thermo("FeO", "g", 2000.0)
# props.Cp_J_molK, props.S_J_molK, props.H_app_kJ_mol, props.G_J_mol
# props.source_row_id, props.source_table_id, props.T_interval, props.T_min, props.T_max
# props.phase_identity, props.formation_enthalpy_298_kJ_mol
# props.formation_enthalpy_source_id

channels, omitted = default_gas_channels(("SiO2", "MgO"))
```

For thermodynamic ceilings on troilite, anhydrite, and crystalline anhydrous
magnesium sulfate decomposition, see
[`evaluate_subsolidus_reactions`](../model/subsolidus-reactions.md).

That API also supports ferric sulfate (`Fe2(SO4)3`), ferrous sulfate
(`FeSO4`), brucite (`Mg(OH)2`), portlandite (`Ca(OH)2`), calcite, magnesite,
siderite, and dolomite's first decomposition stage. Siderite uses the balanced
hematite reaction with O2 supplied as a fugacity; carbonate drivers are CO2.
Dolomite's resulting calcite uses the calcite reaction for its second stage.
Mg(ClO4)2 remains `unknown_host` because the permitted sources lack a usable
high-temperature condensed-phase Gibbs or H/S table. Other host IDs remain
`unknown_host` where a source grid or closed reaction is
missing: gypsum and bassanite lack a usable ΔfG(T) grid; goethite has one
OCR-disputed reference row; jarosite has no table in these compilations;
Na2SO4 stays solid or melts without a useful oxide-decomposition ceiling;
NaCl, KCl, and CaCl2 have melting and then chloride-vaporization ceilings;
MgCl2 remains unsupported because its active air reaction consumes oxygen and
has a different stoichiometry. Chlorapatite is absent from the tables, and
fluorapatite and hydroxyapatite lack a closed decomposition assemblage and
printed melting limits.

`species_thermo(species, phase, T_K, datapack=None,
allow_extrapolation=False, polymorph=None)` selects the same row the runtime
selector uses and
raises `ImccGasTemperatureOutsideDomainError` outside that row's declared
interval by default. Set `allow_extrapolation=True` to continue the same gas or
liquid row used by `evaluate_gas(..., allow_extrapolation=True)`; crystal-phase
extrapolation is permitted only for a source-identified single crystal phase,
within its documented stability range and below its printed melting point.
For `phase="l"`, an existing condensate row always wins. If it is absent for a
non-parent species, `species_thermo` serves its printed JANAF liquid segment or,
when no JANAF liquid is vendored, one of the packaged Robie–Hemingway liquid
phases. Those source segments keep their printed temperature limits even when
`allow_extrapolation=True`.
The frozen `SpeciesThermo` result includes `phase_identity` for crystal rows
and exposes `formation_enthalpy_298_kJ_mol` with its source table id when the
selected row contains that anchor. Crystal phase records are curated in
`src/openimcc/data/gas/condensate-phase-identity.json`; source labels that do
not name a crystallographic subtype say so explicitly. The result reports Cp
and S in J/(mol K), apparent enthalpy in kJ/mol, and Gibbs energy in J/mol.
`source_row_id` preserves the row's `Ref` value; `source_table_id` gives the
source table identifier recorded in `PROVENANCE.yaml`. `derivatives_fit_implied`
is true for every condensate row because each row's Cp, S, and H_app follow by
differentiating its fitted Gibbs-energy polynomial. This includes JANAF-fitted
condensates, whose fits target Phi (the Gibbs polynomial) only. It is false for
gas rows, whose Shomate fits target source Cp, H, and S directly. Condensate
source gates therefore compare G_app only. Cp, S, and H_app residuals against
JANAF are fit-implied information, not source-quantity gates. The measured
maximum absolute derivative residuals are reported here for the JANAF-backed
condensates:

Tabulated crystal and liquid fallback segments linearly interpolate printed
Cp within the selected source phase segment. If the source has no printed Cp
column or no Cp-node coverage at the requested temperature, Cp retains the
existing enthalpy secant; fitted Berman, Shomate, and condensate-polynomial
sources keep their analytic Cp.

The result also exposes `extrapolated`, `declared_interval_K`, `continuation`,
and `authority`. The interval is the selected row's declared range; continuation
is `None` within that range and names the continued fit or source continuation
outside it. Authority reports the liquid-reference authority when one applies,
or the selected source's authority class.

For `(cr)`, existing condensate rows keep their historical selection and
refusal behavior, including eligible opt-in continuation. Only formulas without
a condensate row use the shipped crystal datasets in a fixed
order: JANAF pure-oxide crystals for pure oxides, Barin aluminates for its
aluminate formulas (including MgAl2O4), then Berman/Robie–Hemingway mineral
rows. This gives each directly tabulated source class precedence over the
broader mineral compilation. Within the selected dataset, `polymorph=` selects
a named row; without it, the lowest apparent G is chosen among that dataset's
polymorphs whose intervals cover T. Sources are never mixed in this comparison.
An invalid polymorph raises `ImccGasCrystalPolymorphError`; an uncovered
interval raises `ImccGasTemperatureOutsideDomainError` and lists the available
polymorphs. Barin's printed constant-Cp continuation is opt-in and stops at its
printed melting or decomposition limit.

Public service for the Berman 1988 low-temperature mineral rows starts at their
298.15 K reference. Beta-quartz starts at the printed 848 K alpha-beta
transition; beta-cristobalite starts at the printed 535 K alpha-beta transition
(Berman, 1988, Table 3b).
No printed lower stability limit for high-tridymite or pseudowollastonite is
shipped, so both retain the 1323 K fusion-domain floor. These public-service
bounds leave the fusion-node `valid_temperature_K` intervals used by
declared-assemblage calculations unchanged.

| Condensate interval | Cp (J/mol K) | S (J/mol K) | H_app (kJ/mol) | G_app (kJ/mol) |
|---|---:|---:|---:|---:|
| FeO(l), 1000–5000 K | 6.111 | 1.536 | 5.393 | 2.273854 |
| TiO2(l), 1500–3000 K | 5.960 | 0.210 | 0.608 | 0.006878 |
| Cr2O3(l), 1900–3000 K | 1.315 | 0.036 | 0.105 | 0.001551 |
| V2O3(l), 1700–3000 K | 0.626 | 0.026 | 0.044 | 0.001300 |
| NbO2(l), 1500–3000 K | 0.911 | 0.047 | 0.070 | 0.001405 |
| Na2O(l), 1000–1500 K | 0.408 | 0.008 | 0.011 | 0.000484 |
| Na2O(l), 1500–3000 K | 5.401 | 0.167 | 0.497 | 0.005218 |

NbO2(l)'s separate 1200–1500 K interval has its own measured maximum G_app
residual, 3.49e-13 kJ/mol; it is not grouped with the 1500–3000 K interval.
Na2O(l) has separate 1000–1500 K and 1500–3000 K runtime intervals. Both fits
include the recovered 1500 K thermal cells; the low fit uses six nodes from
1000–1500 K, and the high fit uses 16 nodes from 1500–3000 K. The 1500 K
source line has ambiguous formation columns, which remain unused. Maximum
G_app residuals across the four low-interval runtime nodes and 16 high-interval
nodes are 0.000484 and 0.005218 kJ/mol, respectively. The low value now covers
four nodes (including the recovered endpoint), rather than the prior five-node
interpolant's 4.66e-13 kJ/mol at three in-range nodes.

The low parent rows are polynomial fits to generated constant-Cp
continuations, not source measurements. Their maximum fit residuals are
measured against the generated continuation; liquid Cp is fixed at T0. JANAF
uses constant liquid Cp for these branches, matching its analytic continuation
for any printed supercooled-liquid nodes. Where a glass or lower-solid branch is
printed, the extension deliberately continues the liquid. A ±10% Cp change is
an illustrative sensitivity scenario, not a statistical uncertainty; ΔG and
log10(K) are derived from `ΔG = ΔCp[(T−T0)−T ln(T/T0)]` and peak at 1200 K.

| Parent | Continuation segment (K) | T0 (K) | Cp_l (J/mol K) | Max absolute ΔG (J/mol) | Max absolute ΔCp (J/mol K) | Seam ΔG / ΔS (J/mol; J/mol K) |
|---|---:|---:|---:|---:|---:|---:|
| TiO2(l) | 1200–1500 | 1500 | 100.416 | 0.221 | 0.303 | −4.322 / −0.194 |
| Cr2O3(l) | 1200–1500 | 1900 | 156.900 | 0.326 | 0.447 | +0.046 / −0.000157 |
| Cr2O3(l) | 1500–1900 | 1900 | 156.900 | 0.334 | 0.337 | −0.386 / −0.031735 |
| V2O3(l) | 1200–1700 | 1700 | 156.900 | 1.618 | 0.946 | −0.448 / −0.025636 |
| SiO2(l) | 1200–1500 | 1800 | 85.772 | 0.174 | 0.238 | +0.001 / −0.000010 |
| SiO2(l) | 1500–1800 | 1800 | 85.772 | 0.051 | 0.085 | −0.352 / −0.026378 |
| Al2O3(l) | 1200–1500 | 2500 | 192.464 | 0.546 | 0.745 | +0.347 / −0.001188 |
| Al2O3(l) | 1500–2000 | 2500 | 192.464 | 1.530 | 1.043 | +0.043 / −0.000102 |
| Al2O3(l) | 2000–2500 | 2500 | 192.464 | 0.314 | 0.273 | −0.025 / +0.019091 |
| MgO(l) | 1200–1500 | 2200 | 66.944 | 0.194 | 0.265 | +0.002 / −0.000012 |
| MgO(l) | 1500–1800 | 2200 | 66.944 | 0.061 | 0.102 | +0.007 / −0.000021 |
| MgO(l) | 1800–2200 | 2200 | 66.944 | 0.080 | 0.093 | +0.022 / +0.021617 |
| CaO(l) | 1200–1500 | 2200 | 62.760 | 0.113 | 0.155 | +0.001 / −0.000006 |
| CaO(l) | 1500–1800 | 2200 | 62.760 | 0.032 | 0.054 | +0.003 / −0.000009 |
| CaO(l) | 1800–2200 | 2200 | 62.760 | 0.035 | 0.042 | +0.063 / −0.001708 |

Each seam is the lower-temperature segment minus the adjacent higher-temperature
row at the shared endpoint. The ±10% Cp values below cover the full parent
continuation and remain an illustrative scenario, not a statistical uncertainty.

| Parent continuation (K) | ±10% Cp at 1200 K (J/mol; dex) |
|---|---:|
| MgO(l), 1200–2200 | 1825; 0.0794 |
| CaO(l), 1200–2200 | 1711; 0.0745 |
| Al2O3(l), 1200–2500 | 8069; 0.3512 |
| SiO2(l), 1200–1800 | 973; 0.0424 |
| TiO2(l), 1200–1500 | 324; 0.0141 |
| Cr2O3(l), 1200–1900 | 2331; 0.1015 |
| V2O3(l), 1200–1700 | 1287; 0.0560 |

The analytic-fit residuals above compare each fit with its generated
continuation. A separate source comparison measures the continuation against
the printed JANAF lower-branch node at the same temperature. Across each full
continuation interval, the maximum absolute Gibbs differences are 648.65
J/mol for SiO2(l), 526.06 J/mol for Al2O3(l), 2780.78 J/mol for MgO(l), and
1205.41 J/mol for CaO(l). Over 1400–2200 K, those maxima are 154.67, 26.80,
1570.26, and 651.67 J/mol, respectively. At 1400 K the largest per-metal
pressure discrepancy is 0.0586 dex for Mg; the ≤0.06 dex comparison applies
from 1400 K, not from 1200 K. The printed lower branches include glass or solid
behavior that the liquid continuation deliberately does not follow.

For O-044 TiO2(l), the 1400 K source row contains glass-side thermal cells
(Cp = 76.944 J/mol K) followed by the GLASS ↔ LIQUID marker. The first
complete, unambiguous liquid node is 1500 K, Cp = 100.416 J/mol K, and is the
continuation anchor. Genuine supercooled liquid nodes are complete from
1500–2100 K and 2300–3000 K; the 2200 K row is parse-ambiguous. The fit checks
the constant-Cp continuation against those genuine liquid-branch nodes.

For O-063 V2O3(l), the generated continuation anchors at the 1700 K liquid
node (Cp = 156.900 J/mol K); its enthalpy and entropy reproduce the liquid
branch at the 1600 K transition. The liquid-only fit uses 13 complete nodes
from 1700–2300 K and 2500–3000 K, omitting the glass-side 1500 K node, both
transition-marked 1600 K lines, the 2340 K II ↔ LIQUID marker, and the
parse-ambiguous 2400 K grid point. Both omitted lines sit on the Cp = 156.900
J/(mol K) branch. The continuation covers 1200–1700 K, with the high row
selected exactly at 1700 K. Strict gas calls below 1500 K still refuse because
the V gas rows begin there.

The continuation-minus-high-row Gibbs seams are −0.0031 kJ/mol (default MgO),
−0.0016 (default CaO), −0.0295 (default Al2O3), −0.0005 (default SiO2),
−0.0043 (default TiO2), −0.0010 (default Cr2O3), and −0.0005 (default V2O3).
The default major-oxide rows use the JANAF fits above those continuation
intervals. The historical LAM1987 rows remain available through
`sf04-published`.

The TiO2, Cr2O3, and V2O3 continuations close their parent-liquid gaps; Ti, V
and Cr still have gas-interval gaps, so their full standard-state C4 checks
remain incomplete. The major-oxide parents now cover 1200–3000 K, and each
selected supercooled-liquid continuation is identified in the result flags.

For gas rows, `G_J_mol = 1000*H_app_kJ_mol - T*S_J_molK`; the factor of
1000 converts enthalpy to J/mol. `feo_liquid_standard_offset(T_K, profile)`
returns `G_J_mol(profile) - G_J_mol(Fe-019)` in J/mol; it does not subtract
the kJ/mol `H_app_kJ_mol` values directly. For the LAM condensates in
`sf04-published`,
the following measured model-minus-JANAF G residual ranges are comparison
context.

| LAM row | Compared sources | Measured G_app residual range (kJ/mol) | Tolerance (kJ/mol) | Reason |
|---|---|---:|---:|---|
| Al2O3(l) | LH87 Tables 2/3; JANAF Al-100 | −0.130343 to 0.101552 | 0.002 | Both anchors refer to stable solid at 298 K; sources do not reconcile liquid Gibbs-energy fits. |
| SiO2(l) | LH87 Table 2; JANAF O-038 | −2.972323 to −2.302783 | 0.002 | Sources report different liquid Gibbs thermochemistry without a reconciliation. |
| MgO(l) | LH87 Table 2; JANAF Mg-009 | −0.998335 to −0.356769 (3100–3500 K) | 0.002 | Complete JANAF liquid nodes inside the packaged interval are included; sources do not reconcile their G fits. |
| CaO(l) | LH87 Table 2; JANAF Ca-028 | −6.185 to −1.210793 (2900–3800 K) | 0.003 | Complete JANAF liquid nodes inside the packaged interval are included; sources do not reconcile their G fits. |

The default Na2O(l) row is the JANAF Na-013 liquid fit, replacing the corrected
LH84 Table 2 row. The printed LH84 row minus the new JANAF Na-013 fit is
+13.44, +25.57, +29.64, and +17.66 kJ/mol at 1600, 2000, 2400, and 3000 K.
Na-013 tabulates liquid Cp = 104.600 J/(mol K). Its 1405.2 K
ALPHA ↔ LIQUID marker is excluded from fitting. At 1500 K, only the intact
thermal cells are recovered from the parse-ambiguous line; its formation
columns remain unused. The supercooled-liquid fit uses 1000–1500 K nodes and
the high fit uses 1500–3000 K nodes.

Gas `H_app_kJ_mol` is formation-anchored and satisfies
`G_J_mol = 1000*H_app_kJ_mol - T*S_J_molK`. The packaged gas table folds the
formation enthalpy into Shomate F and stores H=0. A nonzero column H is not
subtracted from `H_app`; the formation anchor is kept only when it lives in F.
Callers needing only H−H298 subtract the source record's `dfH298`. Condensate
H_app includes the stable-phase 298.15 K anchor and the analytic
temperature-dependent increment.

`default_gas_channels(parent_oxides, datapack=None)` returns the ordered
`(channels, omitted)` pair used by the gas evaluator. Both functions use the
packaged tables by default and accept a loaded `ImccGasDatapack` for explicit
table selection.

## Redox results

`evaluate_redox()` returns `RedoxResult.element_moles_by_oxidation_state`, a
mapping from element symbols to oxidation-state/mole-atom mappings. It counts
all liquid parent and complex species; Fe-bearing MELT complexes inherit their
Fe(II) count from parent stoichiometry, while redox-pack species use declared
valence metadata. Fe metal is included at state `0` when present.
`ferric_fe_mol` and `ferrous_fe_mol` alias the Fe entries at states `3` and `2`.

Fe-free inventories use associate speciation without an Fe saturation solve.
An imposed fO2 is required only when an oxygen-changing redox row in the
selected pack can run on the inventory's present parents. If no such row is
active, closed mode checks oxygen against parent-oxide stoichiometry and then
raises `RedoxNoLiveCoupleError` because the fugacity is undefined; imposed mode
still returns activities at the caller-supplied fO2. Ferric and ferrous Fe
amounts are zero.
Known oxidation states without oxygen-changing rows remain disclosed in
`unmodelled_redox_couples` and receive per-state `unmodelled` flags. Such a
flag carries `ln(fO2/bar)` when supplied and is marked `ELEVATED` at
`fO2 >= 1e-4 bar` or below 1773.15 K. Gas vapour channels that consume or
produce oxygen still require fO2 as before.

Extension parent activities supplied by a selected redox pack are returned on
`RedoxResult.parent_activity`. Use `evaluate_redox()` as the melt stage for
those packs; `evaluate()` only loads melt-pack rows. `evaluate_gas()` can consume
the extension activities when their parent names are included in
`parent_oxides`.

Build Fe3+/sum-Fe from this mapping. For the full Fe inventory, divide state
`3` by the sum of Fe state amounts; for dissolved-only Fe, use states `2` and
`3` in the denominator and leave metal state `0` out. The
`unmodelled_redox_couples` tuple reports present elements whose other known
states have no redox rows in the selected pack. Each record has `element`,
`modelled_states`, and `unmodelled_states`; the records do not estimate shares.
`redox_pack_digest` and `melt_pack_binding_digest` identify the loaded pack
objects. Result flag strings are descriptive, not a stable API.

The keyword-only `redox_pack_path` argument selects a validated redox
component. Relative paths resolve against the process working directory;
omitting the argument uses the packaged default.

The packaged redox v6 default includes the Cr2+/Cr3+ row and the Sr, Li, Zn,
and Yb associate rows. The Cr evidence domain is documented in
[`docs/guide/redox-basis.md`](../guide/redox-basis.md); pack roles and digests are in
`src/openimcc/data/packs/MANIFEST.json`. Leaving `redox_pack_path` unset loads
`openimcc-redox-v6.json`.
