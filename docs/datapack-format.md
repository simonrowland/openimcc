# IMCC datapack format

This section describes the JSON format used by the melt model in
openimcc.model and openimcc.kernel. It is derived from the shipped JSON files
in src/openimcc/data/packs/ (excluding MANIFEST.json) and their loader and
solver code. The separate redox thermochemistry component has its own schema
below. The loader is deliberately stricter than the descriptive
metadata: a file can be a useful research record and still not be a pack that
the current production loader accepts.

## Pack lifecycle metadata

`src/openimcc/data/packs/MANIFEST.json` records each pack's lifecycle outside
the immutable pack bytes:

| Role | Meaning | Example |
|---|---|---|
| `default` | Pack loaded when no pack or profile argument is given. | `imcc-sf04-d066-v4.json`; `openimcc-redox-v6.json` |
| `opt-in` | Current candidate generation available by explicit selection. | Current candidate packs are listed in the manifest by family. |
| `historical` | Superseded generation whose `superseded_by` names its successor. | Earlier D066 and redox versions. |
| `reproduction` | Pack retained to reproduce a published record or specific experiment. | `imcc-sf04-d066-v1-kcaalsi2o7.json`; `imcc-sf04-v1.0.2.json` |

The KCa sensitivity pack is marked `reproduction`: D066 v5 disables its
KCaAlSi2O7 row, so that experiment cannot be reproduced through v5 as a
successor. `profile="published"` selects `imcc-sf04-v1.0.2.json`, which is
also marked `reproduction`. Candidate entries use `family` to group
generations; each family has at most one current `opt-in` plus its selected
`default`, while historical entries point to a shipped successor with
`superseded_by`. The manifest is the source
for current candidate and default listings. These fields describe packs and
do not select or change runtime loading.
`superseded_by` names the pack that replaces it in recommended use; it need
not have a higher version.

`load_profile("openimcc")` selects the default melt pack, packaged gas and
condensate tables, and `openimcc-redox-v6.json`. The `published` profile has no
redox component.

## 1. What a pack contains

An IMCC datapack contains an ordered set of parent-oxide formula units, one
active reaction row per complex, fitted equilibrium-constant coefficients, and
the evidence/provenance record for those coefficients. For complex j, the
pack stores the fit

~~~text
log10 K_j(T) = A_j + B_j / T_K
~~~

where T_K is temperature in kelvin. The kernel evaluates the mass-action
equation exactly as

~~~text
x_j = K_j(T) * prod_i (x_i*)^nu_ij
ln K_j = ln(10) * (A_j + B_j / T_K)
~~~

x_i* is the unbound parent-oxide mole fraction on the total-species basis,
x_j is the complex mole fraction on that same basis, and nu_ij is the
amount of parent i consumed by one mole of complex j. The ordered parents
array defines the order of the i index. Fractional values in nu are allowed.

For completeness, the parent-balance system solved by kernel.py is:

~~~text
n_i = N_total * x_i* + N_total * sum_j(nu_ij * x_j)
S_j = sum_i nu_ij
D = 1 + sum_j((S_j - 1) * x_j)
x_i = (x_i* + sum_j(nu_ij * x_j)) / D
f_i = x_i* + sum_j(nu_ij * x_j) - x_i * D = 0
~~~

In Equation (3), the implementation supplies the solver with
`x_i = parent_mol_i / basis`. It does not renormalise that vector when the
declared basis is within the accepted `1e-6` relative slack, so the analytical
fraction in the equation and the solver input can differ slightly when
`sum(parent_mol)` is not exactly `basis`.

The solver works in y_i = ln(x_i*), with x_j computed from the logarithmic
mass-action form above. For ideal packs, the returned parent activity is x_i*,
and the returned activity coefficient is gamma_i = x_i* / x_i. An
`analytical_parent` excess-Gibbs candidate leaves speciation unchanged. A
`species_pair` candidate changes the coupled mass-action solution. Both report
parent activity `a_i = x_i* exp(mu_i^ex / RT)` and `gamma_i = a_i / x_i`,
keeping activity distinct from the free-parent species fraction. If a parent
is absent (`X_i = 0`), its activity coefficient is undefined; `parent_gamma`
and `gamma(name)` return `0.0` as a placeholder. A complex is inactive on a
particular solve when any parent with positive nu_ij has zero analytical
input; inactive complexes are assigned zero and do not impose a temperature
domain check.

The adapter also exposes `result.labels.acid_sink_ratio` as a typed
`float | None`: it is the continuous ratio `x*(SiO2) / x(SiO2)` for the
solved melt, or `None` when SiO2 is absent. It is diagnostic data, not a
coefficient or a solver input.

The JSON is not a generic thermodynamic database. In particular, the runtime
model consumes parents, the active rows fields described below, and the
identity/provenance information installed by the loader. The other fields are
audit, source, merge, or screening metadata unless stated otherwise.

## 2. Top-level object

The Required? column means required by the current load_datapack() path,
not merely present in every historical file. “Conditional” describes a field
whose presence changes the validation path. Metadata fields are not rejected
when absent, although they are present in the shipped packs as noted.

| Key | JSON type in shipped packs | Required? | Meaning |
|---|---|---|---|
| candidate_provenance | object | No | Pack-level sources, construction assumptions, validation checks, and uncertainty notes for opt-in candidates, including the Sr, P2O5, constrained silicate, MgO–SiO2 activity, and Wu MQM candidates. The loader validates the P2O5 candidate's declared D066 content digests and uses a non-empty declaration to gate additional inactive rows on non-default D066 activity packs; other candidate metadata is descriptive. |
| candidate_fit | object | No | Audit record for a candidate coefficient fit, including fit data and roles, objective, source counts, parameter-search details, and changed coefficients. The loader does not consume this metadata. |
| created | string | No | Pack creation date, represented as an ISO-like date such as 2026-08-11. The loader does not parse it. |
| errata | array of strings or objects | No | Pack-specific corrections, omissions, or caveats. Retired ext-v1 through ext-v3 used strings; shipped v1.0.2, ext-v4, and D066 packs use objects with `change`, `date`, and `version`. The loader does not inspect the entries. |
| excess_gibbs | object | Conditional | Opt-in analytical-parent or total-species pair excess-Gibbs terms. Accepted only with the new `IMCC-SF04-D066-EXCESS-CANDIDATE` identity; its full content participates in the canonical binding digest. Never add this section to a published pack. |
| mqm_candidate | object | Conditional | Fixed Wu 1993 MgO–SiO₂ free-pool Gibbs block. Accepted only with the `IMCC-SF04-D066` / `1.0.0-d066-mqm-candidate-v1` identity; the block is strictly validated and participates in the binding digest. It is separate from `excess_gibbs`. |
| extension_parent_datapack_version | string | No | Version of the parent/earlier extension pack used by the extension record. Present in the retired ext-v3 record; the loader treats it as metadata. |
| extension_wave | string | No | Label for the extension work wave, for example EXT3-JANAF-native-endmember-screen. Its exact release semantics are not established by the code. |
| feo_liquid_candidate | object | No | Records the D&G/Masson FeO(l) standard Gibbs-energy shift (`source`, `delta_g_j_mol` as a T-linear expression in J/mol, `transformation`, `uncertainty`) and how it was carried into every association row that consumes FeO. Present in both the historical opt-in candidate and promoted D066 v2 pack. The coefficients in `rows` already include the shift; the loader does not read this field. See docs/feo-liquid-candidate.md. |
| gas_only_inventory | array of objects | No | Species considered for the gas inventory but deliberately refused as melt components. In the retired ext-v3 record each object has cation, species, table_id, T_range_K, melt_disposition, and certification. |
| imcc_sf04_datapack_version | non-empty string | Yes | Datapack version. load_datapack() stores it as the loaded version and uses it in the published-core projection or the per-pack binding digest. |
| merge_semantics | object | No | Describes how an extension overlays or carries forward published rows: mode, row counts, replacement counts, and rationale. It is not interpreted by load_datapack(). |
| model | string | No | Human-readable model description. Retired extension records use IMCC-SF04-EXT; v1.0.2, ext-v4, and D066 packs use a longer equation/species-count description. Runtime identity comes from model_id, not this field. |
| model_id | string | Conditional | Canonical runtime identity. If absent, the loader defaults to IMCC-SF04. IMCC-SF04-D066 uses the D066 row-set validation; IMCC-SF04-D066-SR-CANDIDATE validates that frozen 38-row core plus its exact seven-row Sr suffix and nine-parent basis; IMCC-SF04-D066-P2O5-CANDIDATE validates the same core plus Mg3(PO4)2 and Ca3(PO4)2 and a nine-parent basis. Opt-in D066 candidates retain the frozen 38-row core and use IMCC-SF04-D066. The excess-Gibbs identity is required when `excess_gibbs` is present; the fixed MQM block is accepted only on its declared candidate version. |
| pack_arithmetic | string | No | Prose describing how the pack's rows and coefficient revisions were assembled. It does not alter arithmetic. |
| parents | array of strings | Yes | Ordered parent-oxide basis. Published, D066, and S/P-extension identities use ["SiO2", "MgO", "FeO", "CaO", "Al2O3", "TiO2", "Na2O", "K2O"]. The opt-in Sr candidate appends SrO; the P2O5 candidate appends P2O5 after those eight. |
| parent_standard_candidates | object | No | Provenance for opt-in candidate parent-standard revisions, including source values, retained anchors, and construction details. The loader does not read this field; candidate coefficients and condensate tables carry the numerical changes. |
| provenance_split | object | No | Pack-level provenance summary. v1.0.2 and ext-v4 use numeric class counts plus a note; retired ext-v1 through ext-v3 used prose `published`/`extension` mappings. It is descriptive; row-level provenance_class remains the audit record. |
| rows | array of objects | Yes | Published-core or D066 reaction rows. Both current identities require the exact 38-row SF04 row set; inactive rows still count toward that set. The retired ext-v2 record had 39 rows and was not loadable by the current fixed production path. |
| screens | array of objects | No | Candidate components considered for a deliberately gated, non-active screen. The loader neither activates nor validates these candidates. |
| sources | object | No | Bibliographic and table-source inventory. In the base and ext-v4 packs it includes FC87/SF04 citation metadata; retired extensions used central/local inventory labels. |
| sp_extension | object | Conditional | Separate S/P extension declaration. If present, the loader validates its identity, certification, parents, and non-empty extension rows, then appends those rows to the published or D066 core. |
| spec | string | No | Path and, in v1.0.2 and ext-v4, revision label for the model specification used by the pack. It is not opened by the loader. |
| transcription | string or object | No | Record of how source values were transcribed and checked. Retired packs use a string; v1.0.2/ext-v4 use an object with `method` and `diff_result` fields. |

### `candidate_provenance`

This optional top-level object records descriptive fit provenance. The
constrained silicate and `mgsio-candidate` packs use `fit_set` for fitted
source keys, temperature interval, reference state, objective, and excluded
held-out or diagnostic sources; `parameter_choice` for free and fixed
coefficients and constraints;
`d066_core_content` for row and parent-standard digests;
`standard_state_conversion` for the Gibbs relation used to convert solid
references; and `fit_coefficients` for selected A/B values. The loader
preserves and hashes this object but does not use it in numerical evaluation.

In D066 v3, each source inventory entry may include `citation`, `table`, `url`,
and `doi` fields. Each row's `source_refs` array contains keys into this
top-level `sources` object. The loader preserves and hashes these references
as pack metadata but does not interpret them when constructing the numerical
kernel.

For pre-v3 packs, `src/openimcc/data/source-refs-sidecar.json` maps each
pack filename and row number/species pair to the same `source_refs` vocabulary
without changing the pack files. These refs identify source ancestry: the
publication a row descends from. Conversion and refit details, and therefore
the provenance of the final coefficients, remain in each pack's own metadata.

### `mqm_candidate` structure

This optional block is accepted only on the opt-in Wu MQM D066 pack. It is
strictly checked against the published fixed parameters below; it cannot be
combined with `excess_gibbs` or `sp_extension`. The candidate pack keeps the
D066 v4 reaction rows and coefficients, with only `Mg2SiO4` and `MgSiO3`
marked inactive and declared in `candidate_provenance`.

| Key | JSON type | Meaning |
|---|---|---|
| model | string | `wu-1993-pair-approximation`. |
| free_pool | two strings | `MgO` and `SiO2`, in that order; other oxides do not dilute this subsystem. |
| coordination_numbers | object | `MgO: 1.37744375`, `SiO2: 2.7548875`. |
| omega_J_mol | object | Published pair enthalpy coefficients: `constant: -86090`, `Y_Si: -48974`, and `Y_Si^7: 328109`, in J/mol. |
| eta_J_mol_K | object | Published pair entropy coefficients: `Y_Si: -37.656` and `Y_Si^7: 125.52`, in J/(mol K). |
| T_range_K | two numbers | Inclusive supported interval `[1200, 3000]` K. |
| replaced_reactions | two strings | `Mg2SiO4` and `MgSiO3`; their D066 rows remain present but inactive. |
| standard_state_conversion | string | Declares that no Wu-to-OpenIMCC standard-state shift is added to the embedded Gibbs function. The shift remains only in `evaluate_mgo_sio2_mqm()` output. |
| citation | string | Wu, Eriksson, Pelton & Blander (1993), *ISIJ International* 33, 26–35, DOI 10.2355/isijinternational.33.26, Eqs. (7)–(8), p. 30. |

The pair calculation uses the existing binary helper. With free-pool silica
ratio `y = n*(SiO2)/(n*(MgO)+n*(SiO2))`, it computes Wu's full binary mixing
function `g_W(y,T)`. The embedded excess Gibbs function is

~~~text
g_E(y,T) = g_W(y,T) - R*T*((1-y)*ln(1-y) + y*ln(y))
G_E = N_f * g_E
mu*_Mg,E = g_E - y * dg_E/dy
mu*_Si,E = g_E + (1-y) * dg_E/dy
mu*_j,E = 0 for every other free parent or associate
~~~

Here `N_f` is the amount of the free MgO/SiO2 pool. The D066 ideal free-oxide
entropy already supplies the subtracted term, so adding only `G_E` makes the
binary join equal Wu's mixing function in Wu standards. No standard-state sum
is included. The public `mqm-candidate` adapter is restricted to effectively
binary MgO–SiO₂ feeds: both pair oxides are positive, their share is at least
0.98 of total parent moles, and every other parent is below 0.01 of total
parent moles. Other feeds raise
`ImccMQMCandidateOutOfScopeError`, code `imcc_mqm_candidate_binary_only`.
The standalone binary helper applies its Wu-to-OpenIMCC conversion only to its
returned activities.

The solve uses deterministic multistart and the projected Gibbs-Hessian
stability check used by the species-pair path. For accepted effectively
binary feeds, a free pool inside or within one binodal grid step of Wu's
silica-rich gap raises the typed `ImccMQMCandidateNonconvexError`. The gap
check is not applied to multicomponent feeds; they are refused as outside the
candidate's binary scope. For effectively binary feeds with both MgO and SiO₂,
`equilibrate()` retains its separate typed `unsupported_nonconvex_model`
refusal because the crystal optimizer does not carry the MQM block through its
liquid path.

The retained D066 associates, including CaMgSi2O6, Ca2MgSi2O7, and
Mg2Al4Si5O18, keep their original coefficients. They were calibrated alongside
the two removed binary silicates; no coefficients are refit by this candidate.

### excess_gibbs structure

This section is optional and is accepted only when `model_id` is
`IMCC-SF04-D066-EXCESS-CANDIDATE`. It is rejected on published and existing
D066 identities. The canonical full-manifest binding digest includes the
section and all of its term metadata, so changing a coefficient or its
provenance changes candidate identity. No published pack contains this
section.

`excess_gibbs` is an object with a `terms` array. Each term has these fields:

| Key | JSON type | Meaning |
|---|---|---|
| basis | string | `analytical_parent` or `species_pair`. |
| components | two strings | Distinct parent-oxide names for `analytical_parent`, or distinct active total-species names for `species_pair`. |
| W_H_J_mol | number | Enthalpy coefficient in J/mol. |
| W_S_J_mol_K | number | Entropy coefficient in J/(mol K). Runtime evaluates `W(T) = W_H_J_mol - T_K * W_S_J_mol_K`, in J/mol. |
| provenance | non-empty string or object | Source and provenance record for the interaction. |
| calibration_role | non-empty string | Kind of observations or constraints used to calibrate the term. |
| valid_composition | object | Mapping from parent-oxide names (`analytical_parent`) or species names (`species_pair`) to inclusive mole-fraction ranges in `[0, 1]`. |
| T_range_K | two numbers | Positive inclusive `[minimum, maximum]` temperature range in kelvin. |
| fit_status | non-empty string | For example, `empirical-fit`; the result notice repeats this status. |

For `analytical_parent` terms, let `N0 = sum_i(n_i)` and `X_i = n_i / N0`.
The extensive energy is

~~~text
Gex = N0 * sum_terms(W(T) * X_first * X_second)
mu_i_ex = sum_terms(W(T) * (delta_i,first * X_second
                              + delta_i,second * X_first
                              - X_first * X_second))
a_i = x_i* * exp(mu_i_ex / (R*T))
~~~

For `species_pair` terms, let `N_species` be the total amount of all free
parents and associates and `x_s = n_s / N_species`. The same coefficient
fields define

~~~text
Gex = N_species * sum_(s<t)(W_st(T) * x_s * x_t)
mu_ex,s = sum_(t!=s)(W_st(T) * x_t) - gex
gex = sum_(s<t)(W_st(T) * x_s * x_t)
ln(x_j) - sum_i(nu_ij * ln(x_i)) - ln(K_j)
    + (mu_ex,j - sum_i(nu_ij * mu_ex,i)) / (R*T) = 0
a_i = x_i * exp(mu_ex,i / (R*T))
~~~

The `-gex` normalization applies to every species, including spectators and
associates. The `analytical_parent` and `species_pair` contributions add when
both are present. `result.excess_gibbs_J` and `result.excess_enthalpy_J` are
the total extensive contributions in joules. For either basis,
`Hex = N * sum(W_H * x_first * x_second)` at fixed composition. The
`species_pair` coefficients and potentials are evaluated in J/mol; division
by `R*T` therefore uses `R` in J/(mol K). `parent_x_star` and `species_x`
remain species fractions, while `parent_activity` and `parent_gamma` report
the corrected parent activities and coefficients. Gas routines continue to
take caller-supplied activities, so pass the corrected result activities.

The species-pair candidate solves the coupled mass-action and parent-balance
system. It checks the Gibbs Hessian projected onto the nullspace of the parent
conservation matrix and compares deterministic starts; it refuses a locally
unstable root or starts that reach distinct roots. These checks establish
local stability and start agreement only. No global-uniqueness or
common-tangent/phase-split calculation is provided. Redox evaluation refuses
a pack with nonzero excess coefficients because its internal solver still
uses ideal activities.

Use `list_excess_gibbs_interactions(pack)` to inspect a loaded candidate's
terms. Every active interaction is also named in the `evaluate()` result
notices. At runtime, evaluation checks each term's declared composition
bounds against normalized analytical mole fractions or total-species
fractions, according to its basis (converting weight input to moles first),
and checks its temperature bounds. If a bound is exceeded, a
non-gating calibration-range notice names the interaction and each exceeded
bound; evaluation remains allowed. The declared validity ranges and provenance
are hashed metadata.

### sp_extension structure

The shipped ext-v4 sp_extension is separate from the 38-row published core.
Its enable_flag is enable_sp_extension, its tier is EXT-SP, its
certification is denied, and its parents are exactly ["S", "P2O5"]. It also
carries parent_reference_states, authority, redox_scope, and a provenance
object. The loader requires the provenance object at each extension row to
contain non-empty string fields source and table_id.

Each nested extension row has the common coefficient fields (complex, nu, A,
B, T_domain_K, and T_domain_basis) plus the shipped extension metadata such
as reaction, phase_or_construction, tier, certification, authority,
external_oxygen_stoich_product_positive, and the nested provenance record.
The loader requires every extension row to have provenance_class equal to
extension-compound-thermo, tier equal to EXT-SP, and certification equal to
denied. A nested row's nu object, when present, may name only the eight base
parents plus S and P2O5, and it must consume at least one of the two extension
parents.

The nested fields below are present in the shipped extension, screen, gas-only,
merge, and provenance records. “Not read” means that the production loader and
kernel do not inspect the field; it remains descriptive audit metadata. Common
row fields already have their runtime meanings in the active-row table above.

### Nested extension fields

| Key | JSON type in shipped packs | Runtime use | Meaning |
|---|---|---|---|
| authority | string | Not read | Authority or source family recorded for an extension declaration, extension row, or screen candidate. |
| certification | string | Loader for `sp_extension` and its rows; not read for screens or gas inventory | Certification state. The loadable S/P extension requires `denied`; the other occurrences remain metadata. |
| enable_flag | string | Loader | Literal opt-in flag `enable_sp_extension` required by the S/P extension declaration. |
| parent_reference_states | object | Not read | Reference-state descriptions for the S and P2O5 extension parents. |
| provenance | object | Loader for extension-row shape; contents otherwise metadata | Extension-wide or row-level evidence record. Row provenance must contain non-empty `source` and `table_id`; other entries are not interpreted. |
| redox_scope | string | Not read | Declared redox scope or limitation of the S/P extension. |
| rows | array of objects | Loader | Non-empty extension-row list appended to the published or D066 core. |
| tier | string | Loader for `sp_extension` and its rows; not read for screens | Extension or screen tier label. The loadable S/P extension and each of its rows require `EXT-SP`. |
| external_oxygen_stoich_product_positive | number | Not read | Signed oxygen stoichiometry associated with the extension reaction construction. |
| phase_or_construction | string | Not read | Phase and thermodynamic construction used for an extension row. |

The extension-wide `sp_extension.provenance` object adds these audit fields:

| Key | JSON type in shipped packs | Runtime use | Meaning |
|---|---|---|---|
| correction_policy | string | Not read | Policy used to decide which source corrections were applied. |
| corrections_ledger | string | Not read | Identifier or description of the corrections ledger. |
| corrections_ledger_report | string | Not read | Report associated with the corrections ledger. |
| fit_form | string | Not read | Functional form used for the extension fit evidence. |
| fit_temperatures_K | array of numbers | Not read | Temperatures used for the extension fit checks, in kelvin. |
| independent_spot_temperatures_K | array of numbers | Not read | Independent spot-check temperatures, in kelvin. |
| quality_mandate | string | Not read | Quality or review requirement recorded for the extension evidence. |

The S/P extension row provenance objects add these fields. `source` and
`table_id` are required by the loader; the remaining fields are not read.

| Key | JSON type in shipped packs | Runtime use | Meaning |
|---|---|---|---|
| caveat | string | Not read | Caveat attached to the row's source evidence. |
| correction_rows_applied | array | Not read | Source-correction row identifiers applied to the fit. |
| fit_T_K | array of numbers | Not read | Temperatures used for row fit evidence, in kelvin. |
| local_mirror_path | string (retired only) | Not read | Private/local mirror path recorded only in retired working records; omitted from the shipped ext-v4 pack. |
| max_abs_heldout_log10K_residual | number | Not read | Maximum held-out residual in log10 K units. |
| parent_basis | string | Not read | Parent basis used by the row's evidence record. |
| source_url | string | Not read | URL for the row's source or access copy. |
| spot_T_K | array of numbers | Not read | Independent row spot-check temperatures, in kelvin. |
| table_T_range_K | array of numbers | Not read | Temperature range of the cited source table, in kelvin. |
| table_id | string | Loader for extension-row provenance; not read in gas inventory | Source table identifier. The loader requires it alongside a non-empty `source` on each S/P extension row. |

## 3. Active row objects

The following are keys found across the active `rows` arrays in the
shipped packs. The Required? column again describes the current melt loader.
Every shipped active row has the metadata fields marked “No” in at least some
pack, but those fields are not required to construct the kernel datapack.

| Key | JSON type in shipped packs | Required? | Meaning |
|---|---|---|---|
| A | number | Yes | Intercept in log10 K_j(T) = A_j + B_j/T_K. |
| active | boolean | No | Defaults to true when absent. If false, the row must have a non-empty inactive_reason; if true or absent, inactive_reason is forbidden. Inactive rows still count toward the required 38-row published or D066 row set, then are filtered from solver species and equations during pack loading and listed in ImccLoadedDatapack.inactive_rows. For `IMCC-SF04-D066`, only KCaAlSi2O7 may be inactive at version `1.0.6-d066-v4`. A different version may declare additional inactive core rows only when it carries a non-empty `candidate_provenance` object. |
| B | number | Yes | Kelvin-scaled inverse-temperature coefficient in the same fit. |
| candidate_activity_fit | object | No | Fit record for an opt-in activity-refit row. The silicate candidate records its A-only refit; the `mgsio-candidate` records the joint Mg2SiO4 A/B fit, fitted `fit_source_refs`, weighting, objective, and parameter bounds. Descriptive metadata only; coefficients in A/B are used by the solver. |
| calorimetry_re_solve_candidate | string | No | Describes a conditional thermochemical re-solve candidate. Provenance only; the loader does not alter the coefficients from this field. |
| T_domain_K | array of two numbers | Yes | Inclusive [low, high] Kelvin run limit for this active complex. Outside it the solver refuses unless extrapolation is allowed; it is not an accuracy certificate. |
| T_domain_basis | string | Yes | Evidence or policy basis for the declared runtime interval, such as the SF04-exercised interval or a JANAF regression interval. The loader stores the string but does not interpret its wording. |
| T_domain_paper_demonstrated_K | array of two numbers | No | Temperature interval demonstrated by the cited paper. The loader preserves it and the kernel adds a predict-and-flag label when T is outside it but inside T_domain_K. It is never a refusal gate; if absent, that row cannot produce this flag. |
| complex | string | Yes | Unique complex/species name. It becomes the kernel reaction name and must be unique across all published and extension rows. |
| coverage | string | Required for D066 rows | Nonpublished row coverage class. D066 rows use `D-carried-published`, `D-translated-d066`, `D-reference-unknown`, or `D-e25-kcaalsi2o7`; the loader validates the label against the complex name. |
| delta_H_fusion_kJ_mol | number | No | Fusion enthalpy used in a thermo construction, in kJ/mol, when the row was built from a liquid/metastable-liquid construction. |
| derivation | string | No | Reaction, reference-state, and coefficient-derivation narrative. The loader does not parse it. |
| d066_source_row | object | Required for D066 rows | Lineage to the frozen v1.0.2 source row: `pack` is `imcc-sf04-v1.0.2.json` and `row` is the matching source row number. The D066 loader checks both values. |
| enthalpy_flag | string | No | Enthalpy-closure status for the row, such as not_closable. The loader preserves it as provenance. |
| fit_metadata | object | No | Regression grid, point count, fit residuals, direct spot checks, or related fit diagnostics. |
| flags | array of strings | No | Row-level evidence or policy flags, such as reference_unknown or kcaalsi2o7_out_of_liquid_domain. |
| fusion_entropy_estimate_J_mol_K | number | No | Provisional class-C fusion-entropy estimate for the liquid associate, in J/(mol K). The Sr candidate uses 8.297530569 J/(mol formula atom K) times the complex's formula-atom count; the loader does not use this recorded construction input at runtime. |
| fusion_transition_K | number | No | Fusion transition temperature used by the row's thermodynamic construction, in kelvin. |
| inactive_reason | non-empty string | Required when active is false | Reason the core row is disabled. It is required only with active: false; the loader rejects it when active is true or absent. |
| janaf_liquid_table_range_K | array of two numbers | No | Temperature range represented by the cited JANAF liquid table, in kelvin. |
| janaf_range_caveat | string or null | No | Caveat about liquid-table range, metastable/supercooled liquid values, or related table interpretation. |
| k_translation | object | No | Provenance for a K-complex reference translation, including the reference basis, fitted coefficient deltas, residuals, absolute-complex-G error, and tolerance. The solver uses A and B, not this record. |
| merge_action | string | No | Extension-overlay action such as replace-same-name-published-fit. It records merge intent; the production loader does not apply it. |
| metastable_liquid_construction | string | No | Details of how a liquid standard state was constructed below a fusion transition. |
| nu | object mapping parent names to numbers | Yes | Stoichiometric vector for the reaction. Missing base-parent names are treated as zero; unknown names are refused. Values are converted through exact rational parsing before the kernel matrix is built. |
| phase_basis | string | No | Phase or standard-state basis used for the row, for example an explicit liquid or metastable liquid construction. |
| provenance_class | string | No for base rows; fixed for S/P extension rows | Row-level provenance label. Base rows are not required by load_datapack() to use a particular label, but extension rows are required to use extension-compound-thermo. |
| reaction | string | No | Human-readable balanced reaction corresponding to nu, normally using liquid parent and complex reference states. |
| replaces_published_fit | object | No | Prior published coefficient record replaced by an extension overlay. Shipped objects contain prior A, B, source, and source_provenance_class. |
| row | number | No | Stable/display row number from the source or pack record. It is not used as the array index by the loader. |
| source | string | No | Primary source URL or source identifier for the row. |
| source_refs | array of strings | No | D066 v3 provenance keys into the top-level `sources` object. Every D066 v3 row has at least one reference; the loader does not use these references in numerical evaluation. |
| standard_state_refit | object | No | Audit record for association coefficients re-referenced to candidate parent standards. It records affected parents, the row's fit interval and method, maximum absolute log10 K residual in dex, and whether the 0.01-dex threshold is exceeded; the active `A` and `B` fields contain the refit. |
| source_access_copy | string | No | Access-copy URL for a supporting source, used by one extension row. Its semantics are provenance metadata only. |
| source_compilation | string | No | Name/edition of the supporting thermochemical compilation, used by one extension row. |
| source_provenance_class | string | No | Provenance class of the source being replaced or compared, distinct from this row's provenance_class. |
| source_ref_cited_by_paper | string | No | Source named by the cited paper for the row or fit. |
| source_tables | string | No | Table/page identifiers used for a compound and its parents, used by one extension row. |
| supersedes | object | No | Earlier row/fit record superseded by this row; shipped objects contain prior A, B, and source. |
| transcription_note | string | No | Note about OCR, visual transcription, or a field-level source-reading decision. |
| translation_candidates | object | No | Provenance-only candidate coefficients for rows whose K2O reference is unknown. These candidates are never used by the solver. |

The loader uses only the coefficient, stoichiometry, name, and declared-domain
fields needed to construct the kernel object. It does not validate that
reaction balances nu, that a URL resolves, that a provenance description
matches its class, or that optional metadata objects have a particular shape.
That is intentional: these records are audit evidence, not a second runtime
schema.

## 4. Provenance values and splits

The active rows use these five provenance_class values:

| Value | Meaning evidenced by the shipped packs |
|---|---|
| authority_by_publication | Coefficients retained from the published authority (the FC87/SF04 publication record), rather than recomputed from the local JANAF exercise. The base and ext-v4 packs contain 28 such rows. |
| janaf_direct_liquid | Coefficients regressed directly from explicit JANAF liquid-standard-state tables. The base and ext-v4 packs contain 9 such rows: rows 1–6, 24, 25, and 31. |
| partial_non_janaf_direct_liquid | The KAlO2 row (row 35): a direct liquid compilation through Glushko/Gurvich as cited by FC87, not a complete modern JANAF direct-liquid row. The pack records the limitation rather than silently upgrading the class. |
| published-imcc | Coarse label used by the retired ext-v1, ext-v2, and ext-v3 records for the 30 carried-forward published rows. It intentionally collapses the finer authority/JANAF/partial distinction. |
| extension-compound-thermo | Thermochemical coefficients added or overlaid by the extension work. The retired ext-v1/v2/v3 records used it for their 8/9/8 extension rows; ext-v4 uses it in its nested S/P extension rows. |

For v1.0.2 and ext-v4, provenance_split reports
authority_by_publication: 28, janaf_direct_liquid: 9, and
partial_non_janaf_direct_liquid: 1, with a note identifying the JANAF
consistency-check rows and the KAlO2 limitation. For the retired ext-v1 through
ext-v3 records,
`provenance_split` is two prose mappings: `published` describes the 30
carried-forward rows as `published-imcc`, and `extension` describes the
extension rows as `extension-compound-thermo`. The 30/8, 30/9, and 30/8
counts are carried by the row arrays and `merge_semantics`, not by this
object. The inconsistency is documented as historical; the records are not
shipped and are retained only in Git history.

The loader does not compare provenance_split to row counts and does not
normalize these labels. A consumer auditing provenance should read both the
row-level class and the pack-level split.

D066 row coverage is separate from provenance_class. Its four translated K
rows use `D-translated-d066`; K2SiO3, K2Si2O5, and K2Si4O9 use
`D-reference-unknown` and remain active with the `reference_unknown` flag;
KCaAlSi2O7 uses `D-e25-kcaalsi2o7`; the 30 other core rows use
`D-carried-published`. These labels are nonpublished coverage classes. Each
D066 row's `d066_source_row` points to its row in imcc-sf04-v1.0.2.json.

The translated coefficients use an approximate A+B/T refit over 1700–3000 K.
Its maximum absolute-complex-G error is about 1.21 kJ/mol, and at 1700 K the
fit error is about 87% of the small local reference shift. The recorded
0.4-dex tolerance is the K2O(l) source-uncertainty budget, not a fit-precision
claim. The `k_translation` provenance records these errors, the coefficient
deltas, and the signed residuals at both domain endpoints.

## 5. Base packs, overlays, screens, and gas-only inventory

The base imcc-sf04-v1.0.2.json has eight parent oxides and 38 active
published-core rows. The retired ext-v1 and ext-v3 records described an overlay
in which 30 published rows were carried forward and 8 same-name fits were
replaced by extension rows; their merge_semantics.mode was
replace-by-complex-name, with no novel active complex. The retired ext-v2 record
added a research-only CoO parent and Co2SiO4 complex, giving 39 rows; its own
metadata said that the research loader constructed it directly while the
production load_datapack() remains fixed at eight parents and 38 rows.

The retired ext-v3 record added 13 screens and a ten-entry gas_only_inventory
without making those candidates active reaction rows. Each v3 screen was marked
certification: denied, had an explicit opt-in activation_gate, and was
no_complexes: true and one_at_a_time: true. The candidates included B, Ba, Co,
Cr, Cu, Li, Mo, Nb, Pb, Sr, V, W, and Zr oxide scenarios. The v3 gas inventory
recorded P and S gas species such as P, PO, P4O6, PO2, P4O10, S, SO, S2O, SO2,
and SO3; listing one did not add it to parents or make it acceptable to
evaluate().

Ext-v4 is the published-identity S/P extension, shipped as version
1.0.2-ext-sp-2. The loader checks its core against the frozen published hash;
evaluate() also requires enable_sp_extension=True. Its extension is explicitly
uncertified (`certification: denied`) and records that redox and sulfur-
solubility behavior remain out of scope.

The default `load_datapack()` resource is the nonpublished D066 primary pack,
imcc-sf04-d066-v4.json. It includes the measured SiO2(l) and Na2O(l) heat
capacities. D066 v5 remains loadable by version or path and adds five
Hess-cycle association A refits with B held fixed. D066 v1–v3 are also
available as historical packs. The
released historical model is D066 v1 paired with the condensate table shipped
at f55617a. Its sibling KCa sensitivity pack is
imcc-sf04-d066-v1-kcaalsi2o7.json; it is retained as a reproduction record
because D066 v5 disables the KCaAlSi2O7 row. The D066 S/P extension pack,
imcc-sf04-d066-ext-v1.json, carries the ext-v4 sp_extension unchanged and
requires `enable_sp_extension=True`. All three use model_id IMCC-SF04-D066 and
the loader validates their explicit 38-row core structure and row coverage.
The earlier SiO2/Na2O opt-in melt, redox, and condensate files remain available
under their candidate paths for callers that load those identifiers.
The published reproduction remains selectable as
imcc-sf04-v1.0.2.json. Pair that melt pack with the SF04-published gas
condensate table (`gas/gas-shomate.csv` plus
`packs/sf04-published/condensate.csv`) to reproduce the published LAM K2O(l)
gas pressures; the default D066 pack pairs with the packaged condensate.
The file `gas/condensate-feo-janaf-legacy.csv` keeps the other rows from the
previous condensate table and substitutes only its JANAF Fe-019 FeO(l) row.
The file `gas/condensate-sio2-na2o-janaf-legacy.csv` restores the prior
SiO2(l) and Na2O(l) rows; pair it with D066 v3 to reproduce the prior default.
Selecting the FeO legacy file with `load_gas_datapack(oxide_path=...)` restores
the gas FeO standard only; it does not restore melt associations or redox
thermochemistry. For the released historical model, use D066 v1 with the
f55617a condensate instead. The FeO legacy file is retained for explicit Fe-019
gas comparisons and the source-pinned element-status regression.

The ext-v1, ext-v2, and ext-v3 records are retired and no longer shipped:
ext-v1 and ext-v3 fail the frozen canonical hash, while ext-v2 fails the fixed
parent-basis check because it includes CoO. Git history retains them as
research records. The current default melt pack is
`imcc-sf04-d066-v4.json`; D066 v1–v5 remain loadable by version or path. The
redox default is `openimcc-redox-v6.json`. Redox v1–v5 and the earlier
candidate packs remain loadable as historical packs. The complete shipped
pack list is recorded in
`src/openimcc/data/packs/MANIFEST.json`.

The nested screen and gas-inventory fields are descriptive only; the loader
does not read any of these fields or activate the candidates.

| Key | JSON type in shipped packs | Runtime use | Meaning |
|---|---|---|---|
| T_range_K | array of numbers | Not read | Temperature range recorded for a gas-only inventory species, in kelvin. |
| activity_basis | string | Not read | Basis on which a screen activity value is stated. |
| activity_semantics | string | Not read | Interpretation of the screen activity or activity coefficient. |
| alternative_endmembers_not_activated | array | Not read | Alternative endmembers considered but deliberately left inactive. |
| activation_gate | object | Not read | Explicit opt-in gate recorded for a screen candidate; it does not activate the candidate in the current solver. |
| cation | string | Not read | Cation represented by a screen or gas-only inventory record. |
| companion_crl_table_id | string | Not read | Identifier for the companion condensed/reaction-limit table. |
| component_atoms | object | Not read | Element-count mapping for the screened component formula. |
| component_formula | string | Not read | Formula of the screened component. |
| condensed_formation_gibbs_grid | array of objects | Not read | Condensed-phase formation-Gibbs values and source checks over a temperature grid. |
| condensed_phase_contract | string | Not read | Contract or policy for the screened condensed phase. |
| condensed_table_id | string | Not read | Identifier for the condensed-phase source table. |
| condensed_table_range_K | array of numbers | Not read | Temperature range of the condensed-phase source table, in kelvin. |
| datapack_version | string | Not read | Datapack version associated with the screen record. |
| evidence_class | string | Not read | Evidence classification assigned to the screen candidate. |
| fusion | object | Not read | Fusion-transition evidence record for the screen candidate. |
| fusion_construction_used | boolean | Not read | Whether a fusion construction was used in the screen calculation. |
| fusion_derivation_role | string | Not read | Role of fusion data in deriving the screen candidate's values. |
| fusion_stability_boundary_K | number or string | Not read | Fusion or stability boundary recorded for the screen, in kelvin when numeric. |
| gamma | number | Not read | Screen activity-coefficient value or proxy recorded by the research screen. |
| gas_channels | array of objects | Not read | Candidate gas-channel records associated with a screen. |
| input_basis | string | Not read | Composition or activity basis used by the screen calculation. |
| melt_disposition | string | Not read | Disposition of the gas-only species in the melt specification; shipped entries say gas inventory only. |
| model_id | string | Not read in screen entries | Identity label copied into the screen record; it does not label or load the runtime model. |
| no_complexes | boolean | Not read | Screen declaration that no melt complex rows are activated. |
| one_at_a_time | boolean | Not read | Screen declaration that the candidate was evaluated one at a time. |
| oxide_hosting_assumption | string | Not read | Assumption about which oxide hosts the screened cation. |
| phase_mapping | string | Not read | Mapping from the screened component to its modeled phase. |
| range_caveat | string | Not read | Caveat about the temperature or source range of the screen. |
| redox_warning | string | Not read | Redox limitation recorded for the screen candidate. |
| screen_id | string | Not read | Stable identifier for a screen candidate. |
| source_identity | string | Not read | Source identity label for the screen record. |
| species | string | Not read | Gas species recorded in the gas-only inventory. |
| T_domain_K | array of numbers | Not read in screen entries | Candidate temperature interval recorded for the screen; unlike an active row's field, it is not a solver domain gate. |
| uncertainty | string | Not read | Uncertainty statement for the screen candidate. |

The extension-overlay bookkeeping fields are also metadata only; no loader or
kernel path applies their merge instructions.

| Key | JSON type in shipped packs | Runtime use | Meaning |
|---|---|---|---|
| extension | string | Not read | Prose `provenance_split` description of the extension rows in the retired ext-v1 through ext-v3 records. |
| extension_rows_active | integer | Not read | Number of extension rows described as active by the overlay record. |
| mode | string | Not read | Overlay mode, such as `replace-by-complex-name`. |
| note | string | Not read | Note attached to the numeric `provenance_split` in v1.0.2 and ext-v4. |
| novel_complexes_added | integer | Not read | Count of novel complexes added by an overlay. |
| published | string | Not read | Prose `provenance_split` description of the carried-forward published rows in the retired ext-v1 through ext-v3 records. |
| published_fits_replaced | integer | Not read | Count of published fits replaced by an overlay. |
| published_rows_carried_forward | integer | Not read | Count of published rows carried forward by an overlay. |
| reason | string | Not read | Rationale for the overlay bookkeeping. |
| research_loader | string | Not read | Loader or construction path named by the retired ext-v2 research record. |
| runtime_pack_rows | integer | Not read | Runtime row count recorded by the overlay metadata. |

## 6. Domains and extrapolation

T_domain_K and T_domain_paper_demonstrated_K are intentionally different:

* T_domain_K is the inclusive run limit. Every row in the default D066 v4
  pack has [1700, 3000] K. It is checked only for rows whose parent oxides
  are all present; outside that interval the solver refuses unless
  extrapolation is allowed. This interval is not an accuracy certificate.
  Extension thermo rows may declare a different interval, such as [400, 1500]
  K.
* T_domain_paper_demonstrated_K records the span demonstrated by the cited
  paper. In the default v4 pack, 34 of 38 rows have [2500, 3500] K. The loader
  keeps it separately from ImccDatapack.domains. When T is inside T_domain_K
  but outside this paper interval, the result carries a
  `paper-demonstrated-window` flag naming the active rows; the number is kept.
  The three active rows without a paper interval are K2SiO3 (row 31), K2Si2O5
  (row 32), and K2Si4O9 (row 37); they are never flagged. KCaAlSi2O7 (row 38)
  also has no interval but is inactive. All 38 rows have `accuracy_band: null`.
  The [2500, 3500] K span is the FC87 study range (abstract, p. 207); FC87
  Table 3 (p. 211) gives the fits without a separate range. The four rows
  without a paper interval come from SF04 Table 2 (p. 218), not FC87.

For each active complex, solve_imcc_sf04() compares T_K with its T_domain_K,
inclusively. Outside that declared interval it raises
ImccTOutsideDatapackDomainError unless allow_extrapolation=True; with the
flag, it evaluates the same A + B/T_K fit and sets the result's extrapolated
flag. A temperature outside the paper-demonstrated interval but inside the
declared interval is not refused and is not marked `extrapolated`; it carries
the separate paper-window flag. A row whose required parent is absent is
inactive and does not impose either domain check.

## 7. What load_datapack() validates

The loader returns ImccMalformedDatapackError (code
imcc_malformed_datapack) for the normal file/schema refusals below. It does
not silently repair a pack.

### JSON, identity, and published core

1. The path must exist and contain valid JSON. A missing file, JSON decode
   failure, or JSON root that is not an object is a malformed-datapack refusal.
2. imcc_sf04_datapack_version must be a non-empty string.
3. parents must match the canonical basis for the identity: the eight parent
   names and order shown in the top-level table for published and D066 packs,
   or those eight followed by SrO for the opt-in Sr candidate.
4. If model_id is absent, it defaults to IMCC-SF04. The published identity may
   include sp_extension only as IMCC-SF04-EXT. IMCC-SF04-D066 may be loaded
   with or without sp_extension, and keeps its D066 identity in either case.
   IMCC-SF04-D066-SR-CANDIDATE is a separate opt-in identity with the exact
   seven-row Sr suffix and nine-parent basis; it does not alter the default.
5. Published identities require exactly 38 core row objects and validate the
   active/inactive_reason fields before checking their canonical hash. D066
   uses its own structural check: the 38 complex names and row numbers must
   match the frozen SF04 set and order; coverage labels and v1.0.2 row lineage
   must match each complex; active must be boolean when present; and an
   inactive row requires a non-empty inactive_reason. For model_id
   `IMCC-SF04-D066`, only KCaAlSi2O7 may be inactive at version
   `1.0.6-d066-v4`. A different version may declare additional inactive
   core rows only when it carries a non-empty `candidate_provenance` object.
   This rule does not apply to `IMCC-SF04-D066-EXCESS-CANDIDATE`. Additional
   inactive rows remain part of the frozen 38-row record and binding digest,
   then are filtered from the solver pack.
6. For the published identity, the loader builds a canonical core payload by
   removing model_id and sp_extension, forcing model_id to IMCC-SF04, and (for
   IMCC-SF04-EXT) using the version prefix before -ext-sp-. It sorts object
   keys and normalizes JSON numbers before hashing. The result must equal the
   frozen published identity SHA-256:

~~~text
ae979b68295f6e653fb1c37d6b381f06cb0be8d4c5b421e673420a6e4596357c
~~~

Canonicalization failure or a mismatch is a malformed-datapack refusal.
This is a core-integrity proof for published identities. D066 is explicitly
nonpublished and is protected by its row-set, coverage, and lineage checks;
it does not claim this proof. Both paths have a separate per-pack binding
identity and raw-byte hash in MANIFEST.json described below.

The loaded pack also exposes `binding_digest` on `ImccLoadedDatapack` and its
kernel `ImccDatapack`; adapter result labels include the same value in their
identity mapping. For JSON-loaded packs, it is SHA-256 over the complete parsed
manifest with the effective `model_id` and original version, including
`sp_extension` when present. Explicit research labels use the same canonical
encoder over the kernel content that determines results: model and version,
ordered parent and complex names, `nu`, `A`, `B`, declared and paper domains,
and coverage. Array values are converted in index order to Python binary64
values; the encoder's shortest round-trip decimal representation preserves
each nonzero coefficient while remaining independent of array byte order.
It normalizes both `-0.0` and `+0.0` to `0`, so packs differing only in the
sign of a zero have the same binding digest.
`identity_is_proven` reports that the published-core integrity gate was
passed. A research-labelled pack has a binding digest and can be evaluated,
but does not claim that published proof.

For a pack with inactive core rows, the binding digest still covers the full
source manifest. After loading, `ImccDatapack.coverage` contains only the
parents and active complexes, matching the solver arrays; inactive-row
provenance remains available through `ImccLoadedDatapack.inactive_rows`.

### S/P extension checks

When sp_extension is present, it must be an object with:

* enable_flag == "enable_sp_extension";
* tier == "EXT-SP";
* certification == "denied";
* parents == ["S", "P2O5"];
* a non-empty list in rows whose entries are objects;
* for every extension row, provenance_class == "extension-compound-thermo",
  tier == "EXT-SP", certification == "denied", and a dictionary provenance
  with non-empty string source and table_id fields.

If an extension row has a dictionary nu, its keys must be among the eight
base parents plus S and P2O5, and at least one of S/P2O5 must have a positive
exact-rational value. The common row checks below then apply to the extension
rows as well. Each failed check is an ImccMalformedDatapackError.

### Common row and kernel-object checks

Every published or extension row must have:

* a string complex, and unique complex names across the complete loaded pack;
* an object nu; unknown parent names produce ImccMalformedDatapackError,
  while omitted known parent names mean zero;
* numeric Python JSON numbers for A and B;
* a two-element numeric T_domain_K list; and
* a string T_domain_basis.

The loader converts the row vectors into a parent-by-complex matrix and
constructs ImccDatapack. Its constructor additionally refuses with ordinary
ValueError if the matrix is not 2-D, shapes do not agree, a nu coefficient
is non-finite or negative, a complex column is all zero, A/B is non-finite, or
a domain endpoint is non-finite. For extension rows, the loader converts the
non-finite A/B and domain refusals to ImccMalformedDatapackError before
construction, matching the published-pack refusal class. Inverted but finite
domain endpoints are retained and will fail the later temperature gate rather
than being rejected here. An invalid nu scalar can also surface the built-in
TypeError/ValueError from exact-rational parsing; it is not converted to the
custom refusal.

Finally, published identity labeling checks that parent and reaction names are
globally unique, coverage labels exactly match all species, and every coverage
label is a non-empty string. A published claim requires the frozen hash, the
exact frozen published species set, and—only for plain IMCC-SF04—exactly
eight parents and 38 complexes. These internal identity failures surface as
ValueError; normal JSON failures have already been converted to
ImccMalformedDatapackError.

No loader validation is performed for created, errata, model,
pack_arithmetic, provenance_split, screens, sources, spec, transcription,
merge_semantics, or gas_only_inventory. Unknown top-level metadata can still
change the canonical published hash and therefore make a published pack fail
the identity check.

## 8. Evaluation-time refusals after loading

Temperature and composition are not load-time properties. The following
checks happen when evaluate() delegates to the kernel:

| Condition | Refusal or result |
|---|---|
| An unlabelled raw ImccDatapack has no binding identity | ImccUnprovenDatapackError; use load_datapack() or explicitly label a research pack. |
| A composition mapping or extra_mol value is not a number (for example a string or None) | ImccCompositionIncompleteError, code imcc_composition_incomplete, with "<entry> is not a number: <value>" naming the key (an integer beyond float range gives "<entry> is too large to represent as a float"). Checked first, with the finiteness check, so it precedes every other composition screen. |
| A composition mapping contains a non-finite value (nan or ±inf) | ImccCompositionIncompleteError, code imcc_composition_incomplete, with "composition contains non-finite values". Checked before the ferric, S/P extension, and outside-domain screens, including for non-parent keys such as Fe2O3, S, and P2O5. |
| Finite nonzero S/P names are supplied without an ext pack and explicit enablement, or an ext pack is used without enable_sp_extension=True | ImccSPComponentRequiresExtensionError, code imcc_sp_extension_required. Only finite nonzero S/P values count as supplied; on a plain pack, a zero-valued S/P mapping key remains an unknown component and raises ImccComponentOutsideDomainError. The flag does not widen a plain pack. |
| basis_type is not mol or wt, vector is not 1-D, has the wrong length, is non-finite, negative, or sums to zero | ImccCompositionIncompleteError. An overlong vector on a plain pack is intercepted earlier by the S/P gate and raises ImccSPComponentRequiresExtensionError; an overlong vector on an enabled extension pack raises ImccComponentOutsideDomainError. |
| An enabled S/P pack receives only S and P2O5 with positive values | ImccCompositionIncompleteError because the total supplied moles are positive but the canonical eight-oxide composition total is zero. |
| Mapping contains Fe2O3 with a finite nonzero value | ImccFerricInputUnsupportedError; the caller must convert to FeO under its redox model. Non-finite mapping values are refused by the preceding row. |
| Mapping or extra_mol contains another component outside the loaded parent basis | ImccComponentOutsideDomainError. |
| Declared basis is non-positive, non-finite (nan or ±inf), or differs from the input sum by more than 1e-6 relative | ImccCompositionIncompleteError, with the message naming the basis. A non-finite basis is caught here explicitly: an ordered check such as `basis <= 0` admits nan and inf under IEEE 754. If no basis is supplied, the input sum is used; a finite vector whose implicit parent total is non-finite is refused as "parent mole total is not finite," not as a declared-basis error. Weight input is converted to moles before the kernel call. |
| A loaded pack has `mqm_candidate`, but its MgO–SiO₂ parent feed is not effectively binary (both positive, combined amount >= 0.98 of total parent moles, and each other parent < 0.01 of total parent moles) | ImccMQMCandidateOutOfScopeError, code `imcc_mqm_candidate_binary_only`; the Wu MQM candidate is binary-only and multicomponent melts need a multicomponent extension. |
| The canonical eight-oxide alkali fraction X_Me2O = (n_Na2O+n_K2O)/sum(n_canonical_oxide) exceeds 0.5 beyond the boundary comparison slack | A full-basis analysis raises ImccCompositionOutsideValidatedEnvelopeError, code imcc_composition_outside_validated_envelope, unless allow_out_of_envelope=True; then the result is marked outside_validated. An input made only from canonical in-basis oxides, with at least one oxide absent, is evaluated by default and marked outside_validated. The boundary is inclusive within 1e-5 relative slack so rounded wt% input is not refused. |
| The solved free x*(SiO2) is below 1.910055e-3 of nominal x(SiO2) | The number is kept and the result carries a `species-coverage-edge` flag naming the solved silica-sink family (the non-silica cations holding at least 20% of bound silica); this detects acid-sink exhaustion rather than refusing the solve. The continuous `acid_sink_ratio` remains visible. |
| Na2O or K2O is nonzero | The result carries the Hastie 1981 KEMS case-4 bias measured for the loaded pack, or says that bias has not been evaluated for that pack; no coefficient correction is applied. |
| Effectively binary CaO–SiO2 after wt→mol conversion: (n_CaO + n_SiO2) / sum(n) >= 0.98 and every other parent is below 0.01 of the parent-mole total, with sub-basis x(CaO) = n_CaO / (n_CaO + n_SiO2) in [0.42, 0.70] and T in [1873, 1933] K | The number is kept and no coefficient correction is applied. For the scored D066 v5 identity the result carries one `cao-sio2-activity-bias` notice: `moderate` for x(CaO) in [0.42, 0.56), citing Kume 2000 and Omori–Sanbongi 1961 low silica activity; the new pack raises predicted log10(a(SiO2)) by 0.045–0.410 dex over x(CaO)=0.42–0.56 at 1873–1933 K, and prior D066 v4 residual magnitudes are not inherited as v5 scores. `strong` for x(CaO) in [0.56, 0.70], near Ca2SiO4 with no Ca3SiO5 associate: Stolyarova 1991 Table IIb is about 0.6–1.0 dex low, but that absolute scale conflicts with Table Ib. Prior D066 v4 residuals are not carried as v5 scores; D066 v5 shifts predicted log10(a(SiO2)) non-monotonically by 0.076–0.479 dex, peaking near x(CaO)=0.614. Any other loaded identity inside this gate carries `cao-sio2-activity-bias-unscored` instead and does not inherit those residuals. The x(CaO) and T endpoints written as closed are inclusive; x(CaO)=0.56 is strong. The notice is absent below x(CaO)=0.42, above 0.70, below 1873 K, or above 1933 K, including the unvalidated 1973 K map. A parent at exactly 0.01 of the parent-mole total, or a CaO+SiO2 share below 0.98, is not effectively binary. |
| T_K is not finite or is not positive | ImccTOutsideDatapackDomainError. |
| An active row is outside its T_domain_K | ImccTOutsideDatapackDomainError, unless allow_extrapolation=True; then the result is marked extrapolated. |
| extra_mol has a non-finite amount (nan or ±inf) | ImccCompositionIncompleteError naming the non-finite amount. Checked first, before the S/P extension gate, zero-skip, sign check, and ferric screen, so a non-finite `Fe2O3` or S/P amount is reported as non-finite rather than as another refusal. |
| extra_mol has negative nonzero moles | ImccCompositionIncompleteError from the sign check, including negative `Fe2O3`. A positive `Fe2O3` extra is the ferric refusal; another positive extra is a component-outside-domain refusal. |
| tol is not convertible to float | built-in TypeError, because `float(tol)` is called outside the guarded `max_iter` conversion. |
| tol is non-positive or non-finite, or max_iter is non-finite/non-numeric (including an integer too large to convert to float) | built-in ValueError. A finite max_iter <= 0 reaches the solver and produces ImccNonconvergenceError. |
| The parent-balance solve produces non-finite residuals, misses the tolerance within its evaluation budget, or cannot complete continuation | ImccNonconvergenceError with diagnostics. |

The edge cut is the geometric mean of two measured bounds: the largest
1473 K edge-shoulder ratio below the validated floor that must be flagged,
`1.864382e-3` (K2O-SiO2 at X = 0.494, +1.40 dex against the linear bridge),
and the smallest strict-path validated ratio, `1.956846e-3`
(`kume2000_s145`, 1823 K). The scan used both overrides at X = 0.450 through
0.500 in 0.001 steps. At 1473 K, K X = 0.493 is `2.183642e-3` and +1.33 dex
but is above the floor; K X = 0.494, 0.495, and 0.496 are
`1.864382e-3`, `1.547655e-3`, and `1.233415e-3` with +1.40, +1.47, and
+1.57 dex residuals. Na first falls below the floor at X = 0.498,
`1.644304e-3`, +0.64 dex. The 1373/1573 K checks first fall below the floor
at K X = 0.493/0.495 with ratios `1.762926e-3`/`1.863152e-3`, and at Na
X = 0.498 with `1.410644e-3`/`1.879865e-3`; all remain below the selected
cut. The geometric mean is `1.910055e-3`, inside
(`1.864382e-3`, `1.956846e-3`).

This is an irreducible limitation: above the validated floor, the alkali
shoulder cannot be separated from a validated composition by this ratio alone.
K2O-SiO2 at X = 0.493 has ratio `2.183642e-3` and misses by +1.33 dex; at
X = 0.48 it is `6.588448e-3` and +0.87 dex; at X = 0.457 it is
`1.587897e-2` and +0.52 dex. Therefore no edge flag does not mean accurate.
The cut sits below the validated floor, so a narrow band remains between them: a
50-step fill finds K2O-SiO2 at X = 0.49372 (1473 K) with ratio `1.953518e-3`, between
the cut and the floor, missing by +1.38 dex with no edge flag. Closing that band would
mean setting the cut exactly at the one validated composition that defines the floor,
with zero margin, so it is left open and stated here instead. The ratio varies
continuously along the alkali shoulder; no single cut separates it from the validated
compositions, so treat any alkali-rich binary with `acid_sink_ratio` below about `2e-2`
with caution whether or not it is flagged.
Use `acid_sink_ratio` as an exhaustion indicator near the lower edge; use the
activity or residual diagnostics, including `acid_sink_ratio` alongside them,
for compositions above the validated floor. The equimolar eight-oxide melt at
X_Me2O = 0.25 has ratio `8.988617e-4`; its solved bound silica is 72.5% in
K–Ca–Al complexes, so its flag names the `K–Ca–Al silicate` family rather than
the input's generic basic oxides.

The composition envelope is therefore a validated model-use boundary, not a
property of the JSON schema. T_domain_paper_demonstrated_K is likewise an
audit statement, not a second solver gate.

## 9. Integrity and versioning

tools/packmanifest.py is the raw-file drift detector. It scans every JSON
pack except MANIFEST.json, computes SHA-256 over the exact file bytes (not a
parsed/reformatted representation), and records the file name, hash, byte
count, model/version, active-row count, screened count, provenance counts, and
provenance_split in src/openimcc/data/packs/MANIFEST.json.

Run:

~~~bash
python tools/packmanifest.py --check
~~~

--check reports a nonzero result for a new, changed, or removed pack. Use
--write only after an intentional, reviewed new version or pack addition.
The raw-byte hash catches changes that canonical semantic hashing could hide,
including key order, whitespace, and float representation. The loader's
frozen canonical hash catches drift in the published identity independently.

Never edit a shipped pack in place while keeping its version unchanged. A
coefficient edit moves every mass-action constant, activity, and downstream
residual while leaving consumers that pin only the version believing they are
running the old data. Create a new version, update the manifest deliberately,
and explain the provenance/change in the same change set.

## 10. Minimal worked example

The smallest loadable published pack is not a tiny JSON object: the current
loader requires the complete frozen 38-row core and its canonical hash. The
following is an annotated excerpt from
src/openimcc/data/packs/imcc-sf04-v1.0.2.json; the real file contains all
top-level metadata keys carried by that file and all 38 rows.

~~~json
{
  "imcc_sf04_datapack_version": "1.0.2",
  "parents": ["SiO2", "MgO", "FeO", "CaO", "Al2O3", "TiO2", "Na2O", "K2O"],
  "rows": [
    {
      "row": 1,
      "complex": "Mg2SiO4",
      "reaction": "2 MgO(liq) + SiO2(liq) = Mg2SiO4(liq)",
      "nu": {"SiO2": 1, "MgO": 2},
      "A": -0.94,
      "B": 7434,
      "T_domain_K": [1700, 3000],
      "T_domain_basis": "sf04-exercised-ADOPTED ..."
    }
    // 37 more complete active rows follow in the real file.
  ]
}
~~~

Load and evaluate the complete file:

~~~python
from openimcc import evaluate, load_datapack

pack = load_datapack("src/openimcc/data/packs/imcc-sf04-v1.0.2.json")
result = evaluate(
    {"SiO2": 0.45, "MgO": 0.10, "CaO": 0.15, "Al2O3": 0.15, "FeO": 0.15},
    1800.0,
    pack,
)
print(pack.model_id, pack.version, result.D)
~~~

This loads as IMCC-SF04, version 1.0.2, and evaluates in the declared
temperature interval. The reference run returned D = 1.983671832299221.

## Evidence limits

The loader gives no runtime semantics to descriptive fields such as
extension_wave, merge_semantics, or transcription, beyond the explicit
values and structures recorded in the shipped files. Their prose meanings
are therefore documented as pack metadata, not promoted into an invented
schema contract. No unresolved metadata meaning prevents a reader from
predicting whether the current loader accepts a pack.

## Redox thermochemistry component

`openimcc-redox-v6.json` (`1.8.0`) is the default, separate, versioned
thermochemistry component. It retains the Cr correction and adds Sr, Li, Zn,
and Yb associate rows. The previous byte-immutable identity,
`openimcc-redox-v5.json` (`1.8.0-cr-candidate`), remains loadable for
reproduction. The older Cr-only default,
`openimcc-redox-cr-candidate-v4.json` (`1.7.0-cr-candidate`), redox v4
(`1.7.0`), and redox v1–v3 also remain available as historical versions.
The legacy `load_datapack()` path does not load it and the legacy eight-parent
pack identity remains unchanged. `openimcc.redox_pack.load_redox_pack()` reads
this schema and validates the N-parent registry, row balances, reference-state
terms, ranges, provenance, and canonical content digest.

The component digest is SHA-256 of UTF-8 JSON serialized with sorted keys,
compact separators, and unescaped Unicode, after removing
`canonical_content_digest`. It is exposed as `RedoxPack.canonical_digest`.
The file's ordinary byte digest is also listed in `MANIFEST.json`; those two
digests answer different questions. The canonical digest is a stable component
identity independent of JSON whitespace, while the manifest catches any byte
change.

The Cr-only default and opt-in Ti and combined Cr+Ti packs keep anchor datasets
separate from held-out checks in `dataset_provenance`. Their current files and
the earlier frozen versions are identified by `role`, `family`, and
`superseded_by` in `MANIFEST.json`; the same registry identifies the current
FeO-liquid and other candidate families. Candidate-only composition-conditioned
rows have no composition-independent Gibbs function; their effective K values
are solved with the melt rows through a fixed point. The Cr-only default
retains its 1 bar, 1673–1773 K evidence-domain flags; its Cr₂O₃(l) parent is a
formula basis and is not Gibbs-evaluated by the redox pack.

Top-level redox fields:

| Key | JSON type | Meaning |
|---|---|---|
| schema | string | Versioned schema identifier, currently `openimcc-redox-pack.v2`. |
| version | string | Version of this thermochemistry component. |
| errata | array of objects | Pack-specific correction records with `change`, `date`, and `version`; present on redox versions that revise shipped thermochemistry. |
| candidate_only | boolean | Feature-validation marker required for the composition-conditioned Cr effective-K row. It also applies to the released v6 default and does not indicate the pack's release status. |
| dataset_provenance | object | Anchor datasets and held-out independent datasets for the composition-conditioned Cr effective-K row, each with citation, role, and source URL. |
| created | string | Date the component record was created. |
| model | string | Human-readable description of the component's reaction thermochemistry. |
| units | object | Explicit formula-unit, elemental-inventory, temperature, Gibbs-energy, band, and pressure units. |
| source_selection_rail | array of strings | Required evidence ordering: standard-state consistency, primary measurement, domain match, then systematic estimate. |
| canonical_content_digest | string | Canonical JSON SHA-256 checked by the redox loader and exposed on the loaded component. |
| parent_registry | array of objects | Ordered registry of every feedstock element, its parent oxide formula and valence, known melt valences, standard state, elemental reference state, and redox-row population status. Its length is not fixed at eight. |
| thermo_species | object | Standard-state species and their formula atoms, temperature range, provenance, band, and evaluator definition. |
| rows | array of objects | Balanced reaction rows; candidate packs also permit validated composition-conditioned effective-K rows without standard Gibbs terms. |

Each Fe-bearing `thermo_species` record declares non-negative
`ferric_fe_units` and `ferrous_fe_units` counts per formula unit. Their sum may
not exceed the formula's Fe count; linear combinations must reproduce the
counts of their constituents. Elemental iron reference species declare zero
of each count because they are not dissolved ferric or ferrous species.

Every row retains the ext-v4 reaction fields `reaction`, `nu`, and
`external_oxygen_stoich_product_positive`. Redox rows additionally declare
`role`, `reactants`, `products`, `standard_gibbs_terms`, `T_domain_K`,
`fit_residual`, `accuracy_band`, `band_basis`, `independent_check`,
`range_flags`, `provenance_class`, and `provenance`. `nu` is a
mapping from any registered parent oxide to the amount consumed per reaction;
there is no eight-parent ceiling. The signed external oxygen coefficient is
positive for product O2 and negative for reactant O2.

For a complex row, `nu` is expressed on the registered-parent basis. If its
balanced reaction consumes a previously registered complex, the loader expands
that reactant through its row when checking `nu`. The solver composes the
consumed complex's Gibbs relation into the parent-basis equilibrium constant.
Its oxygen fugacity shift is `(O_product - O_parent_basis)/2`, so oxygen
inherited from a pseudo-complex is retained even when the displayed reaction
has no external O2.

`standard_gibbs_terms` contains product-positive stoichiometric coefficients
over named `thermo_species`. The loader checks that these terms match the
reaction formula and that reactant and product atom totals balance. A species
may use the existing condensate φ evaluator, the existing JANAF Shomate
evaluator, or a linear/piecewise combination of those rows. The combination
forms do not define a new Gibbs function. Bands use kJ per mole of reaction;
standard Gibbs functions and reaction evaluation use J per mole.

The FeO1.5 row consumes one FeO parent and has oxygen coefficient -0.25:

~~~text
FeO(l) + 1/4 O2(g) = FeO1.5(l)
ln K' = ln K - nu_O2 * ln(fO2 / 1 bar) = ln K + lambda/4
~~~

Its product standard state is one half of the constructed Fe2O3(l) Gibbs
function. Its documented range flags retain the hypothetical fusion and
supercooled branches. Pure Fe uses the JANAF crystal row below 1809 K and the
JANAF liquid row at and above 1809 K, with reference activity one. The pack
also carries elemental Si(l), Cr(l), Ni(l), and Co(l) rows produced by the
existing condensate fitter; their presence does not activate alloy solute
rows.

The current registry has 17 feedstock elements. Each `parent_registry` record
declares `parent_oxidation_state` as an integer and `known_oxidation_states` as
a non-empty list of unique integers. The first records the element's state in
its parent oxide; the second lists states represented in silicate melts. The
loader checks these types and checks that oxide formulas balance the declared
parent state. FeO is populated as the Fe parent; other parent oxide records
retain their registered thermochemistry status until rows pass the same gate.

The redox species records use these schema fields:

| Key | JSON type | Meaning |
|---|---|---|
| formula_atoms | object | Element atom counts per formula unit, including fractional oxygen for a pseudo-complex. |
| ferric_fe_units | number | Ferric Fe atoms per formula unit; required on Fe-bearing species and validated against the formula and any combination terms. |
| ferrous_fe_units | number | Ferrous Fe atoms per formula unit; required on Fe-bearing species and validated against the formula and any combination terms. |
| evaluator | string | Existing φ-polynomial or JANAF Shomate evaluator, a linear/piecewise combination of named records, or the candidate-only `composition_conditioned_effective_k` formula record. |
| row | object | Coefficients consumed by the existing condensate φ or JANAF Shomate evaluator. |
| intervals | array of objects | Optional alternative to `row` for a fitted function with multiple contiguous intervals; each item has `T_domain_K` and `row`. |
| terms | array of objects | Product-positive species coefficients for a linear standard-state combination. |
| branches | array of objects | Temperature-selected species records for a piecewise standard state. |
| transition_temperature_K | number | Temperature used to select the piecewise standard-state branch. |
| reference_activity | number | Pure reference activity; the Fe metal reference is 1. |
| fit_residual | object or null | Fit residual only, with value, unit, target source, comparison method, temperature range, and in-sample/held-out designation. |
| accuracy_band | object or null | Source uncertainty or measured construction envelope, with value, unit, temperature domain, and coverage. |
| band_basis | object | Basis kind (`source_uncertainty`, `measured_construction`, `independent_measurement`, `fit_only`, or `none`), explanation, and provenance reference. |
| independent_check | object | Check status (`tested`, `lead`, `not_found`, or `not_applicable`), equilibrium, primary source, conditions, measured and predicted values, miss, miss-to-band ratio, and reason. Unknown quantities are null. |
| phase_or_construction | string | Phase and standard-state construction used for the reaction row; retained from the ext-v4 row convention. |
| method | string | Method used to assemble the reaction Gibbs function from named standard-state records. |
| uncertainty_note | string | Uncertainty covered by an accuracy band and any known unquantified contribution. |
| construction | object | Inputs, sources, fit range, and fallback flags for a constructed standard state. |
| fit_intervals_K | array of two-number arrays | Optional fitted intervals recorded for a constructed function that preserves a prior fit between added outer fits. |
| band_scope | string | States what the numeric construction band includes and any unquantified systematic error. |
| provenance | object | Source, URL, tier, and the reason for selecting that evidence. |
| selection_rationale | string | Evidence-specific explanation of the source choice under the declared source-selection rail. |
| parent_formula_atoms | object | Element atom counts in one parent oxide formula unit. |
| parent_oxidation_state | integer | Oxidation state of the registered element in its parent oxide. |
| known_oxidation_states | array of integers | Oxidation states known for the element in silicate melts; the loader requires a non-empty list without duplicates. |
| parent_standard_state | string | Phase or standard state assigned to the registered parent oxide. |
| elemental_reference_state | string | Elemental reference state registered for the parent element. |
| redox_thermochemistry_status | string | Whether this component currently contains a gated redox thermochemistry row for the parent. |
| role | string | Whether a row is a parent reference reaction or an active complex reaction. |
| reactants | object | Positive formula-unit stoichiometries on the left side of the balanced reaction. |
| products | object | Positive formula-unit stoichiometries on the right side of the balanced reaction. |
| standard_gibbs_terms | array of objects | Named standard-state Gibbs functions and product-positive coefficients used to evaluate reaction ΔG°. |
| composition_coefficients | object mapping oxide names to numbers | Legacy Cr-candidate form: candidate-only coefficients multiplying normalized single-cation oxide fractions. It bypasses Gibbs evaluation and must not be treated as a unary CrO standard state. |
| composition_term | object | Tagged candidate-only composition term. `linear_cation_fractions` accepts exactly `kind` and `coefficients` (the legacy Cr oxide keys). `optical_basicity` accepts exactly `kind`, `A`, `B_lambda`, `C_over_T`, and `lambda_range`; Berry et al. (2024)'s oxygen-weighted coefficient table is implemented by the evaluator. Unknown kinds and fields raise `RedoxCompositionTermError`. |
| range_flags | array of strings | Explicit range caveats, including metastable or supercooled branches. |

An evaluator record with one fitted interval may continue to use `row`; this
keeps existing pack records valid. A multi-interval record uses `intervals`
instead and must not also include `row`. Its intervals are ordered and
contiguous, begin and end at the species record's `T_domain_K` bounds, and
select the interval with the highest lower bound at a shared endpoint (the
last interval includes its upper endpoint). The species `T_domain_K` describes
the fitted-function bounds. A reaction row's separate `T_domain_K` remains the
evidence interval used to flag extrapolation in redox evaluation.

## Redox result fields

`RedoxResult.element_moles_by_oxidation_state` maps each present element to a
mapping from integer oxidation state to moles of atoms. Parent and MELT-pack
complex contributions use registered parent states and the melt pack's
parent stoichiometry. Redox-pack species use their valence-unit metadata.
Oxygen is counted at state -2. Fe metal is added at state 0, so summing all
states for an element, including Fe metal, conserves its input inventory (or
the predicted oxygen amount in imposed mode). Fe(0) is modeled only through
the solver's pure-metal saturation bound.

`ferric_fe_mol` and `ferrous_fe_mol` are aliases of the Fe state-3 and state-2
totals. Form Fe3+/sum-Fe ratios from the valence mapping. Include Fe state 0
for a full inventory ratio; use states 2 and 3 for dissolved-only Fe.

`unmodelled_redox_couples` is a tuple of records with exactly these keys:
`element` (symbol), `modelled_states` (tuple of supported integer states), and
`unmodelled_states` (tuple of known integer states without a redox row). It is
presence-only and contains no estimated shares. The result may add one
`RED: unmodelled_redox_couples` flag when this tuple is non-empty. Flag strings
are descriptive and are not a stable API; use the structured field instead.

`redox_pack_digest` is the canonical digest of the loaded `RedoxPack` used for
the solve. `melt_pack_binding_digest` is the loaded melt pack's binding digest
and may be `None` when that pack has no binding identity.

## Gas table content identity

`load_gas_datapack()` reads `gas-shomate.csv` and `condensate.csv` into parsed
tables. `ImccGasDatapack` canonicalizes both complete frames once in
`__post_init__`, whether created directly, loaded from paths, or created with
`dataclasses.replace`. It requires the fixed gas schema
(`species_name`, `state`, `T_interval`, `cation`, `cat_num`, `oxy_num`,
`T_min`, `T_max`, `A`–`H`, `Ref`) and condensate schema (`species_name`,
`state`, `cation`, `cat_num`, `oxy_num`, `T_min`, `T_max`, `dH298_R`,
`dG_A`–`dG_E`, `Ref`), plus the source-validity columns documented below.
Missing and extra columns are refused.

During CSV loading, blank-header columns are dropped and reported through an
`ImccGasIngestionWarning` that lists the columns and any non-empty values.

Every numeric column, including the temperature-valued source-validity fields,
is stored as float64. Conversion must be exact; float16
and float32 widen exactly, integers are accepted through absolute value
2**53, and pandas nullable Float64/Int64 columns are accepted when they have
no missing values. Missing, inexact, and non-finite numeric cells are refused
in every row. Species names, state, cation, and Ref are stored as Python
strings. The source-validity kind, continuation, boolean, method, table, and
label fields are retained as strings. Empty cation cells denote no cation and are retained as the empty
string; other missing or blank labels are refused. Numeric Ref values use one
stable float64-to-string form, so a float32 value and its exact float64
widening have the same identity and returned provenance.

Construction also requires finite temperature bounds with `T_min < T_max`
and no duplicate `(species_name, T_min)` pairs. Duplicate starts raise
`ImccGasDuplicateIntervalError`; invalid schema, values, labels, and bounds
raise `ImccGasInvalidIntervalError`. Table digests are computed and cached
from these canonical frames. Rows and column labels are sorted for hashing,
so row and CSV column order, quoting, line endings, and a trailing newline do
not identify the content. `gas_path` and `oxide_path` identify source
locations for diagnostics; they are not content identity.

Both packaged tables carry these typed source-validity columns on each row:

| Field | Meaning |
| --- | --- |
| `validity_kind` | `coverage` when typed source limits or construction facts apply; otherwise the explicit value `none`. |
| `source_fit_min_K`, `source_fit_max_K` | Source fit interval; zero when `validity_kind` is `none`. |
| `source_limit_K` | Upper source-data limit; zero when not applicable. |
| `continuation_kind` | `phase`, `liquid_metal`, or explicit `none`. |
| `fusion_temperature_K` | Fusion boundary; zero when not applicable. |
| `supercooled_segment_min_K`, `supercooled_segment_max_K` | Supercooled segment; both zero when not applicable. |
| `supercooled_continuation` | Explicit `true` or `false` for a labelled constant-Cp supercooled continuation. |
| `cp_extension` | Explicit `true` or `false` for a labelled Cp extension. |
| `construction_method`, `construction_tier` | Construction method and estimate tier; `none` and zero when not applicable. |
| `table_id`, `source_label` | Stable source table identifier and the label used in existing coverage flag text; `none` when not applicable. |
| `source_liquid_marker`, `glass_join_temperature_K` | Explicit marker presence and glass/liquid join; false and zero when not applicable. |

The table builder generates these facts from `PROVENANCE.yaml`, runtime
construction records, and the source liquid markers. Runtime flags read the
selected row's fields directly and do not match by species, interval,
coefficients, or `Ref`. A missing or malformed field raises the typed
`ImccGasValidityMetadataError`; ordinary rows carry `validity_kind=none`, so
absence is not used to mean “no caveat.” The columns are part of parsed table
content and therefore change the gas and condensate table digests.

The dataclass is frozen, but pandas frames remain mutable. In-place mutation
of a constructed pack's frames is outside the contract and does not update its
cached digests. Use `dataclasses.replace` with changed frames to construct and
validate a new pack. Evaluation and identity composition read the stored
canonical frames and cached table digests; they do not revalidate a pack on
each call.

`engine_binding_identity(melt_pack, gas_pack)` hashes the melt
`binding_digest`, `condensate_table_digest`, and `gas_table_digest` as one
canonical mapping and returns an `EngineBindingIdentity` with that digest and
its three components. It refuses an unlabelled melt pack or a gas pack without
both table digests.

## Liquid-reference standards

`src/openimcc/data/liquid-standards.json` declares the liquid reference tables
for every shipped melt and redox pack. The registry schema records its content
identity rules: melt entries use the loader's `ImccLoadedDatapack.binding_digest`;
redox entries use the exact pack-file SHA-256, with the loader's
`canonical_content_digest` recorded for loaded-object lookup. Melt and redox
pack manifests remain unchanged.

`openimcc.active_liquid_standards(profile=None)` reports IDs selected by the
active profile, using `openimcc` when no profile is supplied. It reads liquid
table IDs from the selected gas table metadata and gets FeO(l) from
`feo_liquid_standard(profile)`. With the redox-less `published` profile,
`active_liquid_standards` and `check_pack_standards` report its melt, gas, and
extension-parent liquid standards, including S, and omit only redox-derived
entries such as FeO1.5(l). Gas FeO(l) source flags follow the selected
profile's redox FeO fit when one is available. `evaluate` raises
`ProfileRedoxUnavailableError` for the `published` profile when a redox-
associate trace is present. FeO1.5 names its
metastable Fe2O3(l) construction from the Fe-030 hematite crystal and Lesher-Spera
fusion source, rather than treating Fe-030 as a liquid table.
`pack_liquid_standards(pack)`
checks an embedded `liquid_standards` field first, then the registry, and
returns immutable pack-wide IDs, basis and citations, row overrides, and row
diagnostics.
`pack_row_liquid_standards(pack, row_key)` merges the same metadata for one
exact `complex` field. `check_pack_standards(pack, profile=None, *, redox_pack=None,
require_basis=None)` compares declared IDs with the active profile.

`mismatch` and `redox-mismatch` mean a declared ID differs from a present
active ID. `not-active` means a concrete declared ID has no active liquid row;
it is informational by default, while strict pack-standard mode refuses it.
`reference-unknown` identifies an
unresolvable active reference or a declaration whose source basis is unknown.
An `undeclared` result remains a missing declaration.

The standard basis is `source` when the pack's derivation or cited source names
the table, `operational` when the available record only establishes the table
used in evaluation, and `translation-record` when a later pack records a
translation onto that table. `best available` marks a candidate basis for a
`reference-unknown` row; it does not resolve the declared standard ID. Non-source
basis results are informational; `require_basis="source"` additionally
reports them as `basis-insufficient`.

Liquid-standard registry schema version 2 supports `row_diagnostics` entries
with `diagnostic_delta_g_j_mol`, `diagnostic_label`, and
`equivalent_delta_log10_K`. The Gibbs-energy diagnostic contains its units,
temperature grid, signed candidate components with source citations, absolute
envelope, `one_sided` status, and a derivation comment. `diagnostic_label`
states the candidate status and any limitation. The equivalent log-constant
diagnostic contains its units, the row's `nu_K2O`, and
`nu_K2O × envelope / (R T ln 10)` at the same temperatures.
The D066 K-silicate rows currently have a one-sided FC87/Glushko component
because no JANAF-3 K2O(l) values were found in the repository or verified from
a primary printed table. The label records that limitation. This band is
diagnostic only: it is read-only provenance metadata, remains
`reference-unknown`, and is never applied to `evaluate*` results or pack data.
The existing content-hashed packs retain their earlier FC87 page locator; new
generated translation metadata uses the corrected printed page 209.
