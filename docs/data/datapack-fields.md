# Datapack field tables

This page lists the pack-level and active-row fields in the melt datapack format.

## Pack-level object fields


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
| feo_liquid_candidate | object | No | Records the D&G/Masson FeO(l) standard Gibbs-energy shift (`source`, `delta_g_j_mol` as a T-linear expression in J/mol, `transformation`, `uncertainty`) and how it was carried into every association row that consumes FeO. Present in both the historical opt-in candidate and promoted D066 v2 pack. The coefficients in `rows` already include the shift; the loader does not read this field. See docs/candidates/feo-liquid-candidate.md. |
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

## Active row object fields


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
