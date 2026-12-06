# Documentation

Project documentation grouped by how readers use it.

## Getting started

- [Install](getting-started/install.md) — Install openimcc and its optional extras.
- [Usage](getting-started/usage.md) — Follow the quickstart and select model profiles.

## Guide

- [Gas layer](guide/gas-layer.md) — Look up gas channels, parent activities and their data sources.
- [Gas saturation](guide/gas-saturation.md) — Calculate saturated vapour and boiling temperature.
- [Redox basis](guide/redox-basis.md) — Understand element inventories and redox packs.
- [Melt and crystal equilibrium](guide/equilibrium.md) — Calculate fixed-pressure melt and crystal equilibrium.
- [Crystal saturation and liquidus](guide/liquidus.md) — Read saturation indices and liquidus brackets.
- [Sulfur capacity and matte saturation](guide/sulfur.md) — Estimate sulfur speciation and sulfide saturation.
- [Melt notices](guide/melt-notices.md) — Interpret evidence limits and measured-comparison notices.
- [Trace components](guide/trace-components.md) — Add supported components outside the eight-oxide melt model.

## Model

- [Melt model details](model/model.md) — See how association produces melt activities.
- [Model specification](model/spec.md) — Read the equations and runtime contracts.
- [Liquid functions from solid references](model/liquid-from-solid.md) — Build liquid Gibbs functions from crystal data.
- [Subsolidus reactions](model/subsolidus-reactions.md) — Calculate source-bounded solid reaction limits.
- [Declared crystal assemblages](model/declared-assemblage.md) — Solve vapour over caller-selected crystal phases.
- [Dilute P2O5 activity](model/p2o5-dilute-solute.md) — Estimate a dilute P2O5 activity for gas calculations.

## Data

- [Datapack format](data/datapack-format.md) — Understand the melt and redox datapack formats and loader rules.
- [Datapack field tables](data/datapack-fields.md) — Find pack-level and active-row field types and meanings.
- [Provenance](data/provenance.md) — See how shipped datapack rows are sourced and classified.
- [Provenance schema](data/provenance-schema.md) — Read the shared thermochemistry evidence fields.
- [Coefficient ancestry](data/coefficient-ancestry.md) — Trace packaged coefficients to source records and digests.
- [Diagnostics](data/diagnostics.md) — Run and interpret derived-property diagnostics.
- [Pure-oxide standard checks](data/pure-oxide-standard-checks.md) — Compare liquid standards with independent checks.
- [Reproducibility receipts](data/reproducibility.md) — Inspect the inputs and data identities attached to a result.

## Candidates

- [Candidate index](candidates/README.md) — Read the opt-in policy and browse candidate model reports.
- [MQM candidates](candidates/mqm-candidate.md) — Select the alumina-extended candidate or reproduce an earlier pack.
- [Experimental MgO–SiO2 MQM candidate](candidates/mgo-sio2-mqm-candidate.md) — Read the independent Wu-model comparison.
- [MgO–SiO2 minimal-associate candidate](candidates/mgsio-candidate.md) — Review the constrained two-associate activity fit.
- [Mg-silicate activity candidate](candidates/silicate-candidate.md) — Review the Mg-silicate association refit.
- [SrO full-component candidate](candidates/sr-candidate.md) — Review the opt-in Sr-bearing melt pack.
- [P2O5 full-component candidate](candidates/p2o5-candidate.md) — Review the opt-in phosphate melt pack.
- [CaO–Al2O3 aluminate candidate](candidates/cao-aluminate-candidate.md) — Review the constrained aluminate refit.
- [CaSiO3 Hess candidate](candidates/casio3-hess-candidate.md) — Review the opt-in CaSiO3 Hess refit.
- [FeO liquid re-anchor](candidates/feo-liquid-candidate.md) — Read the FeO standard-state choice and candidate comparisons.
- [High-temperature tables](candidates/high-temperature-candidate.md) — Compare opt-in high-temperature gas tables.
- [Standard-state candidate](candidates/standard-state-candidate.md) — Review the opt-in standard-state and Hg tables.

## Validation

- [Comparison battery](validation/benchmark.md) — See measured benchmark scores and their limits.
- [Engine comparison](validation/comparison.md) — Compare openimcc's scope with other silicate engines.
- [OpenIMCC coverage](validation/element-coverage.md) — See the oxide, gas and oxidation-state coverage of each element.
- [SiO pressure accuracy](validation/sio-accuracy.md) — Review scored SiO(g) pressure observations.
- [Anorthite disposition](validation/anorthite-disposition.md) — Read the evidence behind the anorthite association choice.
- [K2Si2O5 disposition](validation/k2si2o5-disposition.md) — Read the potassium-silicate association choice and predictions.
- [Molecular dynamics validation decks](validation/md-decks/README.md) — Inspect the independent LAMMPS validation setup.
- [Potential parameters and source limits](validation/md-decks/inputs/potential.md) — Read the force-field parameters and their limits.

## Reference

- [Python API](reference/api.md) — Look up public functions, result fields, and typed notices.

## Project

- [Roadmap](project/ROADMAP.md) — See completed work, known gaps, and project decisions.
- [GitHub repository metadata](project/github-about.md) — Review the proposed repository description and topics.
- [Contributing](../CONTRIBUTING.md) — Follow the rules for proposing datapack changes.

## Fragments

- [Cobalt activity fragment](fragments/co.md) — Add the opt-in CoO activity estimate.
- [Lithium activity fragment](fragments/li.md) — Read the Li2O standard and lithium-silicate rows.
- [Nickel activity fragment](fragments/ni.md) — Add a dilute NiO activity for gas evaluation.
- [P2O5 activity fragment](fragments/p.md) — Add a dilute P2O5 activity for phosphorus gas channels.
- [Review-gamma trace activities](fragments/review-gamma.md) — Read the shared evaluator and source-screen rules.
- [Sulfur activity fragment](fragments/s.md) — Supply the S2 parent activity to the gas evaluator.
- [Strontium activity fragment](fragments/sr.md) — Read the Sr standards and redox association rows.
- [Yb association fragment](fragments/yb.md) — Read the Yb-bearing silicate associations.
- [Zinc activity fragment](fragments/zn.md) — Read the ZnO parent and Zn2SiO4 association row.
