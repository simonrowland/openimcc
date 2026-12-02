# Element-status coverage

The [periodic table](../img/species-coverage.svg) is generated from
`ELEMENT_STATUS` in `src/openimcc/gas_data.py` by
`tools/render_species_coverage.py`. Its `--check` mode verifies that the
committed SVG matches the source data.

The colours classify each element's top-level `ELEMENT_STATUS["status"]`:

- **Green:** `complete` and `validation == "validated"` (covered and scored).
- **Yellow:** partial, limited, or pending coverage; `complete` without a
  validated score; or oxygen supplied as the pinned `fO2` input.
- **Grey:** the element has no entry in `ELEMENT_STATUS`.

The current status names mapped to yellow are `input (fO2 pinned)`,
`gas-complete-melt-pending`, `complete-except-ions`, and `gas-partial`. A new
status name causes the generator to fail until its mapping is reviewed. No red
class is used: declined or missing subchannels remain visible in each element's
reason and criteria in the [per-element table](../project/ROADMAP.md#element-completeness).
Elements without an `ELEMENT_STATUS` record are grey; this gas and parent
coverage registry does not enumerate every trace-component helper or candidate
profile.
