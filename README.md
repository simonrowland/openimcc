# openimcc

**Ideal mixing of complex components for silicate melts, with equilibrium vapour
over the melt.**

openimcc is an open-source Python implementation of ideal mixing of complex
components (IMCC). From composition and temperature, it returns parent-oxide
activities, activity coefficients and melt speciation, with equilibrium gas
partial pressures available through its vapour layer. The package also has
Fe³⁺/Fe²⁺ redox calculations, trace-component estimates, a fixed-pressure
crystal-equilibrium path for line compounds, and opt-in candidate profiles.

## Status

Pre-release `0.1.0.dev0`. The release gate is still open.

## What it's for

The project is built for high-temperature vaporisation and pyrolysis of
silicates and regolith, lunar and planetary processing, and vapour above
magma-ocean-like melts. Its receipts, source records and explicit refusals are
intended to make process-model inputs and outputs auditable.

## Calculation paths

Each calculation exposes its inputs and assumptions so results from separate
models are not mistaken for one coupled equilibrium calculation.

- **Melt activities:** `evaluate()` takes oxide composition and temperature. It
  returns parent-oxide activities and activity coefficients, plus the solved
  complex-species distribution. The default D066 v4 pack has 45 active species
  from eight parent oxides; activities use pure-liquid oxide standards.
- **Vapour:** `evaluate_gas()` takes melt activities, temperature, and an
  oxygen fugacity. It returns equilibrium gas partial pressures from the
  selected gas channels. It does not consume melt or close a gas–melt mass
  balance.
- **Redox:** `evaluate_redox()` supports closed or imposed-oxygen bookkeeping,
  including ferric/ferrous iron. Profile and input limits are reported in the
  result.
- **Trace components:** supported trace activities can be passed to gas
  calculations; unsupported or unscored channels retain explicit status and
  reason fields.
- **Crystal equilibrium:** a separate fixed-pressure path compares the liquid
  against supported line-compound crystals. It does not use a solid-solution
  model.
- **Candidate profiles:** opt-in profiles select alternative rows or models.
  They do not silently replace the default pack, and profile-specific limits
  remain visible in notices or typed refusals.

See [model details](docs/model/model.md), the [Python API](docs/reference/api.md), and the
[equilibrium path](docs/guide/equilibrium.md) for equations, result fields, and
supported phases.

## Reading a result

A successful melt evaluation describes one liquid state at the requested
composition and temperature. Its oxide activities use pure-liquid standards;
they are thermodynamic outputs, not oxide weight percentages.

- **Activity** is the effective thermodynamic amount of a parent oxide in the
  model and is the input used by the gas layer.
- **Activity coefficient** relates that activity to the parent-oxide mole
  fraction. It is undefined when that oxide is absent.
- **Species fractions** show how much material the IMCC solve assigns to each
  unbound oxide or complex.
- **Degree of association** compares the total species amount with the input
  oxide amount; it summarizes the model's speciation, not a phase fraction.

Gas results are species partial pressures in bar for the supplied activities,
temperature, and `fO2`. A gas composition is not a prediction of how much melt
has evaporated. Receipts and typed statuses distinguish a calculated value
from an unsupported channel, a run outside its data domain, or an opt-in
candidate result. The [API reference](docs/reference/api.md) defines these fields and
statuses in detail.

## Strengths

- **Inspectable coefficients.** Pack rows carry provenance classes and source
  records; SHA-256 manifests make in-place datapack changes detectable.
- **High-temperature scope is explicit.** Default melt-association rows have a
  1700–3000 K run domain. That is a calculation limit, not an accuracy range.
- **Broad gas thermochemistry.** The default packaged Shomate table contains
  572 distinct gas formulas; availability varies by channel and temperature.
- **Typed refusals.** Unsupported inputs and out-of-domain requests return
  machine-readable refusal codes. Extrapolation is explicit and flagged.
- **Reproducibility receipts.** Melt, redox and gas results expose input,
  datapack, code and solver identity in a JSON-safe receipt.
- **An empirical benchmark harness.** `openimcc-bench` records scored points
  and residuals separately from the core solver. Its sample and held-out limits
  are documented with the results.
- **A small core dependency set.** The melt solver depends on NumPy and SciPy;
  the gas extra adds pandas and the benchmark extra adds PyYAML. No speed claim
  is made here.
- **Opt-in candidates.** Candidate profiles select alternative data without
  changing the default melt, gas or redox profiles.

### Element-status coverage

This periodic table summarizes the element-status registry. Green means
covered and scored (validated); yellow means covered but partial, limited,
pending or unvalidated; grey means not covered in the registry. Declined
subchannels are described in the per-element reasons.

![Periodic table of 118 elements: green is covered and scored, yellow is covered with limits, and grey is not covered. The legend shows current counts.](docs/img/species-coverage.svg)

The [element-coverage notes](docs/validation/element-coverage.md) explain the mapping and
link to the full per-element criteria and reasons.

## Where it fits among silicate engines

| Engine | Typical focus | Melt / crystals / vapour over melt | Method and access |
|---|---|---|---|
| MELTS family: MELTS, pMELTS, rhyolite-MELTS; alphaMELTS and ThermoEngine | Natural magma phase paths; model pressure ranges differ | Melt activities / crystal–liquid equilibria / model-specific volatile fluids | Non-ideal silicate-liquid thermodynamics; open-source tools |
| MAGEMin | Petrologic P–T–X phase equilibria, including igneous systems | Liquid models / stable phases / vapour is not its main focus | Gibbs-energy minimization; GPL-3.0 |
| VapoRock | High-temperature outgassing and magma-ocean atmospheres | Melt activities / no general crystallization path / yes | MELTS liquid model and vaporisation reactions; AGPL-3.0 |
| LavAtmos | Lava-world vaporisation and atmospheric chemistry | MELTS-backed liquid thermodynamics / no general crystallization path / yes | Gas–melt equilibrium; GPL-3.0 |
| FactSage, FToxid/MQM | Industrial oxide liquids, slags and related phases | Activities / multiphase equilibrium / with selected gas data | CALPHAD databases and quasichemical oxide-solution model; licensed |
| Thermo-Calc, TCOX | Oxide and slag properties and equilibria | Activities / multiphase equilibrium / selected process modules and data | Assessed CALPHAD databases; licensed |
| MTDATA, MTOX | Multicomponent oxide, sulphide and fluoride equilibria | Activities / multiphase equilibrium / database-dependent | Assessed thermodynamic databases; licensed |
| Perple_X | Petrologic phase diagrams and thermobarometry | Solution phases / database-dependent / vapour is not its main focus | Gibbs-energy phase calculations; GPL |
| MAGMA | High-temperature silicate-lava vaporisation; the SF04 study covers 1700–2400 K | Melt equilibria / not a general crystal–liquid path / yes | Published IMCC complex-species model; closed source |

openimcc's niche is an inspectable IMCC melt model paired with high-temperature
vapour calculations, traceable data and explicit refusal behaviour. For natural
magma crystal–liquid phase equilibria, use MELTS or MAGEMin; for solid-state
petrology, use Perple_X; for industrial slags requiring a full multicomponent
quasichemical model, use FactSage. The [full comparison](docs/validation/comparison.md)
documents the evidence and sources for each row.

## Quickstart

Python >= 3.12 is required. Until a release is published, install from a
source checkout. Add `[gas]` for vapour calculations and `[bench]` for the
empirical benchmark command.

```bash
git clone https://github.com/simonrowland/openimcc
cd openimcc
python -m pip install -e ".[gas]"
# To run the empirical bench, also install:
python -m pip install -e ".[bench]"
```

### Melt activities

```python
from openimcc import evaluate

basalt = {
    "SiO2": 51.85068, "MgO": 4.78527, "FeO": 13.77307,
    "CaO": 9.02862, "Al2O3": 14.80572, "TiO2": 1.73824,
    "Na2O": 3.23108, "K2O": 0.78732,
}
melt = evaluate(basalt, 1800.0, basis_type="wt")
print(f"a(SiO2) = {melt.activity('SiO2'):.6g}")
```

Output:

```text
a(SiO2) = 0.315634
```

Activities use pure-liquid oxide standard states. The model's melt result is
not a vapour pressure.

### Vapour over a basalt

```python
from openimcc import evaluate, evaluate_gas, load_gas_datapack

basalt = {
    "SiO2": 51.85068, "MgO": 4.78527, "FeO": 13.77307,
    "CaO": 9.02862, "Al2O3": 14.80572, "TiO2": 1.73824,
    "Na2O": 3.23108, "K2O": 0.78732,
}
melt = evaluate(basalt, 1800.0, basis_type="wt")
activities = {name: melt.activity(name) for name in melt.parent_oxides}
gas = evaluate_gas(activities, 1800.0, 1e-10, load_gas_datapack())
print(f"p(Na) = {gas['Na']:.6g} bar; p(K) = {gas['K']:.6g} bar")
```

Output:

```text
p(Na) = 0.000266815 bar; p(K) = 6.99669e-06 bar
```

Here `1e-10` is `fO2` relative to 1 bar.

### A refusal as data

At 1600 K, the default association rows are outside their run domain. The CLI
returns a typed JSON refusal and exit status 2:

```bash
openimcc solve --temperature 1600 --basis-type mol --oxide SiO2=0.6 --oxide MgO=0.4 --json
```

Output (exit status 2):

```text
  "code": "imcc_T_outside_datapack_domain",
  "status": "refused",
```

`--allow-extrapolation` requests a result outside the run domain and marks it
as extrapolated; it does not turn the run limit into an accuracy claim.

## Known limits

- In silica-rich MgO–SiO2 melts, the default ideal-mixing model has a
  stoichiometric ceiling on silica activity. Measurements also show low silica
  activity in CaO–SiO2 melts. See the comparisons and derivation in the
  [benchmark notes](docs/validation/benchmark.md).
- `T_domain_K` is a run limit, not an accuracy range. The association rows have
  no accuracy bands. Thirty-four rows carry a 2500–3500 K FC87 paper interval;
  the default run domain also permits calculations below that interval.
- Crystals are stoichiometric line compounds. Solid solutions such as
  `spinel_solid_solution` remain typed gaps in the [equilibrium path](docs/guide/equilibrium.md).
- The MQM candidate is opt-in and limited to the MgO–SiO2 binary; it does not
  change the default model. See the [candidate report](docs/candidates/mgo-sio2-mqm-candidate.md).
- Single-liquid activity data are sparse for SiO2-poor melts. The benchmark
  page records the available populations and their coverage.

## Documentation map

See the [documentation index](docs/README.md) for all project pages.

| Topic | Page |
|---|---|
| Installation, extras and gas tables | [Install](docs/getting-started/install.md) |
| Examples, profiles and command behavior | [Usage](docs/getting-started/usage.md) |
| Python interface | [API](docs/reference/api.md) |
| Melt equations and species | [Model details](docs/model/model.md) |
| Trace-component activities and limits | [Trace components](docs/guide/trace-components.md) |
| Reproducibility receipts | [Receipts](docs/data/reproducibility.md) |
| Crystal and liquid equilibrium | [Equilibrium](docs/guide/equilibrium.md) |
| Element-status colors and detail table | [Element coverage](docs/validation/element-coverage.md) |
| Empirical benchmark data and caveats | [Benchmark](docs/validation/benchmark.md) |
| Other engines and source-backed comparison | [Comparison](docs/validation/comparison.md) |
| Coefficient sources and datapack hashes | [Data provenance](docs/data/provenance.md) |
| Datapack fields | [Datapack format](docs/data/datapack-format.md) |

## Citing, author and licence

- Cite openimcc using [`CITATION.cff`](CITATION.cff).
- Author: Simon Rowland <simon@simonrowland.com>.
- Code is Apache-2.0; project data and derived tables are CC-BY-4.0. See
  [`LICENSE`](LICENSE), [`LICENSE-DATA`](LICENSE-DATA) and [`NOTICE`](NOTICE).

Packaged coefficient and thermochemical data retain source and provenance
records; see [data provenance](docs/data/provenance.md).
