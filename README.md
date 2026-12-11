<div align="center">

# openimcc

**Oxide activities and equilibrium vapour over high-temperature silicate melts, in open Python.**

[![Code licence: Apache-2.0](https://img.shields.io/badge/code-Apache--2.0-blue.svg)](LICENSE)
[![Data licence: CC-BY-4.0](https://img.shields.io/badge/data-CC--BY--4.0-lightgrey.svg)](LICENSE-DATA)
[![Python 3.12+](https://img.shields.io/badge/python-3.12%2B-blue.svg)](pyproject.toml)
[![Status: pre-release](https://img.shields.io/badge/status-pre--release-orange.svg)](CHANGELOG.md)

</div>

openimcc computes parent-oxide activities, melt speciation and the equilibrium
vapour over silicate melts at high temperature. It is an open implementation of
the ideal mixing of complex components (IMCC) model: oxides associate into
complexes such as CaSiO3 and NaAlO2, and the melt's non-ideality comes from that
speciation rather than from fitted interaction parameters. It is built for
regolith and silicate pyrolysis, lunar and planetary processing, and vapour
over magma-ocean-like melts.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/species-coverage-dark.svg">
    <img src="docs/img/species-coverage.svg" width="860" alt="OpenIMCC Coverage: a periodic table of the elements coloured by melt role (major melt oxide, opt-in melt oxide, trace melt component, gas phase only, not covered). Each covered cell shows how many gas species contain the element; cells with oxides also show the oxide-species count and one dot per covered oxidation state. A banner gives the totals.">
  </picture>
  <br>
  <sub><a href="docs/validation/element-coverage.md">Per-element species list</a></sub>
</p>

## Why openimcc

- **Open, auditable IMCC.** The model, its equations and every coefficient row
  are public, and each row carries a source record and provenance class.
- **Vapour over the melt.** Melt activities feed equilibrium gas partial
  pressures at a chosen oxygen fugacity, using a packaged table of 572 distinct
  gas formulas; 86 ions or electrons are off by default.
- **Refusals instead of silent extrapolation.** Out-of-domain or unsupported
  requests return a machine-readable refusal code. Extrapolation is opt-in and
  always flagged.
- **Reproducibility receipts.** Melt, redox and gas results record their inputs,
  data digests, code and dependency versions and solver settings; SHA-256
  manifests make in-place datapack edits detectable.
- **Candidates never change the defaults.** Alternative packs and models load
  by profile name and report their own limits.
- **Measured against data.** `openimcc-bench` scores a tracked set of 402
  published measurements, and a separate battery compares openimcc with
  MELTS-family engines and VapoRock on shared rows.

## Where it fits

| Engine | Liquid model | Vapour over melt | Crystal–liquid equilibrium | Access |
|---|---|---|---|---|
| **openimcc** | IMCC association model | Yes, through the gas layer | Line compounds only, fixed pressure | Open, Apache-2.0 |
| MELTS family (MELTS, pMELTS, rhyolite-MELTS; alphaMELTS, ThermoEngine) | MELTS liquid models | Model-specific volatile fluids | Yes, assemblages and paths | Public source |
| MAGEMin | Database liquid models (igneous) | Not its main use | Yes | Open, GPL-3.0 |
| VapoRock | MELTS liquid | Yes | No general path | Open, AGPL-3.0 |
| LavAtmos | MELTS-based liquid | Yes | No general path | Open, GPL-3.0 |
| FactSage, Thermo-Calc, MTDATA | CALPHAD and assessed oxide databases | With selected gas data or modules | Yes, multiphase | Licensed |
| Perple_X | Selected solution models | Not its main use | Yes, data-file dependent | Open, GPL |
| MAGMA | Complex-species model; openimcc's ancestry | Yes | Not a general path | Closed source |

openimcc's niche is that combination in one open package: an IMCC liquid,
high-temperature vapour, traceable data and typed refusals. It does not claim
to be the best-calibrated model for every melt. For natural-magma crystal–liquid
equilibria use MELTS or MAGEMin, for solid-state petrology Perple_X, and for
industrial slags FactSage; VapoRock and LavAtmos also suit lava vapour. Sources
are in the [comparison](docs/validation/comparison.md).

## Quickstart

Python >= 3.12 is required. Until a release is published, install from a
source checkout. The core needs only NumPy and SciPy; `[gas]` adds pandas for
vapour calculations and `[bench]` adds PyYAML for the benchmark command.

```bash
git clone https://github.com/simonrowland/openimcc
cd openimcc
python -m pip install -e ".[gas]"
# To run the empirical bench, also install:
python -m pip install -e ".[bench]"
```

**Melt activities.** Silica activity of a basalt at 1800 K, relative to pure
liquid SiO2.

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

**Vapour over a basalt.** Partial pressures at `fO2 = 1e-10` (relative to
1 bar). The gas layer does not consume melt.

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

**A refusal as data.** 1600 K is below the fitted 1700-3000 K range of the
default pack. By default the solve continues and marks the result
`extrapolated`; that does not turn the fitted range into an accuracy claim.
With `--no-extrapolation` the CLI instead returns a typed JSON refusal with
exit status 2.

```bash
openimcc solve --temperature 1600 --basis-type mol --oxide SiO2=0.6 --oxide MgO=0.4 --no-extrapolation --json
```

Output (exit status 2):

```text
  "code": "imcc_T_outside_datapack_domain",
  "status": "refused",
```

<details>
<summary>CLI exit codes</summary>

| Code | Meaning |
|--:|---|
| `0` | Solved |
| `1` | Usage error |
| `2` | Typed refusal, with a machine-readable code |

</details>

<details>
<summary>Profiles</summary>

| Profile | What it selects |
|---|---|
| `openimcc` | The default melt, gas, condensate and redox packs |
| `published` | The frozen published-paper melt records and gas tables; no redox model |
| `sr-candidate`, `sr-candidate-v1` | Nine parent oxides, with full-component SrO |
| `p2o5-candidate` | Adds P2O5 as a parent, with Mg and Ca phosphates |
| `cao-aluminate-candidate` | Refitted CaAl4O7 and CaAl12O19 rows |
| `casio3-hess-candidate` | Replaces only the CaSiO3 row with its Hess-derived fit |
| `silicate-candidate` | Refitted Mg2SiO4 and MgSiO3 intercepts |
| `mgsio-candidate` | A minimal MgO–SiO2 associate set (MgSiO3 off, Mg2SiO4 refitted) |
| `mqm-candidate`, `mqm-candidate-v3` | The fixed-parameter alumina-extended MQM candidate; the bare name tracks the newest candidate |
| `mqm-candidate-v2` | The four-oxide CaO–MgO–FeO–SiO2 MQM candidate for reproducibility |

Pass a profile with `profile=` in Python or `--profile` on the CLI. Every
candidate is opt-in; see [candidate profiles](docs/candidates/README.md).

</details>

## Known limits

- **Silica activity in silicate binaries.** In silica-rich MgO–SiO2 melts the
  default model caps silica activity at a stoichiometric ceiling that
  measurements exceed; in CaO–, MgO– and MnO–SiO2 liquids near 1773–1873 K it
  predicts silica activity about 0.4 dex low ([benchmark](docs/validation/benchmark.md)).
- **`T_domain_K` is a run limit, not an accuracy range.** Default association
  rows run over 1700–3000 K and carry no accuracy bands ([benchmark](docs/validation/benchmark.md)).
- **Crystals are line compounds.** Solid solutions such as spinel remain typed
  gaps ([equilibrium](docs/guide/equilibrium.md)).
- **Candidates are opt-in.** Each has its own scope and open limits; none
  replaces the default model ([candidates](docs/candidates/README.md)).
- **Check data are thin.** Independent CaO–SiO2 activity data at these
  temperatures are lacking, and most benchmark rows also informed the choice of
  default pack, so its errors are in-sample ([benchmark](docs/validation/benchmark.md)).

## Documentation

| Area | Pages |
|---|---|
| Start | [Docs index](docs/README.md) · [Install](docs/getting-started/install.md) · [Usage](docs/getting-started/usage.md) · [API](docs/reference/api.md) |
| Guides | [Gas saturation](docs/guide/gas-saturation.md) · [Redox basis](docs/guide/redox-basis.md) · [Equilibrium](docs/guide/equilibrium.md) · [Liquidus](docs/guide/liquidus.md) · [Sulfur](docs/guide/sulfur.md) · [Melt notices](docs/guide/melt-notices.md) · [Trace components](docs/guide/trace-components.md) |
| Model | [Model](docs/model/model.md) · [Specification](docs/model/spec.md) · [Liquids from solid references](docs/model/liquid-from-solid.md) |
| Data | [Datapack format](docs/data/datapack-format.md) · [Provenance](docs/data/provenance.md) · [Reproducibility](docs/data/reproducibility.md) |
| Validation | [Benchmark](docs/validation/benchmark.md) · [Comparison](docs/validation/comparison.md) · [Element coverage](docs/validation/element-coverage.md) · [SiO accuracy](docs/validation/sio-accuracy.md) |
| Candidates | [Candidate profiles](docs/candidates/README.md) |
| Project | [Roadmap](docs/project/ROADMAP.md) · [Changelog](CHANGELOG.md) · [Contributing](CONTRIBUTING.md) |

## Citing and contributing

Cite openimcc with [`CITATION.cff`](CITATION.cff) (GitHub's "Cite this
repository" button). If you use a datapack, also cite its source papers; the
coefficients belong to their authors. Issues and pull requests are welcome, and
the benchmark is the part we would most like others to attack. Datapack rules
and local checks are in [`CONTRIBUTING.md`](CONTRIBUTING.md).

## Licence

Code is Apache-2.0 ([`LICENSE`](LICENSE)). The project's own data arrangement,
provenance text and derived tables are CC-BY-4.0
([`LICENSE-DATA`](LICENSE-DATA)). NIST-JANAF records and published coefficients
keep their own status; see [`NOTICE`](NOTICE).

Author: Simon Rowland (simon@simonrowland.com).
