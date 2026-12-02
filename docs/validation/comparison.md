# Where openimcc fits among silicate engines

This is a scope comparison, not a ranking. Temperature context is included only
where the cited documentation or paper states it; most tools use database- and
model-specific ranges. The “not a focus” entries describe the published purpose
of a tool, not a claim that it cannot be extended with other databases or
modules.

| Engine | Typical temperature context | Melt activities | Crystal–liquid equilibrium | Vapour over melt | Method and access |
|---|---|---|---|---|---|
| **openimcc** | Default association-row run domain: 1700–3000 K; source paper windows vary | IMCC association model for eight default parent oxides | A separate fixed-pressure path with line-compound crystals only | Yes, through the gas layer | Python; Apache-2.0 code; source-classed, digest-pinned datapacks. See [model](../model/model.md), [equilibrium](../guide/equilibrium.md), and [provenance](../data/provenance.md). |
| **MELTS / pMELTS / rhyolite-MELTS** via alphaMELTS and ThermoEngine | Magmatic phase paths; alphaMELTS documents MELTS for up to 3 GPa and pMELTS for peridotite at 1–4 GPa | Yes, through each MELTS liquid model | Yes; equilibrium assemblages and thermodynamic paths | Model-specific volatile fluids; not a general rock-vapour workflow | MELTS liquid and solid thermodynamic models; public source and interfaces. [MELTS](https://melts.ofm-research.org/), [alphaMELTS manual](https://magmasource.caltech.edu/alphamelts/1/manual_text.html), [ThermoEngine](https://thermoengine.readthedocs.io/en/stable/equilibrate.html). |
| **MAGEMin** | Petrologic P–T–X calculations, with a database-defined range | Liquid models are available in its igneous database | Yes; stable assemblages from database-defined phases | Not its main published use | Parallel Gibbs-energy minimization over hard-coded thermodynamic datasets; GPL-3.0 code. [Repository and datasets](https://github.com/ComputationalThermodynamics/MAGEMin), [method paper](https://doi.org/10.1029/2022GC010427), [license](https://github.com/ComputationalThermodynamics/MAGEMin/blob/main/LICENSE). |
| **VapoRock** | Low-pressure, high-temperature vaporisation of silicate liquids; user-specified temperatures | Yes; the paper's model calculates melt-oxide activities | Not a general crystallization path | Yes; 34 gas species in the published model | MELTS liquid thermodynamics with vaporisation reactions; source is AGPL-3.0. [2023 paper](https://doi.org/10.3847/1538-4357/acbcc7), [repository and license](https://gitlab.com/ENKI-portal/vaporock/-/blob/master/README.md). |
| **LavAtmos** | Lava-world vaporisation at user-specified temperatures | Yes through its MELTS-based liquid thermodynamics | Not a general crystallization path | Yes; its 2.0 paper adds volatile atmospheric species | Gas–melt equilibrium; LavAtmos 2.0 couples FastChem 3. The repository states GPL-3.0. [2023 paper](https://doi.org/10.1111/maps.13994), [2.0 paper](https://doi.org/10.1051/0004-6361/202450992), [repository and license](https://github.com/cvbuchem/LavAtmos). |
| **FactSage FToxid / MQM** | Application-specific oxide and slag temperature ranges | Yes; non-ideal solution models include the oxide liquid | Yes; selected oxide and solid phases can be equilibrated | Gas calculations are available when the appropriate gas data are selected | FToxid-SLAG uses the QuasiChemical Model for multicomponent liquid/glass oxides; FactSage is commercially licensed. [FToxid FAQ](https://www.factsage.com/facthelp/faq.htm), [purchase and licensing](https://factsage.com/purchase/). |
| **Thermo-Calc / TCOX** | Application- and database-specific oxide/slag ranges | Yes; activities and chemical potentials are among the calculated outputs | Yes; the platform calculates phase amounts and compositions | Selected modules and databases support gas with process systems | CALPHAD software and databases; a software and database license is required. [Thermo-Calc](https://thermocalc.com/products/thermo-calc/), [TCOX15](https://thermocalc.com/products/databases/metal-oxide-solutions/). |
| **MTDATA / MTOX** | Industrial oxide, sulphide and fluoride systems; ranges depend on the assessed data | Yes, when supported by the selected phases and database | Yes; multicomponent, multiphase equilibria | Database-dependent; gas–liquid–solid calculations are documented | MTDATA uses assessed thermodynamic data; MTOX is an industrial oxide database. The software and databases are licensed. [MTDATA introduction](https://www.phase-trans.msm.cam.ac.uk/mtdata/introduction.html), [MTOX and oxide systems](https://wrap.warwick.ac.uk/id/eprint/83700/1/WRAP_wmg-081116-8129_1_art_file_146335_kbkr2w.pdf), [NPL software licensing](https://resource.npl.co.uk/docs/commercial/measurement_services/catalogue_09.pdf). |
| **Perple_X** | Petrologic pressure–temperature diagrams and thermobarometry; data-file dependent | Activities follow the selected solution-phase models | Yes where the chosen data files include the required phases | Not its main published use; fluid models are data-file dependent | Phase diagrams, thermobarometry, fractionation and reactive transport; GPL. [Project documentation](https://perplex.ethz.ch/), [source license](https://github.com/jadconnolly/Perple_X/blob/main/src/tlib.f). |
| **MAGMA** | Schaefer and Fegley model lava vapour from 1700–2400 K | Yes, within its melt chemical-equilibrium model | Not a general crystal–liquid phase-diagram workflow | Yes; equilibrium vapour and gas over silicate lavas | Published complex-species model descended from Fegley and Cameron's work; described as closed source in the VapoRock paper. [Fegley & Cameron (1987)](https://doi.org/10.1016/0012-821X(87)90196-8), [Schaefer & Fegley (2004)](https://solarsystem.wustl.edu/wp-content/uploads/reprints/2004/No.%20108%20Schaefer%20%26%20Fegley%202004.pdf), [VapoRock paper](https://doi.org/10.3847/1538-4357/acbcc7). |

## Choosing a tool

openimcc is a fit when the required liquid model is IMCC and the workflow
needs parent activities, speciation and high-temperature vapour calculations
with source and digest records and typed refusals. Its advantage is this
specific combination in an open Python package; it does not claim to be the
best calibrated model for every melt or application.

Use MELTS or MAGEMin when the main task is natural-magma crystal–liquid phase
equilibria and their solid-solution phase sets. Use Perple_X for solid-state
petrology and pressure–temperature phase diagrams. Use FactSage FToxid when an
industrial slag calculation requires a full multicomponent quasichemical oxide
liquid. VapoRock and LavAtmos are also direct choices for lava-vapour and
planetary-atmosphere workflows; their liquid thermodynamics come from MELTS.

MAGMA is the published ancestry for openimcc's initial SF04-based association
rows. openimcc makes the model and coefficient provenance public; it does not
claim exclusive IMCC lineage or an across-the-board accuracy advantage.

## Sources and what they support

- **MELTS family:** the official MELTS site identifies the software as phase-
  equilibrium modeling for magmatic systems and links to the open-source code.
  The alphaMELTS manual states which algorithms its front end runs and gives
  the MELTS and pMELTS composition/pressure scopes. ThermoEngine documents the
  supported MELTS liquid models and equilibrium calculations.
- **MAGEMin:** the project repository lists its igneous liquid and solid
  solution phases and its supported thermodynamic datasets. Riel et al. (2022)
  describe the Gibbs-energy minimizer and its application to igneous systems.
  The repository license is GPL-3.0.
- **VapoRock:** Wolf et al. (2023) describe 34 gas species, the composition
  system, melt activities and the MELTS regular-solution liquid model. Its
  public repository states AGPL-3.0.
- **LavAtmos:** van Buchem et al. (2023) describe gas equilibrium above dry
  melts; the later 2.0 paper describes the FastChem 3 volatile extension. The
  project repository provides its GPL-3.0 license.
- **FactSage:** the official FAQ documents FToxid-SLAG solution families and
  the QuasiChemical Model. The official purchase page provides the licensing
  route.
- **Thermo-Calc:** the product page documents calculated activities, phase
  amounts, chemical potentials and the need for a software and database
  license. The TCOX15 page describes its slag and oxide scope.
- **MTDATA:** its documentation describes multiphase equilibrium from assessed
  data. The MTOX paper describes its industrial oxide, sulphide and fluoride
  database; NPL lists MTDATA software and database licenses.
- **Perple_X:** the official site describes phase diagrams, thermobarometry,
  fractionation and reactive transport. The source carries a GNU GPL notice.
- **MAGMA:** Fegley and Cameron (1987) and Schaefer and Fegley (2004) describe
  the vaporisation model and its application. The 2004 paper gives the
  1700–2400 K study range; Wolf et al. (2023) describe MAGMA as closed source.
