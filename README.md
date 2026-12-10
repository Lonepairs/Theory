# Theory Notes — DFT, MD, Free Energy, MLIPs, and Mathematics

Method-level notes behind the computational chemistry in this project: what the
mainstream electronic-structure, molecular-dynamics, free-energy, kinetics, and
machine-learned-potential methods actually compute, which approximations they
introduce, and how they fail. A separate mathematics track develops the group
theory and representation theory used in symmetry arguments.

These are working notes, not a textbook and not a software manual. Each file
targets one method group and is written to be read before running the method,
then used as a checklist while interpreting the result. The emphasis is on
assumptions, error budgets, and observable failure modes rather than on
workflow recipes. The notes are cross-linked; if you want a route through the
material rather than a file list, start with [Where to start](#where-to-start).

The repository is self-contained: all notes are Markdown, equations are written
in LaTeX, and the few numerical checks use standard scientific Python.

## Layout

| Path | Contents |
|---|---|
| `01_DFT/` | Plane-wave basis, FFT grids, SCF and PAW: how a DFT calculation is discretised |
| `02_Interfaces/` | Slab construction, geometry and vibrations, Bader/charge analysis, work function and dipole corrections, charged interfaces, constant-potential DFT, profiles and RDF |
| `03_MD_FreeEnergy/` | AIMD, NEB, the REMD family, free-energy estimators, sampling algorithms (umbrella, metadynamics/WTMetaD, OPES, REMD, TPS), and kMC |
| `04_MLIP/` | MLIP families, equivariant descriptors, SOAP/GAP, message-passing networks, PIP/FI-NN/PINN/EANN, spin-aware models, training targets, and active learning |
| `05_Validation/` | Cross-method validation and DFT error budgets |
| `Math/Group_Theory/` | Group theory track, from axioms to representation theory |
| `_scripts/`, `figures/` | Numerical checks and generated figures |

The directory names are organisational, not a required reading order. A note in
`03_MD_FreeEnergy/` may depend on a DFT convention from `01_DFT/`, and an MLIP
note may send you back to the interface or validation material. Follow the
cross-links at the end of each note when the boundary is not obvious.

## How the notes are built

Every theory note follows the same skeleton, modelled on
[`plane_wave_expansion_vasp.md`](01_DFT/plane_wave_expansion_vasp.md):

1. **Read this first** — the whole idea in one page.
2. **Notation** — every symbol defined once.
3. **Derivation or mechanism** — why it works, not just what it does.
4. **Model structure** — state space, observables, control parameters, and the
   approximation chain.
5. **Failure modes** — assumptions, error sources, and the symptoms that reveal
   them.
6. **Checklist** — what to record when actually running the method.
7. **Relation and references** — where the note sits and what to read next.

## Where to start

| If you want to understand… | Read in this order |
|---|---|
| How a DFT calculation is actually discretised | `plane_wave_expansion_vasp` → `fft_in_vasp` → `vasp_scf_paw` |
| How a surface/interface model is built | `surface_slab_model` → `interface_profiles` → `interface_electrostatics_work_function` |
| How free energies are computed | `free_energy_overview` → `sampling_algorithms` → `reaction_coordinate_umbrella_wham` → `remd_and_free_energy` |
| How to choose a sampling algorithm | `sampling_algorithms` → `free_energy_overview` → `reaction_coordinate_umbrella_wham` |
| How to simulate long-time kinetics | `kinetic_monte_carlo` → `neb` → `aimd` |
| What a machine-learned potential can and cannot do | `mlip_family` → `equivariant_descriptors_spherical_harmonics` → `mlip_validation_active_learning` |
| How to fit a kernel or graph model | `kernel_potentials_soap_gap` → `message_passing_neural_network` → `training_targets_and_loss` |
| How to treat magnetism or electrochemical potential | `spin_aware_mlip` → `constant_potential_dft` → `charged_interface_thermodynamics` |
| How permutation symmetry is enforced in a global PES fit | `permutation_invariant_polynomials` → `fundamental_invariant_neural_network` |
| How physics or EAM-style density constrains a neural potential | `physically_informed_neural_network` → `embedded_atom_neural_network` |

## Index

### Electronic structure and DFT — `01_DFT/`

| Note | What it explains |
|---|---|
| [plane_wave_expansion_vasp.md](01_DFT/plane_wave_expansion_vasp.md) | Plane-wave basis, Bloch's theorem, `ENCUT`, k-mesh |
| [fft_in_vasp.md](01_DFT/fft_in_vasp.md) | FFT as the real/reciprocal bridge: grid choice, aliasing, `PREC`/`LREAL`, and why charge analysis depends on it |
| [vasp_scf_paw.md](01_DFT/vasp_scf_paw.md) | SCF loop, PAW, pseudopotentials, smearing, convergence |

### Structure, surfaces, and electrostatics — `02_Interfaces/`

| Note | What it explains |
|---|---|
| [surface_slab_model.md](02_Interfaces/surface_slab_model.md) | Surface slab construction: termination, thickness, vacuum, and dipole |
| [geometry_optimization_vibrations.md](02_Interfaces/geometry_optimization_vibrations.md) | Geometry optimisation and vibrational verification: force criteria, imaginary modes, and artefacts |
| [bader_charge.md](02_Interfaces/bader_charge.md) | Bader/QTAIM partition, charge conventions, and interface interpretation |
| [charge_density_difference.md](02_Interfaces/charge_density_difference.md) | Charge-density difference: Δρ construction, sign conventions, NELECT conservation, VESTA rendering |
| [interface_electrostatics_work_function.md](02_Interfaces/interface_electrostatics_work_function.md) | Interface electrostatics: work function, dipole corrections, and potential alignment |
| [charged_interface_thermodynamics.md](02_Interfaces/charged_interface_thermodynamics.md) | Charged interfaces: potential referencing, pH dependence, and the computational hydrogen electrode |
| [constant_potential_dft.md](02_Interfaces/constant_potential_dft.md) | Constant-potential DFT: grand-canonical electrons, solvated jellium, JDFT, referencing, and finite-size artefacts |
| [interface_profiles.md](02_Interfaces/interface_profiles.md) | Interface profiles: layer-resolved density, orientation, and interfacial excess quantities |
| [rdf_structural_analysis.md](02_Interfaces/rdf_structural_analysis.md) | RDF normalization, coordination, structure factors, and interfaces |

### Molecular dynamics and free energy — `03_MD_FreeEnergy/`

| Note | What it explains |
|---|---|
| [aimd.md](03_MD_FreeEnergy/aimd.md) | AIMD integration, ensembles, thermostats, constraints, and statistical error |
| [neb.md](03_MD_FreeEnergy/neb.md) | NEB / CI-NEB: minimum energy path and saddle points |
| [remd.md](03_MD_FreeEnergy/remd.md) | Replica-exchange map: when to use T-REMD versus C-REMD |
| [t_remd.md](03_MD_FreeEnergy/t_remd.md) | Temperature replica exchange: detailed balance, momentum exchange, acceptance, ladder design |
| [c_remd.md](03_MD_FreeEnergy/c_remd.md) | Constrained/CV replica exchange, Blue-Moon force, TI, PMF, and project implementation |
| [remd_and_free_energy.md](03_MD_FreeEnergy/remd_and_free_energy.md) | T-REMD reweighting by T-WHAM/MBAR and PMF estimation |
| [free_energy_overview.md](03_MD_FreeEnergy/free_energy_overview.md) | Free-energy method decision guide: FEP, BAR/MBAR, TI, PMFs, and nonequilibrium work |
| [sampling_algorithms.md](03_MD_FreeEnergy/sampling_algorithms.md) | Sampling map: MD/MC, umbrella, metadynamics/WTMetaD, OPES, REMD, TPS, and estimator diagnostics |
| [kinetic_monte_carlo.md](03_MD_FreeEnergy/kinetic_monte_carlo.md) | kMC: rates, BKL/residence time, lattice versus off-lattice events, superbasins, and MLIP coupling |
| [slow_growth.md](03_MD_FreeEnergy/slow_growth.md) | Thermodynamic integration, finite-rate slow growth, Jarzynski, and Crooks |
| [blue_moon.md](03_MD_FreeEnergy/blue_moon.md) | Constrained mean forces, Blue-Moon metric correction, and interface CVs |
| [reaction_coordinate_umbrella_wham.md](03_MD_FreeEnergy/reaction_coordinate_umbrella_wham.md) | Reaction coordinates, umbrella sampling, and WHAM/MBAR reconstruction |

### Machine-learned potentials — `04_MLIP/`

| Note | What it explains |
|---|---|
| [mlip_family.md](04_MLIP/mlip_family.md) | MLIP principles: locality, equivariance, DPA vs MACE |
| [kernel_potentials_soap_gap.md](04_MLIP/kernel_potentials_soap_gap.md) | SOAP/GAP: kernel potentials, GP regression, sparsification, and uncertainty |
| [equivariant_descriptors_spherical_harmonics.md](04_MLIP/equivariant_descriptors_spherical_harmonics.md) | Density expansion, power spectrum/bispectrum and ACE body order, local-frame gauges, DeepMD `se_e2_a` comparison, parity, and a numerical seven-property check |
| [message_passing_neural_network.md](04_MLIP/message_passing_neural_network.md) | MPNN: graph construction, message passing, SchNet/DimeNet/NequIP/MACE/Allegro, receptive field, and over-smoothing |
| [spin_aware_mlip.md](04_MLIP/spin_aware_mlip.md) | Spin-aware MLIP: scalar/vector moments, mMTP, SpinGNN, torques, and magnetic-state coverage |
| [training_targets_and_loss.md](04_MLIP/training_targets_and_loss.md) | Training targets and loss: energy/force/stress weighting, normalization, leakage, and NVE checks |
| [mlip_validation_active_learning.md](04_MLIP/mlip_validation_active_learning.md) | MLIP validation and active learning: error metrics, extrapolation, and query strategies |
| [permutation_invariant_polynomials.md](04_MLIP/permutation_invariant_polynomials.md) | Global PIP fits: monomial symmetrisation, invariant ring, linear and neural-network regression |
| [fundamental_invariant_neural_network.md](04_MLIP/fundamental_invariant_neural_network.md) | FI-NN: minimal invariant generators, FI construction, and network training |
| [physically_informed_neural_network.md](04_MLIP/physically_informed_neural_network.md) | PINN: network-predicted bond-order parameters, physics-guided extrapolation, and training |
| [embedded_atom_neural_network.md](04_MLIP/embedded_atom_neural_network.md) | EANN: GTO density-vector descriptors, implicit angular information, and efficiency |

### Validation and error budgets — `05_Validation/`

| Note | What it explains |
|---|---|
| [cross_method_validation.md](05_Validation/cross_method_validation.md) | Cross-method agreement: what convergence across methods does and does not prove |
| [dft_model_validation.md](05_Validation/dft_model_validation.md) | DFT model validation: functional choice, dispersion, and error budgets for water/metal interfaces |

## Mathematics

The `Math/` tree holds the mathematical background used by the method notes.
It currently contains a complete group-theory sequence:

- [Group Theory index](Math/Group_Theory/00_Index.md) — axioms and examples,
  subgroups and cosets, homomorphisms and quotients, group actions, products,
  finite groups, abelian/solvable/nilpotent groups, free groups and
  presentations, representation theory, applications, problem sets, references,
  and a chemistry-intersection track.

## Scripts and figures

Two self-contained checks accompany the notes. They need only standard
scientific Python (`numpy`, `scipy`, `torch`, `matplotlib`).

```bash
python _scripts/verify_spherical_harmonics.py
python _scripts/plot_equivariant_descriptor_pipeline.py
```

- [`_scripts/verify_spherical_harmonics.py`](_scripts/verify_spherical_harmonics.py)
  checks the seven properties claimed for spherical-harmonic descriptors
  (orthonormality, rotation law, parity, CG coupling, and residual norms)
  without `e3nn` and without network access.
- [`_scripts/plot_equivariant_descriptor_pipeline.py`](_scripts/plot_equivariant_descriptor_pipeline.py)
  regenerates the pipeline figure used in the equivariant-descriptor note.

![Pipeline from local neighbor density through spherical-harmonic coefficients and CG coupling](figures/equivariant_descriptor_pipeline.png)

## Conventions

- Theory notes are written in English; a few mathematics notes keep Chinese
  annotations.
- Every symbol appears in the notation table of the file where it is used.
- Formulas that matter get a box; intermediate formulas do not.
- A note ends with a checklist, not a summary: a summary restates, a checklist
  forces a decision.
