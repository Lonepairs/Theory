# Theory Notes — DFT, MD, Free Energy, and MLIPs

Method-level notes behind the computational chemistry in this project: how the
mainstream electronic-structure, molecular-dynamics, free-energy, and
machine-learned-potential methods work, what they assume, and how they fail.

These are working notes, not a textbook and not a software manual. Each file
targets one method group and is written to be read before running the method,
then used as a checklist while interpreting the result.

## How the notes are built

Every note follows the same skeleton, modelled on
[`plane_wave_expansion_vasp.md`](plane_wave_expansion_vasp.md):

1. **Read this first** — the whole idea in one page.
2. **Notation** — every symbol defined once.
3. **Derivation or mechanism** — why it works, not just what it does.
4. **Model structure / failure modes** — assumptions, error sources, and the
   symptoms that reveal them.
5. **Checklist** — what to record when actually running the method.

## Where to start

| If you want to understand… | Read in this order |
|---|---|
| How a DFT calculation is actually discretised | `plane_wave_expansion_vasp` → `fft_in_vasp` → `vasp_scf_paw` |
| How a surface/interface model is built | `surface_slab_model` → `interface_profiles` → `interface_electrostatics_work_function` |
| How free energies are computed | `free_energy_overview` → `remd` → `t_remd` → `c_remd` → `slow_growth` → `blue_moon` |
| What a machine-learned potential can and cannot do | `mlip_family` → `equivariant_descriptors_spherical_harmonics` → `mlip_validation_active_learning` |

## Index

### Electronic structure and DFT

| Note | What it explains |
|---|---|
| [plane_wave_expansion_vasp.md](plane_wave_expansion_vasp.md) | Plane-wave basis, Bloch's theorem, `ENCUT`, k-mesh |
| [fft_in_vasp.md](fft_in_vasp.md) | FFT as the real/reciprocal bridge: grid choice, aliasing, `PREC`/`LREAL`, and why charge analysis depends on it |
| [vasp_scf_paw.md](vasp_scf_paw.md) | SCF loop, PAW, pseudopotentials, smearing, convergence |

### Structure, surfaces, and electrostatics

| Note | What it explains |
|---|---|
| [surface_slab_model.md](surface_slab_model.md) | Surface slab construction: termination, thickness, vacuum, and dipole |
| [geometry_optimization_vibrations.md](geometry_optimization_vibrations.md) | Geometry optimisation and vibrational verification: force criteria, imaginary modes, and artefacts |
| [bader_charge.md](bader_charge.md) | Bader/QTAIM partition, charge conventions, and interface interpretation |
| [charge_density_difference.md](charge_density_difference.md) | Charge-density difference: Δρ construction, sign conventions, NELECT conservation, VESTA rendering |
| [interface_electrostatics_work_function.md](interface_electrostatics_work_function.md) | Interface electrostatics: work function, dipole corrections, and potential alignment |
| [charged_interface_thermodynamics.md](charged_interface_thermodynamics.md) | Charged interfaces: potential referencing, pH dependence, and the computational hydrogen electrode |
| [interface_profiles.md](interface_profiles.md) | Interface profiles: layer-resolved density, orientation, and interfacial excess quantities |
| [rdf_structural_analysis.md](rdf_structural_analysis.md) | RDF normalization, coordination, structure factors, and interfaces |

### Molecular dynamics and free energy

| Note | What it explains |
|---|---|
| [aimd.md](aimd.md) | AIMD integration, ensembles, thermostats, constraints, and statistical error |
| [neb.md](neb.md) | NEB / CI-NEB: minimum energy path and saddle points |
| [remd.md](remd.md) | Replica-exchange map: when to use T-REMD versus C-REMD |
| [t_remd.md](t_remd.md) | Temperature replica exchange: detailed balance, momentum exchange, acceptance, ladder design |
| [c_remd.md](c_remd.md) | Constrained/CV replica exchange, Blue-Moon force, TI, PMF, and project implementation |
| [remd_and_free_energy.md](remd_and_free_energy.md) | T-REMD reweighting by T-WHAM/MBAR and PMF estimation |
| [free_energy_overview.md](free_energy_overview.md) | Free-energy method decision guide: FEP, BAR/MBAR, TI, PMFs, and nonequilibrium work |
| [slow_growth.md](slow_growth.md) | Thermodynamic integration, finite-rate slow growth, Jarzynski, and Crooks |
| [blue_moon.md](blue_moon.md) | Constrained mean forces, Blue-Moon metric correction, and interface CVs |
| [reaction_coordinate_umbrella_wham.md](reaction_coordinate_umbrella_wham.md) | Reaction coordinates, umbrella sampling, and WHAM/MBAR reconstruction |

### Machine-learned potentials

| Note | What it explains |
|---|---|
| [mlip_family.md](mlip_family.md) | MLIP principles: locality, equivariance, DPA vs MACE |
| [equivariant_descriptors_spherical_harmonics.md](equivariant_descriptors_spherical_harmonics.md) | Density expansion, power spectrum/bispectrum and ACE body order, local-frame gauges, DeepMD `se_e2_a` comparison, parity, and a numerical seven-property check |
| [mlip_validation_active_learning.md](mlip_validation_active_learning.md) | MLIP validation and active learning: error metrics, extrapolation, and query strategies |

### Validation and error budgets

| Note | What it explains |
|---|---|
| [cross_method_validation.md](cross_method_validation.md) | Cross-method agreement: what convergence across methods does and does not prove |
| [dft_model_validation.md](dft_model_validation.md) | DFT model validation: functional choice, dispersion, and error budgets for water/metal interfaces |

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

- Written in English; Chinese translations are kept out of the repository.
- Every symbol appears in the notation table of the file where it is used.
- Formulas that matter get a box; intermediate formulas do not.
- A note ends with a checklist, not a summary: a summary restates, a checklist
  forces a decision.
