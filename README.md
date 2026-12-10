# Theory Notes

Principles behind the methods used in this project. One file per method group.

Each note follows the same shape as `plane_wave_expansion_vasp.md`:

1. **Read this first** — the whole idea in one page
2. **Notation** — symbols defined once
3. **Derivation or mechanism** — why it works, not just what it is
4. **Failure modes** — what breaks it, and how you notice
5. **Checklist** — what to record when you actually run it

## Index

| File | What it explains | Status |
|---|---|---|
| [plane_wave_expansion_vasp.md](plane_wave_expansion_vasp.md) | Plane-wave basis, Bloch's theorem, `ENCUT`, k-mesh | written |
| [fft_in_vasp.md](fft_in_vasp.md) | FFT as the real/reciprocal bridge: grid choice, aliasing, `PREC`/`LREAL`, and why charge analysis depends on it | written |
| [vasp_scf_paw.md](vasp_scf_paw.md) | SCF loop, PAW, pseudopotentials, smearing, convergence | written |
| [aimd.md](aimd.md) | AIMD integration, ensembles, thermostats, constraints, and statistical error | written |
| [bader_charge.md](bader_charge.md) | Bader/QTAIM partition, charge conventions, and interface interpretation | written |
| [rdf_structural_analysis.md](rdf_structural_analysis.md) | RDF normalization, coordination, structure factors, and interfaces | written |
| [neb.md](neb.md) | NEB / CI-NEB: minimum energy path and saddle points | written |
| [remd.md](remd.md) | Replica-exchange map: when to use T-REMD versus C-REMD | written |
| [t_remd.md](t_remd.md) | Temperature replica exchange: detailed balance, momentum exchange, acceptance, ladder design | written |
| [c_remd.md](c_remd.md) | Constrained/CV replica exchange, Blue-Moon force, TI, PMF, and project implementation | written |
| [mlip_family.md](mlip_family.md) | MLIP principles: locality, equivariance, DPA vs MACE | written |
| [equivariant_descriptors_spherical_harmonics.md](equivariant_descriptors_spherical_harmonics.md) | Density expansion, power spectrum/bispectrum and ACE body order, local-frame gauges, DeepMD `se_e2_a` comparison, parity, and a numerical seven-property check | written |
| [free_energy_overview.md](free_energy_overview.md) | Free-energy method decision guide: FEP, BAR/MBAR, TI, PMFs, and nonequilibrium work | written |
| [slow_growth.md](slow_growth.md) | Thermodynamic integration, finite-rate slow growth, Jarzynski, and Crooks | written |
| [blue_moon.md](blue_moon.md) | Constrained mean forces, Blue-Moon metric correction, and interface CVs | written |
| [remd_and_free_energy.md](remd_and_free_energy.md) | T-REMD reweighting by T-WHAM/MBAR and PMF estimation | written |
| [charge_density_difference.md](charge_density_difference.md) | Charge-density difference: Δρ construction, sign conventions, NELECT conservation, VESTA rendering | written |
| [charged_interface_thermodynamics.md](charged_interface_thermodynamics.md) | Charged interfaces: potential referencing, pH dependence, and the computational hydrogen electrode | written |
| [cross_method_validation.md](cross_method_validation.md) | Cross-method agreement: what convergence across methods does and does not prove | written |
| [dft_model_validation.md](dft_model_validation.md) | DFT model validation: functional choice, dispersion, and error budgets for water/metal interfaces | written |
| [geometry_optimization_vibrations.md](geometry_optimization_vibrations.md) | Geometry optimisation and vibrational verification: force criteria, imaginary modes, and artefacts | written |
| [interface_electrostatics_work_function.md](interface_electrostatics_work_function.md) | Interface electrostatics: work function, dipole corrections, and potential alignment | written |
| [interface_profiles.md](interface_profiles.md) | Interface profiles: layer-resolved density, orientation, and interfacial excess quantities | written |
| [mlip_validation_active_learning.md](mlip_validation_active_learning.md) | MLIP validation and active learning: error metrics, extrapolation, and query strategies | written |
| [reaction_coordinate_umbrella_wham.md](reaction_coordinate_umbrella_wham.md) | Reaction coordinates, umbrella sampling, and WHAM/MBAR reconstruction | written |
| [surface_slab_model.md](surface_slab_model.md) | Surface slab construction: termination, thickness, vacuum, and dipole | written |

## Conventions

- Written in English to match `plane_wave_expansion_vasp.md`.
- Every symbol appears in the notation table of the file where it is used.
- Formulas that matter get a box; formulas that are only intermediate do not.
- Each method note includes a **Model structure** table that names its assumptions, errors, and failure criteria.
- Each note ends with a checklist, not a summary. A summary restates; a checklist forces a decision.
