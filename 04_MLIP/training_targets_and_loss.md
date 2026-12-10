# Training Targets and Loss Design for MLIPs

## 0. Read This First

An MLIP is only as good as the quantities it is trained on and the weights those
quantities receive. Geometry alone does not define the target: energies, forces,
stress, magnetic moments, and charges are different observables with different
units, different noise levels, and different information content.

The practical rule is:

- **energy** fixes the absolute level and the extensive scaling;
- **forces** fix the slope of the energy surface and dominate the number of
  constraints;
- **stress** fixes the response to cell deformation;
- **moments, charges, or torques** fix electronic or magnetic state variables
  that are otherwise hidden.

$$
\boxed{\;
\mathcal L
=w_E\mathcal L_E
+w_F\mathcal L_F
+w_S\mathcal L_S
+w_m\mathcal L_m
+\cdots,
\qquad
\mathcal L_E=\frac{1}{N_c}\sum_{s}
\left(\hat e_s-e_s\right)^2
\;}
$$

where $e_s=E_s/N_s$ is the energy per atom. The choice of normalization and
weights is part of the model definition, not a cosmetic detail.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $s$ | configuration index |
| $N_c$ | number of configurations |
| $N_s$ | number of atoms in configuration $s$ |
| $N_{\rm at,tot}=\sum_s N_s$ | total number of atoms across the training set |
| $E_s$ | total energy of configuration $s$ |
| $e_s=E_s/N_s$ | energy per atom |
| $\mathbf F_{s,i}$ | force on atom $i$ in configuration $s$ |
| $\boldsymbol\sigma_s$ | stress tensor of configuration $s$ |
| $\mathbf m_{s,i}$ | magnetic moment (or other state label) |
| $\hat{\cdot}$ | model prediction |
| $w_E,w_F,w_S,w_m$ | loss weights |
| $\sigma_n$ | observation noise (not stress) |
| $\epsilon$ | strain tensor |
| $V$ | cell volume |

## 2. What each target constrains

### 2.1 Energy

Energy is a scalar per configuration. Training on total energy directly biases
the loss toward large cells, because a 200-atom cell contributes a larger
squared error than a 20-atom cell for the same energy per atom. Use per-atom
normalization,

$$
\mathcal L_E=\frac{1}{N_c}\sum_s
\left(\frac{\hat E_s-E_s}{N_s}\right)^2,
$$

or equivalently train on $e_s$. Remove isolated-atom reference energies first;
otherwise the model spends capacity reproducing a large constant offset.

Energy differences between configurations are often more important than
absolute energies. If the application is adsorption, defect formation, or a
reaction barrier, consider adding a loss on the relevant difference or on a
reference-corrected energy.

### 2.2 Forces

Forces are the negative gradient of the energy,

$$
\mathbf F_i=-\frac{\partial E}{\partial \mathbf R_i},
$$

so a force label carries local slope information. A configuration with $N$ atoms
provides $3N$ force components but only one energy. This is why force labels
dominate the constraint count and why energy-only fits can look good while
forces are poor.

Force labels also carry noise:

- DFT forces are converged to a finite tolerance, not exact;
- Pulay stress and basis effects can contaminate forces;
- constrained or frozen atoms produce labels that are not derivatives of the
  unconstrained energy;
- finite-difference forces and analytic forces can differ.

Do not treat force noise as zero. A model that fits force noise exactly is
overfitting.

### 2.3 Stress and virial

Stress constrains the response to strain and is essential for cell optimization,
phase stability, and NPT simulations. A consistent definition is

$$
\sigma_{ij}=\frac{1}{V}\frac{\partial E}{\partial \epsilon_{ij}},
$$

up to the sign convention of the code. The convention must be fixed before
training: some codes report the physical stress, others report its negative, and
some report a pressure-like quantity. Mixing conventions produces a model that
looks trained but has the wrong sign.

Stress also depends on the basis and cutoff (Pulay stress), so the reference
calculation must be converged with respect to cell and basis. For slab
calculations, the in-plane and out-of-plane components have different meaning;
do not fit a single scalar pressure if the application needs the full tensor.

### 2.4 Other labels

Depending on the model, additional targets may be available:

- magnetic moments or torques;
- atomic charges or charge transfer;
- electronic gaps or other scalar observables;
- adsorption energies or barrier heights as derived quantities.

Each extra label adds information but also a weighting problem. A charge label
in units of $e$ and an energy in eV cannot share a naive mean-square loss.

## 3. The loss function

A standard multi-target loss is

$$
\mathcal L
=w_E\frac{1}{N_c}\sum_s\left(\hat e_s-e_s\right)^2
+w_F\frac{1}{3N_{\rm at,tot}}
\sum_{s,i,\alpha}\left(\hat F_{s,i,\alpha}-F_{s,i,\alpha}\right)^2
+w_S\frac{1}{9N_c}\sum_s
\left\|\hat{\boldsymbol\sigma}_s-\boldsymbol\sigma_s\right\|_F^2
+\cdots .
$$

Design choices:

- **Normalization.** Per-atom for extensive quantities; per-component for
  vectors and tensors; per-volume for stress if the cell sizes vary strongly.
- **Units.** Convert everything to a consistent unit system before weighting.
  A force RMSE in eV/Å and a stress RMSE in GPa are not comparable numbers.
- **Target scale.** Normalize each term by the variance or a robust scale of its
  reference values. Otherwise the largest-magnitude target dominates.
- **Robustness.** Huber or trimmed losses reduce the influence of unconverged
  labels and outliers.
- **Regularization.** Weight decay and smoothness penalties are not substitutes
  for data coverage, but they stabilize small datasets.

### 3.1 Weight selection

Three common strategies:

| Strategy | Idea | Risk |
|---|---|---|
| fixed weights | choose by validation | requires a sweep; sensitive to units |
| uncertainty weighting | learn noise scales | can down-weight a hard but important target |
| gradient balancing | equalize gradient magnitudes | can hide a target that is simply not learned |

A practical protocol is to start with energy and force, add stress once the
energy/force trade-off is understood, and then tune the weights on a held-out
trajectory. Report the full error vector, not a single scalar loss.

### 3.2 Why force weighting can go wrong

Forces are numerous and local. If the force weight is too high:

- the model may fit force noise;
- energy differences and barrier heights can degrade;
- long-wavelength modes can be under-constrained;
- stress and cell response can be sacrificed.

If the force weight is too low:

- the energy surface can be accurate on the training frames but have the wrong
  slope between them;
- MD trajectories drift;
- saddle points and barriers are unreliable.

The right balance depends on the application. A potential intended for MD needs
forces; a potential intended only for static energy ranking may tolerate a
larger energy weight, but should still be checked on forces.

## 4. Data splitting and leakage

Random frame splits leak information. MD frames from the same trajectory are
highly correlated; a model can memorize a trajectory and appear to generalize.
Split by:

- trajectory or simulation seed;
- temperature or pressure;
- phase or composition;
- surface termination or defect type;
- time block, not individual frame.

For a deployment test, hold out an entire class of configuration that the model
has never seen (a different surface, a different coordination environment, a
different strain range). Report both in-distribution and out-of-distribution
errors.

Also consider the effective sample size: 100,000 frames from one 100 ps
trajectory may contain far fewer independent configurations than 100,000 frames
from many short trajectories.

## 5. Practical training protocol

1. **Clean the references.** Converge $k$-points, cutoff, smearing, and forces;
   record the DFT settings.
2. **Set the energy zero.** Subtract isolated-atom energies or use a consistent
   reference.
3. **Start with energy + force.** Use per-atom energy normalization.
4. **Add stress** if the application involves cell changes, NPT, or phase
   stability.
5. **Check force consistency.** Compare analytic forces with finite differences
   of the energy for a few configurations.
6. **Inspect learning curves.** Plot energy and force error versus training-set
   size; a flat curve suggests a representation limit, not a data limit.
7. **Test on a withheld trajectory.** Report errors by class, not only the
   aggregate.
8. **Run an NVE test.** Energy conservation exposes force inconsistencies that
   static metrics miss.
9. **Document the loss.** Weights, normalization, units, and reference
   conventions belong in the model card.

## 6. Model structure

| Item | Content |
|---|---|
| State space | Atomic configurations with one or more target observables |
| Observable | Energy, forces, stress, moments, charges, or derived quantities |
| Control parameters | Loss weights, normalization, reference energies, noise model, train/validation split |
| Approximation chain | Finite representation; finite data; finite optimization; target noise; reference-method error |
| Error terms | Energy offset; force noise; stress convention; class imbalance; leakage; overfitting; underweighted target |
| Failure criterion | Good aggregate loss but bad forces or stress; validation error jumps on a new trajectory; energy conservation fails in NVE |

## 7. Failure modes

| Symptom | Likely cause | Check |
|---|---|---|
| Energy RMSE small, force RMSE large | energy-dominated loss | force error by class; increase force weight |
| Force RMSE small, barrier heights wrong | force overfitting or missing energy differences | barrier test; energy-difference loss |
| Stress sign flipped | code convention mismatch | compare to a known strain response |
| Error scales with cell size | total-energy loss without per-atom normalization | switch to per-atom energy |
| Validation much worse than training | trajectory leakage | group split by trajectory/phase |
| Model fits noise | force or energy labels unconverged | check DFT convergence; robust loss |
| One target ignored | unit/scale imbalance | normalize by target variance; inspect gradients |
| MD drifts despite good static errors | force inconsistency or cutoff discontinuity | NVE test; finite-difference forces |

## 8. Checklist

- [ ] target definitions and units recorded
- [ ] energy reference and per-atom normalization
- [ ] force convergence and treatment of constrained atoms
- [ ] stress sign convention and full tensor versus scalar
- [ ] loss weights and normalization scheme
- [ ] train/validation/test split by trajectory or class
- [ ] energy, force, and stress errors reported separately
- [ ] force finite-difference check
- [ ] NVE energy-conservation test
- [ ] out-of-distribution test on a withheld configuration class

---

## Relation

- **[mlip_family.md](mlip_family.md)** — the architectures whose outputs these
  targets supervise.
- **[mlip_validation_active_learning.md](mlip_validation_active_learning.md)** —
  how to turn the resulting errors into validation evidence and query decisions.
- **[kernel_potentials_soap_gap.md](kernel_potentials_soap_gap.md)** — the same
  targets inside a Gaussian-process likelihood.
- **[spin_aware_mlip.md](spin_aware_mlip.md)** — additional moment and torque
  targets for magnetic systems.
- **[aimd.md](../03_MD_FreeEnergy/aimd.md)** — the NVE/NVT tests that expose
  force and stress inconsistencies.

## References

- J. Behler and M. Parrinello, *Generalized neural-network representation of
  high-dimensional potential-energy surfaces*, Phys. Rev. Lett. **98**, 146401
  (2007).
  [doi:10.1103/PhysRevLett.98.146401](https://doi.org/10.1103/PhysRevLett.98.146401)
- L. Zhang, J. Han, H. Wang, R. Car, and W. E, *Deep potential molecular
  dynamics: A scalable model with the accuracy of quantum mechanics*, Phys. Rev.
  Lett. **120**, 143001 (2018).
  [doi:10.1103/PhysRevLett.120.143001](https://doi.org/10.1103/PhysRevLett.120.143001)
- A. Kendall, Y. Gal, and R. Cipolla, *Multi-task learning using uncertainty to
  weigh losses for scene geometry and semantics*, CVPR 2018.
  [arXiv:1705.07115](https://arxiv.org/abs/1705.07115)
- O. H. Nielsen and R. M. Martin, *Quantum-mechanical theory of stress and
  force*, Phys. Rev. B **32**, 3780 (1985).
  [doi:10.1103/PhysRevB.32.3780](https://doi.org/10.1103/PhysRevB.32.3780)
- F. Ercolessi and J. B. Adams, *Interatomic potentials from first-principles
  calculations: The force-matching method*, Europhys. Lett. **26**, 583 (1994).
  [doi:10.1209/0295-5075/26/8/005](https://doi.org/10.1209/0295-5075/26/8/005)
