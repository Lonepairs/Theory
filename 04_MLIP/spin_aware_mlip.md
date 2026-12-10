# Spin-Aware Machine-Learned Interatomic Potentials

## 0. Read This First

A conventional MLIP is a function of atomic positions only:

$$
E=E(\{\mathbf R_i\}).
$$

For a magnetic material this is incomplete. The same geometry can have different
energies depending on the magnetic order: ferromagnetic, antiferromagnetic,
disordered local moments, or a noncollinear spin texture. A geometry-only model
averages over those states and can miss the energy differences that control phase
stability, defects, and finite-temperature magnetism.

A spin-aware potential makes the magnetic degrees of freedom explicit:

$$
\boxed{\;
E=E\bigl(\{\mathbf R_i\},\{\mathbf m_i\}\bigr),
\qquad
\mathbf F_i=-\frac{\partial E}{\partial \mathbf R_i},
\qquad
\boldsymbol\tau_i=-\frac{\partial E}{\partial \mathbf m_i}
\;}
$$

Here $\mathbf m_i$ may be a scalar moment magnitude (collinear) or a vector
moment (noncollinear). The second derivative defines the magnetic torque or
effective field used in spin-lattice dynamics.

The central modelling question is **which magnetic degrees of freedom are
independent and which are relaxed**. A collinear potential that predicts only
moment magnitudes is much cheaper than a noncollinear potential that carries a
vector on every atom, but it cannot describe canting, domain walls, or
spin-orbit effects.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf R_i$ | position of atom $i$ |
| $\mathbf m_i$ | magnetic moment of atom $i$ (scalar or vector) |
| $m_i=|\mathbf m_i|$ | moment magnitude |
| $\hat{\mathbf m}_i$ | moment direction |
| $S$ | a spin configuration $\{\mathbf m_i\}$ |
| $E(\mathbf R,S)$ | spin-dependent potential energy |
| $J_{ij}$ | Heisenberg exchange coupling |
| $\mathbf F_i$ | atomic force |
| $\boldsymbol\tau_i$ | magnetic torque / effective field |
| $\mu_B$ | Bohr magneton |
| $T_C$, $T_N$ | Curie and Néel temperatures |
| $E_{\rm DFT}$ | reference spin-polarized DFT energy |
| $\lambda$ | spin-lattice coupling strength (schematic) |

## 2. Why a geometry-only model fails

Magnetic energies are small compared with chemical bond energies — often a few
meV per atom — but they decide which structure is stable at finite temperature.
Typical consequences of ignoring spin:

- the nonmagnetic and ferromagnetic phases are assigned the same energy;
- point-defect formation energies depend on the local moment;
- phonon frequencies shift between magnetic states;
- the bcc–fcc energy difference in iron is misrepresented;
- a paramagnetic state is replaced by an unphysical average geometry;
- magnetic phase transitions and critical temperatures cannot be predicted.

DFT provides the reference energy surface $E_{\rm DFT}(\mathbf R,S)$ in several
ways:

| Reference mode | What is fixed | What is relaxed |
|---|---|---|
| standard spin-polarized DFT | initial moment pattern | moment magnitude |
| constrained DFT | local moments | selected components |
| disordered local moments (DLM) | random up/down pattern | magnitude |
| noncollinear DFT | moment directions | magnitude and direction |
| spin-spiral calculations | propagation vector | exchange parameters |

The training data must state which mode was used. A potential trained on
collinear magnitudes cannot be expected to reproduce a noncollinear calculation.

## 3. Levels of spin modelling

### 3.1 Scalar moments (collinear, magnitude only)

The energy is written as $E(\mathbf R,\{m_i\})$ with $m_i$ a scalar. The model is
trained on energies and moments, and at evaluation the moments are relaxed
together with the geometry. Magnetic Moment Tensor Potentials (mMTPs) are the
canonical example: the energy expansion contains both positional and magnetic
basis functions, and a two-step minimization alternates atomic and spin
relaxation.

This level captures:

- ferromagnetic versus antiferromagnetic energetics through local moment
  patterns;
- longitudinal moment fluctuations;
- disordered local moments;
- phonon renormalization across magnetic states.

It does not capture canting or vector torques.

### 3.2 Collinear directions (Ising/Heisenberg)

If the moment direction is constrained to an axis, the state is specified by
signs $s_i=\pm1$ or by a scalar projection. Spin-dependent symmetry functions can
distinguish up/down neighbours. This is enough for simple Heisenberg models and
for collinear antiferromagnets, but not for noncollinear textures.

### 3.3 Vector moments (noncollinear)

The energy depends on vector moments, and the model must respect a global spin
rotation (unless spin-orbit coupling is included). The natural architecture is
an equivariant message-passing network with separate position and spin channels.
SpinGNN, for example, uses a Heisenberg edge network for exchange-like
spin-lattice terms and a spin-distance edge network for higher-order coupling;
it predicts energies and torques and can drive large-scale spin-lattice dynamics.

The minimal physical baseline is a Heisenberg model,

$$
E\approx E_0-\sum_{i<j}J_{ij}\,\mathbf m_i\cdot\mathbf m_j
+\text{higher-order and anisotropic terms},
$$

but real materials require biquadratic, four-spin, and spin-lattice terms. A
learned potential can represent those terms without writing them explicitly,
provided the training data cover the relevant spin configurations.

## 4. Descriptors and architectures

| Approach | Spin input | Typical output | Strength | Limitation |
|---|---|---|---|---|
| magnetic MTP | scalar moments | energy, forces, moments | data efficient; explicit moment relaxation | collinear only |
| spin-dependent ACSF | local up/down labels or moments | energy, forces | simple; fits into Behler–Parrinello workflows | descriptor design; collinear |
| CHGNet-style | scalar magnetic moments as node attributes | energy, forces, moments | universal; moment as charge-state proxy | magnitude only |
| SpinGNN | vector moments | energy, forces, torques | noncollinear; large-scale spin-lattice dynamics | more complex; data hungry |
| equivariant magnetic GNN | vector moments | energy, forces, torques | symmetry exact; expressive | implementation and training cost |

Two symmetry requirements are easy to state and easy to violate:

1. **Global spin rotation.** Without spin-orbit coupling, rotating all moments
   together must not change the energy. A model that uses only dot products
   $\mathbf m_i\cdot\mathbf m_j$ satisfies this; a model that uses absolute
   Cartesian components does not.
2. **Time reversal.** Reversing all moments must leave the energy unchanged in
   the absence of an external field. This forbids odd powers of the total
   magnetization unless a field is supplied.

With spin-orbit coupling, global spin rotation is broken and the model must use
the full crystal symmetry, not just the spin-rotation group.

## 5. Training

A spin-aware loss adds moment and torque terms:

$$
\mathcal L
=w_E\mathcal L_E
+w_F\mathcal L_F
+w_S\mathcal L_S
+w_m\mathcal L_m
+w_\tau\mathcal L_\tau .
$$

Practical points:

- **Moment labels are not optional.** A model trained only on energies can fit
  the energy while assigning unphysical moments. Add moment and, for
  noncollinear systems, torque labels.
- **Cover the magnetic states.** Include ferromagnetic, antiferromagnetic,
  disordered, and strained configurations. A potential trained only on the
  ground-state order will not describe the paramagnetic phase.
- **Constrain consistently.** If DFT used constrained moments, the training
  energy belongs to that constrained ensemble; do not mix it with unconstrained
  energies without recording the difference.
- **Relax moments at evaluation.** For scalar-moment models, minimize the energy
  with respect to $m_i$ at each geometry; otherwise the predicted energy is not
  the ground-state energy for that structure.
- **Validate against magnetic observables.** Phonon spectra in different
  magnetic states, defect energies, magnetic moment distributions, and the
  ordering temperature are stronger tests than energy RMSE alone.

## 6. Model structure

| Item | Content |
|---|---|
| State space | Atomic positions plus magnetic moments (scalar or vector) |
| Observable | Energy; forces; magnetic torques; moments |
| Control parameters | Moment type (scalar/vector), spin cutoff, magnetic basis, exchange cutoff, network width, loss weights |
| Approximation chain | Collinear or noncollinear truncation; finite magnetic basis; finite training spin configurations; finite data; moment relaxation |
| Error terms | Spin-state coverage; collinear approximation; missing spin-orbit terms; moment label noise; DFT functional; extrapolation in moment magnitude or direction |
| Failure criterion | Energy depends on the initial moment guess; moments relax to unphysical values; magnon or torque predictions fail; ordering temperature is wrong |

## 7. Failure modes

| Symptom | Likely cause | Check |
|---|---|---|
| Same geometry, different energies in validation | magnetic state not in the descriptor | compare moments and spin order for the two cases |
| FM/AFM ordering reversed | training data dominated by one order | test both orders; inspect exchange sign |
| Moments drift in MD | no moment relaxation or no moment loss | monitor $\sum_i m_i$ and local moments |
| Torques inconsistent with energy | separate torque head not derived from $E$ | finite-difference $E$ with respect to a small spin rotation |
| Noncollinear canting missed | collinear model | test a spin spiral or canted configuration |
| Ordering temperature wrong | missing spin fluctuations or finite-size effects | compare $T_C$/$T_N$ across supercells |
| Spin-orbit effects absent | no SOC in reference or model | check anisotropy and Dzyaloshinskii–Moriya terms |

## 8. Checklist

- [ ] magnetic degree of freedom defined: scalar magnitude, collinear sign, or vector
- [ ] DFT spin mode and constrained/unconstrained ensemble recorded
- [ ] training set covers FM, AFM, disordered, and strained states
- [ ] global spin-rotation and time-reversal symmetry checked
- [ ] energy, force, moment, and torque errors reported separately
- [ ] moment relaxation protocol at evaluation
- [ ] phonon or magnon test in at least two magnetic states
- [ ] finite-size and ordering-temperature check
- [ ] spin-orbit coupling stated explicitly if relevant

---

## Relation

- **[mlip_family.md](mlip_family.md)** — the geometry-only architectures that
  spin-aware models extend.
- **[message_passing_neural_network.md](message_passing_neural_network.md)** —
  the graph backbone used by SpinGNN and related models.
- **[equivariant_descriptors_spherical_harmonics.md](equivariant_descriptors_spherical_harmonics.md)**
  — the equivariance language needed for vector moments.
- **[dft_model_validation.md](../05_Validation/dft_model_validation.md)** — spin
  polarization and functional choice are part of the reference error budget.

## References

- I. Novikov, B. Grabowski, F. Körmann, and A. Shapeev, *Magnetic Moment Tensor
  Potentials for collinear spin-polarized materials reproduce different magnetic
  states of bcc Fe*, npj Comput. Mater. **8**, 13 (2022).
  [doi:10.1038/s41524-022-00696-9](https://doi.org/10.1038/s41524-022-00696-9)
- H. Yu, Y. Zhong, L. Hong, C. Xu, W. Ren, X. Gong, and H. Xiang,
  *Spin-dependent graph neural network potential for magnetic materials*, Phys.
  Rev. B **109**, 144426 (2024).
  [doi:10.1103/PhysRevB.109.144426](https://doi.org/10.1103/PhysRevB.109.144426)
- D. Dragoni, T. D. Daff, G. Csányi, and N. Marzari, *Achieving DFT accuracy
  with a machine-learning interatomic potential: Thermomechanics and defects in
  bcc ferromagnetic iron*, Phys. Rev. Materials **2**, 013808 (2018).
  [doi:10.1103/PhysRevMaterials.2.013808](https://doi.org/10.1103/PhysRevMaterials.2.013808)
- B. Deng, P. Zhong, K. Jun, J. Riebesell, K. Han, C. J. Bartel, and G. Ceder,
  *CHGNet as a pretrained universal neural network potential for
  charge-informed atomistic modelling*, Nat. Mach. Intell. **5**, 1031 (2023).
  [doi:10.1038/s42256-023-00716-3](https://doi.org/10.1038/s42256-023-00716-3)
