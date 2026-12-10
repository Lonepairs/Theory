# Geometry Optimization and Vibrational Verification

## 0. Read This First

Every adsorption energy, charge analysis, NEB barrier, and harmonic free-energy correction starts from a stationary nuclear geometry. A small final energy change is not enough: the gradient must be small in every free coordinate, and the Hessian must have the signature expected for the claimed stationary point.

Let $\mathbf R$ collect the Cartesian coordinates of the atoms that are allowed to move, let $E(\mathbf R)$ be the converged Born-Oppenheimer energy for the chosen electronic model, and let $\mathbf F=-\nabla_{\mathbf R}E$ be the force. A local minimum satisfies $\mathbf F=\mathbf 0$ and has a positive-semidefinite Hessian. A first-order saddle also satisfies $\mathbf F=\mathbf 0$, but its Hessian has exactly one negative eigenvalue.

$$
\boxed{\text{stationary geometry: }\lVert\mathbf F\rVert\to0;\qquad \text{minimum: }n_{-}(\mathbf H)=0;\qquad \text{first-order saddle: }n_{-}(\mathbf H)=1}
$$

Here $\mathbf H=\nabla_{\mathbf R}^2E$ and $n_{-}$ counts negative eigenvalues after the stated constraints and translations are treated. A vibrational calculation tests the Hessian; it does not repair an unconverged geometry.

This note is for the water/metal structures used with `surface_slab_model.md`, `vasp_scf_paw.md`, `aimd.md`, and `neb.md`. It explains which convergence statement is being made, how fixed slab layers change the state space, and how to pass a verified minimum or saddle to NEB or a free-energy calculation. Numerical tolerances are model controls, not universal constants.

Keep the statement types separate. `EDIFFG` is a stopping **criterion**; a force threshold is a numerical **requirement**; the Hessian signature is a **stationary-point classification**; and a harmonic free-energy correction is an **approximation** around that stationary point.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf R$ | Cartesian coordinates of the free ions |
| $N$ | Total number of atoms in the model |
| $N_{\mathrm{free}}$ | Number of atoms not fixed by selective dynamics |
| $E(\mathbf R)$ | Electronic Born-Oppenheimer energy at converged SCF state |
| $\mathbf F_i=-\partial E/\partial\mathbf R_i$ | Force on atom $i$ |
| $\mathbf H=\nabla^2_{\mathbf R}E$ | Nuclear Hessian in the chosen coordinate subspace |
| $\lambda_j$ | Mass-unweighted Hessian eigenvalue |
| $\omega_j$ | Mass-weighted angular frequency, with $\omega_j^2$ proportional to a Hessian eigenvalue |
| $\nu_j=\omega_j/(2\pi)$ | Vibrational frequency |
| $\Delta R$ | Finite-difference displacement magnitude |
| `EDIFF` | Electronic SCF energy-convergence threshold in VASP |
| `EDIFFG` | Ionic stopping criterion in VASP |
| `IBRION=1` | Quasi-Newton ionic update in VASP |
| `IBRION=2` | Conjugate-gradient ionic update in VASP |
| $E_{\mathrm{ZPE}}$ | Harmonic zero-point energy |
| $n_{-}(\mathbf H)$ | Number of negative Hessian eigenvalues |
| $\delta E$ | Energy change between successive ionic steps |

## 2. What geometry optimization is solving

### 2.1 Stationarity and local classification

**Definition.** A stationary point in the allowed coordinate subspace obeys

$$
\mathbf F(\mathbf R^*)=-\nabla E(\mathbf R^*)=\mathbf 0.
$$

For a small displacement $\delta\mathbf R$, Taylor expansion gives

$$
E(\mathbf R^*+\delta\mathbf R)=E(\mathbf R^*)+\underbrace{\nabla E(\mathbf R^*)\cdot\delta\mathbf R}_{=0}
 +\frac12\delta\mathbf R^{\mathsf T}\mathbf H\delta\mathbf R+O(\lVert\delta\mathbf R\rVert^3).
$$

If all eigenvalues of $\mathbf H$ are positive, the quadratic term is positive for every nonzero displacement and the point is a strict local minimum within that subspace. If one eigenvalue is negative, the energy decreases in one eigendirection and the point is a first-order saddle. This is a **local classification theorem** under differentiability and a sufficiently small displacement; it says nothing about whether the minimum is global.

For a constrained slab, the classification applies only to free coordinates. A fixed atom can have a nonzero force without invalidating the constrained minimum; that force is the reaction force of the constraint. Report it separately and do not include fixed-atom forces in the free-coordinate stopping test.

### 2.2 Energy and force stopping tests

VASP's `EDIFFG` has two distinct modes. If `EDIFFG < 0`, ionic relaxation stops when the largest absolute force component is below $|\texttt{EDIFFG}|$ in the code's force units. If `EDIFFG > 0`, it stops when the energy change between ionic steps is below `EDIFFG`. The tag therefore changes the mathematical quantity being tested; the sign is not a cosmetic convention.

For free atoms, define the componentwise and norm diagnostics

$$
F_{\max}=\max_{i\in\mathrm{free},\,\alpha\in\{x,y,z\}}|F_{i\alpha}|,
\qquad
F_{2}=\left(\sum_{i\in\mathrm{free}}\sum_\alpha F_{i\alpha}^2\right)^{1/2}.
$$

A force criterion controls the gradient directly. It is the appropriate primary criterion for adsorption geometries, slab relaxations, and NEB endpoints because two structures with similar total energies can still have different forces. An energy criterion is useful for coarse screening or when forces are known to be noisy, but it can stop at a shallow slope when successive steps become small.

The finite-step relation

$$
\delta E=E(\mathbf R+\delta\mathbf R)-E(\mathbf R)
\simeq-\mathbf F\cdot\delta\mathbf R
$$

shows why a small $\delta E$ does not imply a small $\mathbf F$: the displacement $\delta\mathbf R$ may itself be small or nearly perpendicular to the force. Conversely, a small force criterion does not guarantee a converged energy if the SCF energy has an uncontrolled numerical error. Set `EDIFF` tighter than the desired ionic energy precision as discussed in `vasp_scf_paw.md`.

### 2.3 Practical threshold hierarchy

Choose the force threshold from the observable. A loose threshold can be adequate for generating exploratory structures; adsorption energies, vibrational frequencies, and NEB endpoints need a tighter threshold than the expected energy correction. Repeat one representative structure with a tighter `EDIFFG` and compare energy, forces, key bond lengths, and frequencies.

Do not quote the stopping threshold as an uncertainty bar. The residual gradient gives a scale for local error, but the actual geometry and energy error also depend on the Hessian condition number, SCF noise, basis-set convergence, and whether the state is in the intended basin. Tighten `EDIFF`, `ENCUT`, k points, and smearing as required by `vasp_scf_paw.md` before interpreting a small force difference.

## 3. Ionic algorithms and convergence diagnosis

### 3.1 `IBRION=1`: quasi-Newton

The quasi-Newton family approximates the inverse Hessian from previous positions and forces. In a schematic update,

$$
\mathbf R_{m+1}=\mathbf R_m+\mathbf B_m\mathbf F_m,
$$

where $\mathbf B_m$ estimates the inverse curvature with a sign convention chosen for downhill motion. The method can converge rapidly near a smooth minimum because curvature information accumulates. It can behave poorly when the starting geometry is far from the basin, when atoms switch bonding patterns, or when forces contain SCF noise.

### 3.2 `IBRION=2`: conjugate gradient

Conjugate-gradient relaxation constructs search directions that are conjugate with respect to a local quadratic model. For a strictly quadratic function with an exact line search, conjugate gradients terminate in at most the number of independent dimensions; real DFT surfaces violate those assumptions, so this is a local convergence statement rather than a guarantee.

The first direction is $\mathbf p_0=-\mathbf g_0$ with $\mathbf g_0=\nabla E$. Subsequent directions have the form

$$
\mathbf p_{m+1}=-\mathbf g_{m+1}+\beta_m\mathbf p_m,
$$

where $\beta_m$ is chosen by the implementation. The method is usually robust for rough starts but may take many steps in a narrow, ill-conditioned valley.

### 3.3 Diagnosing slow or oscillatory relaxation

Record $E_m$, $F_{\max,m}$, the largest displacement, and the identity of the atoms carrying the largest force. Then classify the trace:

| Trace | Likely cause | Diagnostic action |
|---|---|---|
| Force alternates sign with growing amplitude | Step too aggressive or bad curvature estimate | Reduce ionic step control, restart, try `IBRION=2` |
| Energy falls but force plateaus | SCF noise, constrained mode, or wrong basin | Tighten `EDIFF`, inspect free-atom forces and charge state |
| One atom moves repeatedly between sites | Bond rearrangement or bad initial geometry | Use staged relaxation and smaller initial steps |
| Only slab bottom atoms carry force | Too many fixed layers or incompatible surface stress | Relax one more layer and compare |
| Symmetry keeps returning a high-symmetry structure | Symmetry constraint blocks the distortion | Test with symmetry disabled when physically justified |
| Steps become tiny without small force | Line search or trust radius is limiting motion | Change algorithm, restart from last stable geometry, inspect SCF |

A restart is a diagnostic only if the same electronic settings, charge state, and constraints are retained. Changing several controls at once hides the source of the slow convergence.

## 4. Partial relaxation of slabs

### 4.1 Why fix bottom layers

A finite slab represents a semi-infinite solid. Fixing the deepest layers approximates the bulk constraint and prevents the entire slab from translating or reconstructing because the model has a free bottom surface. In VASP this is implemented with selective dynamics in the POSCAR; the fixed layers remain part of the electronic problem but are removed from the ionic coordinate subspace.

### 4.2 Selecting the number of fixed layers

Start from the layer-resolved displacement and force profiles of a fully or partially relaxed test. Fix layers that remain bulk-like under the surface perturbation, then relax at least the top layers whose bond lengths or charges change. Increase the number of relaxed layers until the target observable (adsorption energy, work function, dipole, or interfacial geometry) changes below its stated tolerance.

There is no universal layer count. A metal with a short screening length may converge with fewer layers than a reconstructed or low-coordination surface. The required count can also increase when water adsorption changes the surface charge distribution. `surface_slab_model.md` supplies the geometric slab checks; this note supplies the ionic convergence test.

If too many layers are fixed, the surface stress and relaxation field are artificially truncated. Bond lengths, adsorption heights, work functions, and vibrational modes can shift. If too few layers are fixed, the slab can bend, translate, or develop an artificial second surface response; the energy may look converged while the dipole and force distribution are not.

### 4.3 Constraint-aware forces and frequencies

For $N_{\mathrm{free}}$ free atoms there are $3N_{\mathrm{free}}$ Cartesian coordinates before removing rigid motions. A frequency calculation that displaces fixed atoms is not the Hessian of the optimized constrained model. Either keep fixed atoms out of the displacement set or state that a full-slab Hessian is being computed after releasing them.

The constrained Hessian is the submatrix

$$
\mathbf H_{\mathrm{free}}=\left[\frac{\partial^2E}{\partial R_a\partial R_b}\right]_{a,b\in\mathrm{free}}.
$$

Deleting rows and columns is valid for a holonomic coordinate fixing at the specified geometry; it does not recover the vibrational response of a slab whose fixed atoms would physically move. Convergence with respect to the fixed/free partition is therefore required for claims about low-frequency collective modes.

## 5. Finite-difference frequencies

### 5.1 Hessian from displaced forces

For free Cartesian coordinate $R_a$, displace by $\pm\Delta R$ and evaluate converged forces. Since $F_b=-\partial E/\partial R_b$,

$$
H_{ba}=\frac{\partial^2E}{\partial R_b\partial R_a}
=-\frac{\partial F_b}{\partial R_a}
\simeq-\frac{F_b(R_a+\Delta R)-F_b(R_a-\Delta R)}{2\Delta R}+O(\Delta R^2).
$$

The central difference cancels the leading odd truncation term. It requires two force calculations per displaced coordinate, unless symmetry or a code-specific displacement strategy reduces the set. The SCF force error must be smaller than the force change caused by $\Delta R$; otherwise the Hessian is dominated by numerical noise.

### 5.2 Choosing $\Delta R$ and testing it

A displacement that is too small suffers cancellation and SCF noise; one that is too large samples anharmonic curvature. Compute representative frequencies with $\Delta R$, $\Delta R/2$, and $2\Delta R$ and check stability of the sign and magnitude of the important modes. The appropriate value depends on the method, mass, and stiffness; report it rather than treating it as a hidden code default.

### 5.3 Mass weighting and mode count

Let $M$ be the diagonal matrix of atomic masses. The mass-weighted Hessian is

$$
\widetilde{\mathbf H}=M^{-1/2}\mathbf H_{\mathrm{free}}M^{-1/2}.
$$

Its eigenproblem is $\widetilde{\mathbf H}\mathbf e_j=\omega_j^2\mathbf e_j$. Positive eigenvalues give real frequencies $\nu_j=\omega_j/(2\pi)$; negative eigenvalues give imaginary frequencies conventionally written $i|\nu_j|$. The number of computed modes is $3N_{\mathrm{free}}$ before symmetry or rigid-motion removal.

For an isolated nonlinear molecule with all atoms free, removing three translations and three rotations leaves $3N-6$ vibrational modes; a linear molecule has $3N-5$. A periodic slab at the Gamma point is not an isolated molecule: translational acoustic modes, fixed atoms, cell constraints, and surface periodicity determine which zero modes should be present. Do not blindly demand $3N-6$ for a constrained periodic slab; report the actual free-coordinate dimension and the symmetry/constraint reduction.

### 5.4 Symmetry reduction

Symmetry can reduce the number of displacements and classify modes, but only if the optimized structure and electronic state possess that symmetry. Adsorbates, defects, magnetic order, asymmetric water layers, and numerical noise can break it. A symmetry-reduced Hessian can miss a distortion that lowers the symmetry. Compare a symmetry-enabled calculation with a symmetry-disabled test when a low mode or imaginary mode is important.

## 6. Reading imaginary frequencies and adding zero-point energy

### 6.1 Minimum versus saddle

At a true minimum all non-removed harmonic modes are real. One significant imaginary mode means the point is a first-order saddle, provided its eigenvector connects the intended reactant and product basins. Two or more significant imaginary modes indicate a higher-order stationary point, an unconverged geometry, or an inconsistent Hessian. A tiny imaginary value can arise from translational leakage, finite-difference noise, incomplete SCF convergence, or residual forces; test displacement, force, and geometry convergence before classifying it.

Visualize the eigenvector and displace both signs. A first-order saddle should descend toward the two intended sides after a short relaxation. The sign count alone cannot identify the chemical reaction coordinate.

### 6.2 Harmonic zero-point correction

For real positive frequencies, the harmonic zero-point energy is

$$
E_{\mathrm{ZPE}}=\frac12\sum_{j\in\mathrm{real}}h\nu_j.
$$

For a reaction or adsorption process, the correction is a difference between the stationary points,

$$
\Delta E_{\mathrm{ZPE}}=E_{\mathrm{ZPE}}^{\mathrm{final}}-E_{\mathrm{ZPE}}^{\mathrm{initial}},
\qquad
\Delta E_{\mathrm{ZPE}}^{\ddagger}=E_{\mathrm{ZPE}}^{\mathrm{saddle}}-E_{\mathrm{ZPE}}^{\mathrm{initial}},
$$

with the imaginary saddle mode omitted from the harmonic sum. This omission is a convention for a transition-state partition function, not a claim that the reaction coordinate has zero physical motion.

Add ZPE when light atoms, proton transfer, O-H stretching, isotope effects, or barriers comparable to the vibrational correction matter. It can be a minor correction for heavy-metal structural comparisons, but low-frequency adsorbate modes make the harmonic approximation sensitive to slab size and constraints. For finite-temperature free energies, combine ZPE with stated vibrational, configurational, and solvent approximations; see `free_energy_overview.md` and `blue_moon.md`.

## 7. Interface with NEB and free-energy calculations

### 7.1 NEB endpoints

`neb.md` assumes that the endpoint structures are minima in the same coordinate and electronic state. Relax both endpoints with the same slab, fixed-layer pattern, charge, spin, cutoff, k mesh, and convergence thresholds. Verify all relevant frequencies are real, or explicitly document constrained modes. A non-minimum endpoint can make the band descend immediately and corrupt the reported barrier.

### 7.2 CI-NEB saddle

The highest climbing image is a candidate first-order saddle. After CI-NEB convergence, run a separate frequency calculation on that image with the same constraints. The required signature is exactly one significant imaginary frequency. Zero imaginary frequencies means the image relaxed to a minimum; multiple imaginary frequencies mean a higher-order saddle or an unconverged/misidentified path. The tangent and force projection details are derived in `neb.md`; the present note supplies the Hessian test.

### 7.3 Free-energy interfaces

Thermodynamic integration, umbrella sampling, and Blue Moon calculations require a well-defined coordinate and equilibrated constrained ensembles. Geometry optimization supplies reference minima and local mode information, but it does not replace sampling. Use `aimd.md` for trajectory stationarity and autocorrelation, `blue_moon.md` for constrained mean-force estimates, and `interface_profiles.md` for layer-resolved observables. If a harmonic correction is added to a free-energy profile, state where the harmonic approximation enters and how low-frequency modes were treated.

## 8. Model structure

| Item | Content |
|---|---|
| State space | Nuclear coordinates of the free atoms, with a converged electronic state, fixed cell or stated cell degrees of freedom, charge/spin state, and selective-dynamics constraints. |
| Observable | Optimized geometry, energy, free-atom forces, Hessian eigenvalues/frequencies, zero-point correction, and for saddles the verified reaction mode. |
| Control parameters | `EDIFF`, `EDIFFG`, `IBRION`, ionic step controls, `ENCUT`/k mesh/smearing, fixed-layer pattern, finite-difference step, symmetry setting, and frequency code/normalization. |
| Approximation chain | DFT functional and PAW model; finite electronic convergence; finite basis and k sampling; local ionic optimizer; fixed bottom layers; finite-difference Hessian; harmonic normal modes; optional harmonic ZPE/free-energy correction. |
| Error terms | SCF residual, basis/k-point/smearing error, optimizer residual, constraint bias, finite-difference truncation and noise, symmetry omission, anharmonicity, and finite-slab/vacuum error. |
| Failure criterion | Free forces exceed the stated threshold, results change under tighter settings or more relaxed layers, a claimed minimum has a significant imaginary mode, or a claimed transition state does not have exactly one. |

## 9. Failure modes

| Failure | Symptom | Diagnosis |
|---|---|---|
| Positive `EDIFFG` used as a force test | Relaxation stops with sizeable forces | Check sign and report $F_{\max}$ explicitly |
| SCF noise dominates ionic forces | Force trace jitters or frequencies change on restart | Tighten `EDIFF`; compare forces at identical geometry |
| Too many fixed slab layers | Surface stress, dipole, or adsorption height is biased | Relax additional layers and compare target observables |
| Too few fixed layers | Slab bends/translates or the back surface responds | Inspect layer displacements and enlarge the slab |
| Bad finite-difference step | Frequencies vary strongly with step | Repeat at $\Delta R/2$ and $2\Delta R$ |
| Symmetry hides instability | No imaginary mode under symmetry, distortion after symmetry breaking | Disable symmetry and recompute the Hessian |
| One small imaginary mode overinterpreted | Classification changes with SCF/step tolerance | Test convergence and visualize the mode |
| Multiple imaginary modes | Higher-order saddle or poor optimization | Tighten geometry, restart, and follow each mode |
| ZPE includes imaginary mode | Ill-defined saddle correction | Omit the reaction-coordinate imaginary mode and state convention |
| Endpoint not a minimum | NEB path falls into an endpoint or barrier shifts | Reoptimize and verify endpoint frequencies |
| Inconsistent constraints | Endpoint and saddle have different degrees of freedom | Use identical selective dynamics and mode-count audit |

## 10. Checklist

- [ ] Functional, PAW datasets, charge, spin, cell, slab thickness, vacuum, k mesh, cutoff, smearing, `EDIFF`, and `EDIFFG`
- [ ] `IBRION`, ionic step controls, number of steps, final $F_{\max}$, $F_2$, energy change, and largest displacements
- [ ] Selective-dynamics flags, number of fixed and relaxed layers, and convergence test against a different partition
- [ ] Whether the cell was fixed or variable and which rigid motions were removed
- [ ] Frequency method, force tolerance used for displaced points, finite-difference step, symmetry setting, and number of modes
- [ ] Mode count: $3N_{\mathrm{free}}$, removed translations/rotations where applicable, and any constrained-coordinate omissions
- [ ] Imaginary-mode magnitudes, eigenvectors visualized, and downhill tests from both signs for a saddle
- [ ] ZPE convention, treatment of low-frequency modes, and whether the imaginary saddle mode was omitted
- [ ] For NEB: endpoint minima, identical constraints/settings, CI-NEB convergence, and exactly one saddle imaginary frequency
- [ ] For free energies: ensemble, sampling length, autocorrelation/block uncertainty, and the interface to `blue_moon.md`, `free_energy_overview.md`, `aimd.md`, and `interface_profiles.md`

Verified: $$ pairs balanced, no nested $, all carets have a base.

---

## Relation

- **[surface_slab_model.md](surface_slab_model.md)** —— 优化的是那个 slab。
- **[neb.md](../03_MD_FreeEnergy/neb.md)** —— 优化找到局部极小，NEB 找连接两个极小的鞍点。
- **[dft_model_validation.md](../05_Validation/dft_model_validation.md)** —— 虚频不是"没收敛"，是几何处在
  鞍点；这属于模型判断而非数值收敛。
- **[fft_in_vasp.md](../01_DFT/fft_in_vasp.md)** —— 力的噪声主要来自 Pulay 项，源头是网格不足。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
