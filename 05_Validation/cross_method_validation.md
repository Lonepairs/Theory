# Cross-Method Validation and Conclusion-Level Uncertainty

## 0. Read This First

This is the closing note for a water/metal-interface calculation. A converged trajectory, a smooth PMF, or a plausible work function is not yet a validated conclusion. The question is whether the claim survives the independent approximations that generated it.

Let $X$ be the reported quantity, such as an adsorption energy, a barrier, or a PZC. The useful decomposition is

$$
\boxed{\hat X-X=\underbrace{b_{\mathrm{num}}+b_{\mathrm{size}}+b_{\mathrm{model}}+b_{\mathrm{impl}}}_{\text{systematic or shared biases}}+\underbrace{\varepsilon_{\mathrm{stat}}}_{\text{finite-sampling error}},\qquad u_{\mathrm{claim}}^2=\mathbf c^T\mathbf\Sigma\mathbf c.}
$$

Here the first line is a bookkeeping model, not a theorem that the five errors are physically separable. The second expression is the exact variance identity for a linear combination when the covariance matrix $\mathbf\Sigma$ is known; adding independent standard errors in quadrature is an approximation obtained by setting off-diagonal covariances to zero.

The five sources are numerical settings, finite size, statistics, physical model, and implementation. They do not have one universal size. A $0.01\ \mathrm{eV}$ SCF change can be decisive for a $0.02\ \mathrm{eV}$ trend and irrelevant for a $1\ \mathrm{eV}$ barrier. A script bug has no meaningful Gaussian error bar; it invalidates the result until the calculation is reproduced independently.

Use the method-specific diagnostics in `vasp_scf_paw.md`, `plane_wave_expansion_vasp.md`, `surface_slab_model.md`, `aimd.md`, `reaction_coordinate_umbrella_wham.md`, `charged_interface_thermodynamics.md`, `neb.md`, `blue_moon.md`, and `slow_growth.md`. This note tells you when their remaining errors are small enough for a conclusion.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $X$ | Exact target quantity for a declared physical model and thermodynamic state |
| $\hat X$ | Reported estimate from a finite calculation |
| $b_r$ | Bias from error source $r$ |
| $\varepsilon_{\mathrm{stat}}$ | Random finite-sampling error for the stated estimator |
| $u_r$ | Standard uncertainty assigned to source $r$ |
| $\mathbf\Sigma$ | Covariance matrix of uncertainty components |
| $\mathbf c$ | Coefficient vector for a derived quantity or difference |
| $\Delta=X_A-X_B$ | Difference between two methods, states, or conditions |
| $N_k$ | Number of k points or quadrature points, as appropriate |
| $E_{\mathrm{cut}}$ | Plane-wave cutoff energy |
| $L_z,A$ | Slab repeat length normal to the interface and in-plane area |
| $\tau_{\mathrm{int}}$ | Integrated autocorrelation time of an observable |
| $N_{\mathrm{eff}}$ | Effective number of independent samples |
| $u_{\mathrm{tot}}$ | Combined standard uncertainty under a declared covariance model |
| $z_\alpha$ | Normal-approximation multiplier for coverage probability $\alpha$ |

Every uncertainty must be attached to a quantity, a method, a state, and a confidence convention. A value called an error bar without those four labels cannot be compared across files.

## 2. What a conclusion actually claims

Write the claim before testing it. Examples are: water lowers the work function by $0.35\ \mathrm{eV}$ at fixed coverage; the adsorption barrier is $0.60\ \mathrm{eV}$; the PZC shifts positive by $0.2\ \mathrm{V}$; or method A predicts a lower barrier than method B.

For each claim, define the observable, reference state, ensemble, and comparison. A DFT adsorption energy is not the same object as an AIMD free energy. A barrier from `neb.md` is a minimum-energy-path estimate, whereas an umbrella PMF includes entropic and solvent coordinates. A work function uses $E_{\mathrm{vac}}-E_{\mathrm F}$ as explained in `interface_electrostatics_work_function.md`; a Bader charge is a partition-derived population from `bader_charge.md`.

The conclusion is valid only if every approximation that can change the sign or the stated resolution has been tested. If one untested approximation is larger than the claimed effect, the correct conclusion is that the effect is unresolved.

## 3. The five error sources

### 3.1 Numerical error

Numerical error comes from finite basis, k-point quadrature, FFT grid, smearing, SCF tolerance, optimizer tolerance, and time-step discretization. The relevant estimate is a paired refinement:

$$
u_{\mathrm{num}}\approx\frac{|X(\text{tight})-X(\text{baseline})|}{s},
$$

where $s=1$ is a conservative bound and $s=\sqrt2$ is a standard-deviation interpretation only when the two estimates are independent noisy measurements. For deterministic convergence tests, report the absolute change rather than inventing a probabilistic division.

Typical illustrative scales for well-behaved plane-wave DFT are $1$--$10\ \mathrm{meV/atom}$ for a converged energy difference, $0.01$--$0.05\ \mathrm{eV}$ for a surface or adsorption energy before a tight test, and $0.01$--$0.05\ \mathrm{eV}$ for a well-converged work function. These are ranges for planning, not guarantees. Metal k-point and smearing errors can be larger, especially for a small surface cell.

Use the cutoff and PAW tests in `plane_wave_expansion_vasp.md` and the SCF/mixing tests in `vasp_scf_paw.md`. A small `EDIFF` residual proves only electronic iteration convergence; it does not prove basis, k-point, smearing, cell, or potential-reference convergence.

For AIMD, timestep error can be estimated by repeating a representative segment at $\Delta t$ and $\Delta t/2$ and comparing energy drift and the target observable. The finite-step error is often below a few percent for stable velocity-Verlet settings, but unstable O--H motion can make it order one. `aimd.md` gives the harmonic stability derivation and the observable-specific sampling tests.

### 3.2 Finite-size and boundary error

Finite-size error is the change caused by replacing the intended infinite interface with a finite slab, vacuum, lateral cell, number of water molecules, or number of replicas. Estimate it by a one-parameter series:

$$
u_{\mathrm{size}}\approx\max\left\{|X(L_z+\Delta L_z)-X(L_z)|,\ |X(A+\Delta A)-X(A)|,\ |X(N_{\mathrm{layer}}+\Delta N)-X(N_{\mathrm{layer}})|\right\},
$$

using only changes relevant to the observable. Do not combine vacuum and layer changes in one test because the cause is then ambiguous.

For a neutral, nonpolar slab after convergence, a typical residual surface or adsorption finite-size shift may be $0.01$--$0.10\ \mathrm{eV}$, while a charged or strongly dipolar slab can show $0.1$--$0.5\ \mathrm{eV}$ or larger. Work-function changes can vary by $0.05$--$0.3\ \mathrm{eV}$ with vacuum, lateral ordering, or dipole treatment when the model is not converged. These values are diagnostic ranges, not universal constants.

`surface_slab_model.md` defines layer, vacuum, lateral-cell, symmetry, and frozen-layer tests. `interface_electrostatics_work_function.md` requires a flat vacuum plateau. For charged systems, `charged_interface_thermodynamics.md` explains why a uniform background and a dipole correction are not a physical counter-electrode and why Makov--Payne-type formulas can fail for slabs.

### 3.3 Statistical error

Statistical error is uncertainty from a finite set of correlated configurations, windows, replicas, or work trajectories. For a stationary observable $A$ with production duration $T_{\mathrm{prod}}$,

$$
\operatorname{Var}(\bar A)\simeq\frac{2\tau_{\mathrm{int}}}{T_{\mathrm{prod}}}\operatorname{Var}(A),qquad N_{\mathrm{eff}}\simeq\frac{T_{\mathrm{prod}}}{2\tau_{\mathrm{int}}}.
$$

This is an asymptotic approximation. Estimate uncertainty from block means, independent replicas, bootstrap of correlated blocks, or a method-specific covariance estimate. Saving more frames at intervals shorter than $\tau_{\mathrm{int}}$ does not increase $N_{\mathrm{eff}}$ proportionally.

Illustrative short-trajectory scales are $0.02$--$0.10\ \mathrm{eV}$ for a mean interfacial energy and $0.05$--$0.30\ \mathrm{eV}$ for a barrier or adsorption free energy when rare events are poorly sampled. A work-function mean from many equilibrated snapshots can have a smaller statistical error, while a PZC or capacitance often has a larger propagated uncertainty because it is a derivative or root of a noisy charge--potential curve.

For umbrella sampling, include window inefficiencies and overlap in the uncertainty. `reaction_coordinate_umbrella_wham.md` requires block/bootstrap or replica tests and warns that a numerically converged WHAM/MBAR iteration is not a sampling proof. For Blue Moon, include metric-weight fluctuations and constrained-force autocorrelation from `blue_moon.md`. For slow growth, compare forward and reverse work distributions as required by `slow_growth.md`.

### 3.4 Physical-model error

Model error is the difference between the chosen Hamiltonian and the physical system: exchange-correlation functional, PAW dataset, dispersion, spin state, nuclear quantum treatment, MLIP training domain, solvent model, surface termination, and thermodynamic boundary conditions.

Estimate it by an independent model that changes the relevant physics while holding geometry and state definitions fixed. Typical planning ranges are $0.1$--$0.4\ \mathrm{eV}$ for adsorption-energy differences across plausible DFT functionals, $0.1$--$0.5\ \mathrm{eV}$ for barriers when the saddle chemistry changes, and $0.05$--$0.3\ \mathrm{eV}$ for work-function shifts across functionals or surface models. A validated MLIP may have a force RMSE below $0.05\ \mathrm{eV}\,\text{Å}$ and an energy error of a few $10\ \mathrm{meV}$ on its test domain, yet still fail at an unrepresented saddle or charged configuration.

Use `dft_model_validation.md`, `mlip_family.md`, and `mlip_validation_active_learning.md` to define the model domain and active-learning checks. `geometry_optimization_vibrations.md` tests stationary points; `neb.md` tests path continuity and saddle character. Model spread is a systematic uncertainty, not a random error that vanishes by averaging more frames.

### 3.5 Implementation error

Implementation error includes wrong atom ordering, sign conventions, units, reference states, bin origins, force constants, charge counts, parser bugs, and scripts that silently omit images or frames. It is not assigned a typical numerical magnitude because a bug can create any result.

Use independent recomputation: a second parser, a hand calculation for a few frames, a known analytic case, or a different code path. Check conservation identities such as total electron count, charge neutrality, WHAM normalization, endpoint energy differences, and the equality of a finite difference to a force component. If an implementation error is found, invalidate every downstream observable that used the affected output and rerun the dependency chain.

## 4. Combining uncertainties

### 4.1 The covariance identity

Let a derived quantity be $Y=\sum_r c_rX_r$. Define the covariance matrix $\Sigma_{rs}=\operatorname{Cov}(X_r,X_s)$. Then

$$
\operatorname{Var}(Y)=\sum_r\sum_s c_rc_s\Sigma_{rs}=\mathbf c^T\mathbf\Sigma\mathbf c.
$$

If the components are independent, $\Sigma_{rs}=0$ for $r\neq s$, and the standard uncertainty is

$$
u_Y=\sqrt{\sum_r c_r^2u_r^2}.
$$

This quadrature rule is an approximation for independent random components. Numerical and finite-size errors from the same series are often correlated. Two functionals may share PAW data or geometry errors. Two methods using the same trajectory share statistical and implementation errors. Treating these components as independent can make the reported error bar too small.

### 4.2 Biases are not noise

For bounded systematic components, a conservative worst-case bound is

$$
u_{\mathrm{sys,bound}}=\sum_r|b_r|.
$$

If signs are known and cancellation is physically justified, a model-specific combination may be narrower, but it must be stated. Repeating the same biased calculation does not reduce $b_r$. A correlated model error can move two methods in the same direction, making their agreement less informative than their apparent precision.

### 4.3 Difference of two results

For $\Delta=X_A-X_B$,

$$
u_\Delta^2=u_A^2+u_B^2-2\operatorname{Cov}(X_A,X_B).
$$

If the calculations share snapshots, geometries, pseudopotentials, or scripts, the covariance is usually nonzero. Paired comparisons can benefit from positive covariance, but calling them independent overestimates $u_\Delta$; ignoring a negative covariance underestimates it.

## 5. When is a difference real?

Choose a decision rule before looking at the final numbers. Under an approximately normal random-error model, call a difference resolved at coverage $\alpha$ when

$$
|\Delta|>z_\alpha u_\Delta,
$$

with $z_{0.95}\approx1.96$ for a two-sided 95% interval. For non-Gaussian PMF, rare-event, or model-disagreement errors, use bootstrap or a declared conservative bound instead of this normal rule.

Example: suppose two adsorption energies differ by $\Delta=0.12\ \mathrm{eV}$. Numerical, size, statistical, and model uncertainties are estimated as $0.02$, $0.04$, $0.03$, and $0.08\ \mathrm{eV}$, with negligible covariance only as a stated approximation. Then

$$
u_\Delta\approx\sqrt{0.02^2+0.04^2+0.03^2+0.08^2}=0.094\ \mathrm{eV},
$$

and $1.96u_\Delta\approx0.18\ \mathrm{eV}$. The $0.12\ \mathrm{eV}$ difference is therefore unresolved at that criterion. The correct conclusion is not that the methods agree exactly, but that the present workflow cannot resolve their difference.

For a PZC shift, use volts and propagate the charge--potential fit covariance. For a barrier, include path discretization and saddle verification from `neb.md`, or CV/hidden-variable and overlap uncertainty from `reaction_coordinate_umbrella_wham.md`. For a work function, include vacuum plateau, Fermi-level, k-point/smearing, slab, and reference uncertainties; a Bader charge cannot replace any of these.

## 6. Reproducibility and robustness checks

### 6.1 Same input, same result

Run the identical input twice with controlled random seeds and parallel settings. Deterministic DFT energies should agree within printed precision or a declared parallel-reduction tolerance. Stochastic thermostats and random initial velocities should reproduce distributions, not frame-by-frame trajectories. A mismatch requires checking restart files, pseudopotential paths, executable versions, random seeds, and parser ordering.

### 6.2 Parameter perturbations

Change one control at a time: `ENCUT`, k mesh, smearing, SCF tolerance, slab layers, vacuum, lateral cell, timestep, trajectory length, window spacing, or force constant. A robust conclusion preserves its sign and scale within the declared uncertainty. If a small parameter change flips the sign, the result is not robust even if each individual run is internally converged.

### 6.3 Cross-method validation matrix

Construct a matrix in which rows are observables and columns are independent methods. Independence means the dominant failure mechanisms differ, not merely that the files have different names.

| Observable | Method A | Method B | Method C | Comparison |
|---|---|---|---|---|
| Adsorption energy | DFT functional 1, relaxed slab | Independent functional or dispersion model | Validated MLIP on DFT snapshots | Mean spread, shared geometry and reference audit |
| Barrier | CI-NEB from `neb.md` | Umbrella/WHAM PMF from `reaction_coordinate_umbrella_wham.md` | Blue Moon from `blue_moon.md` | Compare path versus free-energy meaning, not only numbers |
| Free-energy change | Equilibrium TI | Bidirectional slow growth | Umbrella/MBAR or replica exchange | Check overlap, hysteresis, and hidden modes |
| Work function | `LOCPOT` plateau minus $E_{\mathrm F}$ | Alternative slab size/functional | Experiment or calibrated alignment | Compare vacuum, reference, coverage, and temperature |
| PZC/capacitance | Charge series with explicit solvent | Constant-potential or continuum model | Experimental electrode scale | Compare charge definition, reference, and state branch |
| Structure | AIMD distributions | MLIP long trajectory validated on DFT frames | RDF/orientation analysis | Compare ensemble and correlation uncertainty |

The comparison must preserve the observable definition. A NEB barrier and a solvated PMF barrier answer different questions; their disagreement is diagnostic only after the state and entropy differences are understood.

## 7. Library dependency map and invalidation logic

The core electronic state is checked by `vasp_scf_paw.md` and `plane_wave_expansion_vasp.md`. If either basis, PAW, k-point, smearing, or SCF approximation is uncontrolled, all downstream energies, forces, charges, and potentials are provisional.

The geometry and vibrational stationary-point checks are in `geometry_optimization_vibrations.md`; surface thickness, vacuum, symmetry, coverage, and frozen layers are in `surface_slab_model.md`. If the slab is not converged or the reference bulk is inconsistent, adsorption energies, work functions, and barriers can all change.

The electrostatic chain is `interface_electrostatics_work_function.md`, `charged_interface_thermodynamics.md`, `charge_density_difference.md`, and `bader_charge.md`. A residual vacuum field, missing Fermi reference, unmatched charge-density reference, or partition mismatch invalidates the corresponding electrostatic conclusion.

The dynamical and structural chain is `aimd.md`, `interface_profiles.md`, `rdf_structural_analysis.md`, and `remd.md`. If equilibration, autocorrelation, density profiles, RDFs, or replica exchange are inadequate, ensemble averages and uncertainty estimates are invalid.

The free-energy chain is `free_energy_overview.md`, `blue_moon.md`, `slow_growth.md`, `reaction_coordinate_umbrella_wham.md`, `remd_and_free_energy.md`, `c_remd.md`, and `t_remd.md`. A wrong coordinate measure, hidden slow variable, missing overlap, work hysteresis, or incorrect constraint-force convention invalidates the PMF or free-energy difference even when the optimizer reports convergence.

The reaction-path chain is `neb.md` and `geometry_optimization_vibrations.md`. A discontinuous band, corner cutting, missing climbing-image verification, or saddle with zero or multiple imaginary modes invalidates a mechanistic barrier claim.

The model-transfer chain is `dft_model_validation.md`, `mlip_family.md`, and `mlip_validation_active_learning.md`. An MLIP outside its training domain or a DFT model spread larger than the claimed effect invalidates a transfer or mechanism conclusion.

The conclusion fails at the first broken prerequisite. Later agreement cannot repair an earlier undefined observable: a smooth PMF cannot repair an unphysical CV, and a precise work-function difference cannot repair a missing vacuum reference.

## 8. Reporting template

Use one row per reported quantity and include the state and reference in the quantity name.

| Quantity and state | Method and input | Numerical | Finite size | Statistical | Model | Implementation | Total uncertainty and decision |
|---|---|---:|---:|---:|---:|---:|---|
| Adsorption energy, coverage $\theta$ | DFT/MLIP, slab and reference | $u_{\mathrm{num}}$ | $u_{\mathrm{size}}$ | $u_{\mathrm{stat}}$ | $u_{\mathrm{model}}$ | pass/fail audit | $u_{\mathrm{tot}}$; sign resolved? |
| Barrier, stated path/CV | NEB or PMF | $u_{\mathrm{num}}$ | $u_{\mathrm{size}}$ | $u_{\mathrm{stat}}$ | $u_{\mathrm{model}}$ | force/path audit | $u_{\mathrm{tot}}$; mechanism resolved? |
| Work function, coverage and charge | LOCPOT/$E_{\mathrm F}$ | plateau/k mesh | slab/vacuum | snapshot | XC/reference | parser audit | $u_{\mathrm{tot}}$; shift resolved? |
| PZC or $C_{\mathrm{diff}}$ | charge series and alignment | fit/grid | area/cell | replicas/fit | solvent/electrode model | charge-count audit | covariance-aware interval |

The table must contain observed changes, not only labels. Record the baseline and tightened value, the difference, the method used to estimate uncertainty, and whether components share data. Put the raw convergence log and scripts under version control.

## 9. Model structure

| Item | Content |
|---|---|
| State space | A declared physical state (surface, water, charge, temperature, and ensemble) plus a finite numerical representation, trajectory or path, and analysis estimator. |
| Observable | A named energy, barrier, PMF, work function, charge, PZC, capacitance, or structural statistic with its reference, measure, and units explicitly fixed. |
| Control parameters | Electronic settings, slab/cell dimensions, sampling length and replicas, CV/window/path choices, charge and potential conventions, model family, scripts, and comparison states. |
| Approximation chain | Numerical discretization; finite size; finite sampling; physical Hamiltonian/MLIP; analysis and implementation. Each approximation is tested by a controlled perturbation or independent route. |
| Error terms | $u_{\mathrm{num}}$, $u_{\mathrm{size}}$, $u_{\mathrm{stat}}$, $u_{\mathrm{model}}$, and implementation status, combined with a declared covariance or worst-case rule. |
| Failure criterion | Any untested or correlated error can exceed the claimed effect, an identity or reference check fails, independent methods disagree outside uncertainty, or the first prerequisite in the dependency chain is broken. |

## 10. Failure modes

| Symptom | Likely cause | Diagnosis and repair |
|---|---|---|
| Tiny error bar but large method spread | Model error omitted or correlated methods treated as independent | Add model spread and covariance; report a conclusion interval |
| Sign flips after increasing slab size or k mesh | Numerical/finite-size error exceeds effect | Refine the controlling parameter and downgrade the claim |
| PMF, NEB, and Blue Moon disagree | Different state measure, CV, path, or hidden variable | Compare definitions and run overlap/metric/replica diagnostics |
| Work function changes with vacuum interval | No flat plateau or residual dipole field | Follow `interface_electrostatics_work_function.md` and repeat slab tests |
| PZC changes with charge partition | Electrode charge is not uniquely defined | Report the partition and use a matched potential/alignment convention |
| Repeated input gives different deterministic energy | Version, parser, restart, or implementation error | Reproduce with a second code path and invalidate downstream results |
| More frames reduce storage but not uncertainty | Frames are correlated or hidden modes are trapped | Estimate $\tau_{\mathrm{int}}$, use blocks, replicas, or enhanced sampling |
| Agreement with experiment is used as proof | Errors may cancel or experimental state differs | Match temperature, coverage, termination, pH, and reference; use multiple observables |

## 11. Checklist

- [ ] Write the exact conclusion, observable, units, reference state, and ensemble before final comparison
- [ ] Record numerical refinement for cutoff, k points, grids, smearing, SCF, timestep, and optimizer as relevant
- [ ] Record slab/vacuum/lateral/water/charge finite-size series and the last converged quantity
- [ ] Estimate statistical uncertainty from blocks, autocorrelation, replicas, window overlap, or forward/reverse work
- [ ] Compare at least one independent physical model: functional, MLIP, explicit/continuum solvent, or experiment
- [ ] Verify implementation with an independent parser, conservation identity, analytic test, or hand calculation
- [ ] State which error components are shared and how covariance or worst-case bounds were handled
- [ ] Apply a predeclared conclusion criterion such as $|\Delta|>z_\alpha u_\Delta$ or a non-Gaussian bootstrap interval
- [ ] Fill the reporting table for each energy, barrier, work function, PZC, capacitance, and structural quantity
- [ ] Identify the first broken prerequisite and state which conclusion is invalidated by it
- [ ] Archive inputs, versions, seeds, convergence logs, raw trajectories, analysis scripts, and generated figures

Verified: $$ pairs balanced, no nested $, all carets have a base.

---

## Relation

- **[dft_model_validation.md](dft_model_validation.md)** —— 数值 vs 模型的区分。
- **[bader_charge.md](../02_Interfaces/bader_charge.md)** —— 不同电荷划分给出不同数值，这是定义差异。
- **[mlip_validation_active_learning.md](../04_MLIP/mlip_validation_active_learning.md)** —— MLIP 与 DFT
  一致不等于两者都对。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
