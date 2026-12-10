# Reaction Coordinates, Umbrella Sampling, and WHAM/MBAR

## 0. Read This First

This note is for the researcher who knows the initial and final interfacial states but does not yet know which slow molecular rearrangement connects them. A reaction coordinate (CV) is a map from the full configuration to a lower-dimensional variable. Umbrella sampling makes that variable visitable; WHAM or MBAR removes the artificial bias and reconstructs its equilibrium probability.

**Definition.** For a scalar CV $\xi(\mathbf R)$, the one-dimensional potential of mean force (PMF) is

$$
F(\xi)=-k_BT\ln P(\xi)+C,
$$

where $P(\xi)$ is the equilibrium probability density with respect to $d\xi$ and $C$ is arbitrary. The central umbrella relation is

$$
\boxed{V_{\mathrm{bias}}^{(j)}(\mathbf R)=\frac12k_j[\xi(\mathbf R)-\xi_j]^2,\qquad P(\xi)\ \text{recovered from overlapping windows, not from one biased histogram}.}
$$

The method is useful only if the CV distinguishes the states, changes smoothly, and allows all important orthogonal variables to equilibrate. A hidden slow variable is the dominant failure: when only one CV is restrained, water orientation, lateral diffusion, proton transfer, adsorption site, or metal reconstruction can remain trapped. The resulting histogram may look converged while representing only one history-dependent branch.

Choose the CV before choosing the window grid. A distance can distinguish adsorption from desorption but miss site exchange; a coordination number can distinguish bonding but merge different orientations. Use `blue_moon.md` when an exact constraint and a mean-force estimator are trustworthy, and use `slow_growth.md` when a driven non-equilibrium path is acceptable. Umbrella sampling is equilibrium at each window, provided each window actually equilibrates. For charged electrodes, the charge state and potential reference must also follow `charged_interface_thermodynamics.md`; conclusion-level uncertainty is assessed in `cross_method_validation.md`.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf R$ | Nuclear configuration, including the metal and water coordinates |
| $\xi(\mathbf R)$ | Scalar collective variable or reaction coordinate |
| $\xi_j$ | Center of umbrella window $j$ |
| $k_j$ | Harmonic force constant for window $j$ |
| $V_j(\mathbf R)$ | Bias potential in window $j$ |
| $U(\mathbf R)$ | Unbiased potential energy from DFT, MLIP, or another model |
| $\beta=(k_BT)^{-1}$ | Inverse temperature |
| $P(\xi)$ | Unbiased probability density with respect to $d\xi$ |
| $F(\xi)$ | PMF, defined up to an additive constant |
| $H_j(\xi)$ | Histogram or normalized density collected in window $j$ |
| $N_j$ | Number of retained samples in window $j$ |
| $g_j$ | Statistical inefficiency of window $j$ |
| $n_j=N_j/g_j$ | Effective sample count used for uncertainty estimates and optional correlated-sample weighting |
| $f_j$ | Dimensionless reduced free-energy offset in WHAM/MBAR |
| $M$ | Number of umbrella windows |
| $\tau_{\mathrm{int}}$ | Integrated autocorrelation time of a stated observable |

The CV is dimensionless only when its units have been scaled explicitly. In a distance CV, $k_j$ has energy per squared distance; in a coordination CV, it has energy units. Distances and radial coordinates also carry Jacobian conventions, as discussed in `blue_moon.md`.

## 2. Selecting a reaction coordinate

### 2.1 State discrimination is necessary

**Criterion.** A useful CV must assign separated, statistically identifiable values to the two states of interest. Let state labels be $A$ and $B$ and let $p_A(\xi)$ and $p_B(\xi)$ be their conditional CV distributions. If the distributions overlap completely, no one-dimensional PMF along $\xi$ can resolve the transition without additional information.

A practical separation score is the distance between the conditional means divided by their pooled width,

$$
d_{AB}=\frac{|\langle\xi\rangle_A-\langle\xi\rangle_B|}{\sqrt{\tfrac12(\sigma_A^2+\sigma_B^2)}}.
$$

This is a diagnostic, not a theorem that a large $d_{AB}$ guarantees a low barrier. A CV can separate endpoints while still assigning the same value to distinct transition mechanisms.

### 2.2 The CV must contain the slow variable

Suppose the true slow coordinates are $(\xi,\eta)$, but sampling restrains only $\xi$. The desired marginal is

$$
P(\xi)=\int P(\xi,\eta)\,d\eta.
$$

If $\eta$ has a relaxation time longer than the window trajectory, the sampled conditional distribution is instead $P_{\mathrm{hist}}(\eta\mid\xi)$, determined by the starting history. The measured histogram is then

$$
P_{\mathrm{meas}}(\xi)\propto\int P(\xi,\eta)\,P_{\mathrm{hist}}(\eta\mid\xi)\,d\eta,
$$

which equals $P(\xi)$ only when $P_{\mathrm{hist}}(\eta\mid\xi)=P(\eta\mid\xi)$ for every window. This is the hidden-slow-variable failure. In water/metal systems, test water orientation, adsorption site, lateral registry, hydrogen-bond connectivity, proton position, and metal-layer relaxation as candidate orthogonal variables.

Run windows from multiple starting states and in both increasing and decreasing $\xi$ directions. If their block means or orthogonal-coordinate distributions disagree, the one-CV PMF is not equilibrated. Add a second bias, use replica exchange, or redefine the CV.

### 2.3 Smoothness and path quality

The CV should be differentiable wherever forces are evaluated. If $\xi$ enters a bias force, then

$$
\mathbf F_{\mathrm{bias}}=-\nabla_{\mathbf R}V_{\mathrm{bias}}=-k_j[\xi(\mathbf R)-\xi_j]\nabla_{\mathbf R}\xi.
$$

Discontinuous switches, nearest-atom labels, and hard coordination cutoffs create force jumps. Use a smooth switching function for coordination,

$$
\xi(\mathbf R)=\sum_{a\in A}\sum_{b\in B}s(r_{ab}),
$$

with continuous first derivatives over the sampled range. The CV must also avoid imposing a fictitious path. A linear combination that changes distance while holding a necessary solvent coordinate fixed can force water through an unphysical route. Compare representative configurations at the same $\xi$ and inspect the orthogonal geometry.

### 2.4 Examples for interfaces

An adsorption distance $z_{\mathrm O-\mathrm{surf}}$ is interpretable for approach and withdrawal, but it can mix atop, bridge, and hollow sites. A coordination CV $\sum s(r_{\mathrm{O-M}})$ captures bond formation but can hide which metal atoms coordinate. A two-dimensional pair such as $(z_{\mathrm O-\mathrm{surf}},\xi_{\mathrm{coord}})$ can separate desorption from bond rearrangement. The appropriate choice follows the mechanism to be tested, not the easiest quantity to plot.

## 3. Harmonic umbrella sampling

### 3.1 Bias and biased distribution

**Definition.** In window $j$, add

$$
V_j(\mathbf R)=\frac12k_j[\xi(\mathbf R)-\xi_j]^2
$$

to the physical potential. The biased equilibrium density is

$$
\pi_j(\mathbf R)=\frac{1}{Z_j}\exp\{-\beta[U(\mathbf R)+V_j(\mathbf R)]\},
$$

where

$$
Z_j=\int d\mathbf R\,\exp\{-\beta[U(\mathbf R)+V_j(\mathbf R)]\}.
$$

The window samples a finite-width region around $\xi_j$; it does not fix $\xi$ exactly. This distinguishes umbrella sampling from the holonomic constraint in `blue_moon.md`.

### 3.2 Window spacing and force constants

Near a locally harmonic PMF minimum, the biased variance is approximately

$$
\sigma_j^2\approx\frac{k_BT}{k_j+F''(\xi_j)}.
$$

This follows by expanding $F(\xi)$ to second order around $\xi_j$: the exponent has curvature $\beta[k_j+F''(\xi_j)]$. The formula is an approximation and fails near barriers, asymmetric wells, or multimodal windows.

Choose adjacent centers so that their sampled distributions overlap by roughly 30--50% in the region used for reconstruction. A direct operational test is that adjacent normalized histograms share a substantial common support and that the overlap matrix is connected across the full CV range. If $k_j$ is too large, windows are narrow and gaps appear; if it is too small, the window samples multiple mechanisms or drifts beyond the intended interval.

Use pilot runs to estimate $\sigma_j$, then choose a spacing $\Delta\xi_j$ of order one standard deviation or smaller. Refine windows where $F''$ changes rapidly, where orthogonal-state populations switch, or where the overlap falls below the target. Force constants need not be identical, but their units and temperature dependence must be recorded.

## 4. What each window must equilibrate

Discard an explicitly justified equilibration segment. The remaining trajectory must be stationary in $\xi$, energy, and the slow orthogonal observables. Estimate $g_j$ from an observable relevant to the PMF, not only from temperature. The effective count $n_j=N_j/g_j$ enters uncertainty estimates and the WHAM/MBAR equations when correlated sampling is corrected.

At fixed $\xi_j$, inspect the distribution of adsorption sites, water orientation, hydrogen-bond count, proton position, and metal coordination. A stationary mean can conceal two unmixed basins. Start at least one window from each neighboring state when possible; hysteresis between starts is evidence that a one-dimensional restraint is insufficient.

For a DFT trajectory, electronic convergence is part of the sampling definition. Use the SCF and PAW checks in `vasp_scf_paw.md` and the trajectory checks in `aimd.md`. A noisy bias force can broaden a window and mimic overlap while corrupting the PMF.

## 5. WHAM reconstruction

### 5.1 Discrete histogram equations

Partition the CV into bins $b$ centered at $\xi_b$. Let $H_j(\xi_b)$ be the count in window $j$. The unbiased probability in bin $b$, denoted $P_b$, is estimated by

$$
P_b=\frac{\sum_{j=1}^{M}H_j(\xi_b)}{\sum_{j=1}^{M}N_j\exp[f_j-\beta V_j(\xi_b)]}.
$$

The dimensionless offsets $f_j$ satisfy

$$
\exp(-f_j)=\sum_bP_b\exp[-\beta V_j(\xi_b)]\Delta\xi_b.
$$

These are self-consistent equations: $P_b$ depends on all $f_j$, while each $f_j$ depends on all $P_b$. The histogram counts and the bias energies at every bin are the required inputs. The unbiased PMF is

$$
F(\xi_b)=-k_BT\ln P_b+C.
$$

The arbitrary constant $C$ is fixed by setting the minimum to zero or by reporting only differences.

### 5.2 Iterative solution

Initialize $f_j^{(0)}=0$. At iteration $m$, compute

$$
P_b^{(m)}=\frac{\sum_jH_j(\xi_b)}{\sum_jN_j\exp[f_j^{(m)}-\beta V_j(\xi_b)]},
$$

then update

$$
f_j^{(m+1)}=-\ln\left[\sum_bP_b^{(m)}e^{-\beta V_j(\xi_b)}\Delta\xi_b\right].
$$

Stop only when the maximum change in all $f_j$ and in $F(\xi_b)$ is below declared tolerances. Damping the update can stabilize a poorly overlapped or noisy set of windows, but damping does not repair missing overlap.

### 5.3 MBAR and relation to WHAM

MBAR uses individual samples rather than pre-binned histograms. For sample $x_n=\xi(\mathbf R_n)$ drawn from window $s(n)$, let $u_j(x_n)=\beta V_j(x_n)$ plus the common physical reduced potential if needed. With $N_j$ actual samples in window $j$, the reduced free-energy estimates satisfy

$$
\hat f_i=-\ln\sum_{n=1}^{N_{\mathrm{tot}}}\frac{\exp[-u_i(x_n)]}{\sum_{j=1}^{M}N_j\exp[\hat f_j-u_j(x_n)]}.
$$

The equation is solved self-consistently, with one arbitrary additive constant. WHAM is the binned count version; MBAR avoids bin-edge choices and generally uses more information, but both require connected overlap and equilibrated samples. Use $n_j$ or an equivalent statistical-inefficiency treatment when estimating uncertainty; do not replace the actual count $N_j$ in the point estimator without stating the correlated-sample approximation. Do not treat MBAR's numerical convergence as proof that the physical sampling converged.

## 6. Overlap diagnostics and PMF uncertainty

Define a pairwise overlap diagnostic from normalized window densities, for example

$$
O_{ij}=\int d\xi\,\min[p_i(\xi),p_j(\xi)].
$$

This lies between zero and one for normalized densities. The exact overlap threshold is system-dependent; the practical requirement is a connected chain from the first to the last window, with no isolated component. Plot the overlap matrix and effective counts, not only the PMF.

Non-overlap has a specific consequence. If no samples connect windows $j$ and $j+1$, their relative free-energy offset is determined by extrapolation or numerical regularization rather than data. WHAM can still return a smooth curve, but the relative PMF level and barrier are unconstrained. A narrow gap can produce an apparently sharp, artificial barrier.

Estimate uncertainty by block bootstrap, independent replicas, or a covariance method that uses $g_j$. Resample whole correlated blocks, not individual frames. Repeat the reconstruction after omitting one window or one replica; a large change identifies leverage and poor overlap. Compare forward and reverse window construction to expose hysteresis.

## 7. Relation to Blue Moon and slow growth

Blue Moon fixes $\xi=x$ exactly and estimates $dF/dx$ with the metric correction derived in `blue_moon.md`. Umbrella sampling uses a finite harmonic restraint and reconstructs $F(x)$ by reweighting. In the limit $k\to\infty$ and with equilibrium, smoothness, and the same coordinate measure, the restrained distribution concentrates near $x$ and approaches the constrained conditional ensemble. The equivalence is asymptotic; a finite umbrella still needs bias removal, and a constrained sampler still needs the proper $Z^{-1/2}$ measure factor.

Slow growth in `slow_growth.md` changes a control parameter at finite rate and estimates work along a non-equilibrium path. Umbrella/WHAM estimates an equilibrium distribution from stationary windows. A slow protocol can approach equilibrium only when the driving time greatly exceeds every relevant relaxation time, including hidden interfacial modes. Agreement between a bidirectional slow-growth estimate and an umbrella PMF is a cross-validation, not an identity at finite protocol speed.

## 8. Interface-specific reference states

Adsorption and desorption can be practically irreversible on an AIMD timescale. A window centered at a nominal distance may therefore contain an adsorbed state in one direction and a solvent-separated state in the other. Define the reference state explicitly: isolated adsorbate, solvated interface, a specified surface coverage, or a standard-state distance. The PMF zero is arbitrary, but an adsorption free energy also needs a declared standard state and basin boundaries.

Check whether the metal slab reconstructs or whether water evaporates into the nominal vacuum region. If either occurs, a one-dimensional distance PMF mixes different state spaces. Use a larger CV set, separate basin indicators, or a restrained reference ensemble. Surface-normal distance and coordination are often useful starting CVs, but neither is automatically complete.

## 9. Model structure

| Item | Content |
|---|---|
| State space | Full nuclear phase space of the periodic water/metal cell, sampled in $M$ biased equilibrium ensembles and projected onto a declared CV $\xi(\mathbf R)$. |
| Observable | Unbiased probability $P(\xi)$, PMF $F(\xi)$, barrier differences, basin populations, and optionally conditional distributions of hidden variables. |
| Control parameters | CV definition and units, window centers $\xi_j$, force constants $k_j$, temperature, trajectory lengths, equilibration cuts, sampling interval, and WHAM/MBAR tolerances. |
| Approximation chain | Finite-dimensional CV; finite harmonic bias; finite window range and spacing; finite trajectory and correlated samples; histogram binning for WHAM or finite sample support for MBAR; assumed equilibration of orthogonal variables. Each step discards information or replaces an infinite limit. |
| Error terms | CV incompleteness and hidden-variable hysteresis; harmonic/local-overlap error; statistical error from $g_j$ and finite windows; discretization/bin error; model and electronic-force error from `vasp_scf_paw.md` or an MLIP; reference-state and standard-state error. |
| Failure criterion | Adjacent windows do not overlap by the stated diagnostic, forward/reverse starts disagree, orthogonal distributions are history-dependent, PMF changes under bin/window omission, or the reference state is not defined. |

## 10. Failure modes

| Symptom | Cause | Diagnosis and repair |
|---|---|---|
| Smooth PMF with an artificial sharp barrier | Gap between neighboring windows | Plot overlap matrix; insert windows or reduce $k_j$ |
| Forward and reverse scans disagree | Hidden slow variable or incomplete equilibration | Use multiple starts, longer windows, replica exchange, or add CVs |
| PMF depends strongly on histogram bins | Sparse data or poor overlap | Use MBAR, refine sampling, and report bin sensitivity |
| Bias force spikes | Non-differentiable CV or too-stiff restraint | Smooth the CV, lower $k_j$, reduce timestep, and recheck forces |
| Adsorption free energy shifts with reference distance | Standard-state or basin definition changes | Declare reference basin, coverage, and standard state |
| WHAM converges numerically but has huge uncertainty | Self-consistency is not a sampling test | Use block/bootstrap uncertainty and inspect effective overlap |
| Distance PMF misses site exchange | CV separates height but not lateral state | Add site/coordination variables or use a two-dimensional PMF |
| Water appears frozen at fixed CV | Orthogonal hydrogen-bond/orientation mode is slow | Monitor those observables and extend or enhance sampling |

## 11. Checklist

- [ ] State definitions, CV units, differentiability, and candidate hidden variables recorded
- [ ] Representative endpoint and transition configurations inspected for path artefacts
- [ ] Window centers, $k_j$, temperature, and expected widths recorded
- [ ] Adjacent windows overlap by approximately 30--50% and the overlap graph is connected
- [ ] Equilibration cut, trajectory length, autocorrelation/inefficiency, and effective counts recorded
- [ ] Forward/reverse starts and independent replicas compared at each difficult window
- [ ] WHAM inputs include histograms, bias energies, bin widths, and $n_j$; MBAR inputs include every sample and reduced bias
- [ ] PMF convergence checked against binning, omitted-window, block/bootstrap, and trajectory-length tests
- [ ] Hidden interfacial coordinates monitored; extra biases or CVs added when history persists
- [ ] Relation to `blue_moon.md`, `slow_growth.md`, `aimd.md`, and `vasp_scf_paw.md` stated in the analysis record

Verified: $$ pairs balanced, no nested $, all carets have a base.

---

## Relation

- **[free_energy_overview.md](free_energy_overview.md)** —— 方法选择的上位视角。
- **[slow_growth.md](slow_growth.md)** —— 另一条从约束求自由能的路径。
- **[neb.md](neb.md)** —— 本质区别：NEB 得 0 K 路径，伞形采样得有限温 PMF。
- **[remd_and_free_energy.md](remd_and_free_energy.md)** —— REMD 得到的样本可以用 WHAM/MBAR
  重加权，和本篇共用估计器。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
