# Free-Energy Methods: A Decision Guide

## 0. Read This First

Free energy is not an ordinary trajectory average. Molecular dynamics estimates expectations under a specified distribution, such as $\langle A\rangle_\lambda$, where $A$ is an observable and $\lambda$ indexes a Hamiltonian. A free energy contains a normalization, the partition function $Z_\lambda$, and an energy average alone does not determine that normalization.

**Definition.** For a classical canonical system with configurational potential $U_\lambda(\mathbf R)$,

$$
\boxed{F_\lambda=-k_BT\ln Z_\lambda,\qquad
Z_\lambda=\int_{\mathcal D} e^{-\beta U_\lambda(\mathbf R)}\,d\mathbf R,
\qquad \beta=(k_BT)^{-1}.}
$$

The integration is over the full configurational domain $\mathcal D$. A finite trajectory visits only a finite, correlated subset of that domain; the partition function is not a direct time-average observable. If the trajectory is ergodic and long enough, it can estimate averages and relative basin probabilities, but obtaining a free-energy difference still requires a valid normalization, reweighting identity, or thermodynamic path.

An average such as $\langle U\rangle$ contains no standalone value for $Z$; the connection requires an ensemble identity or an integration path.

The first decision is the target quantity:

1. For a difference between two nearby, equilibrated states, use free-energy perturbation (FEP), BAR, or MBAR.
2. For a reversible path parameter, use thermodynamic integration (TI); slow growth is a finite-time, nonequilibrium variant and needs forward/reverse validation.
3. For a profile along a geometric coordinate, use umbrella sampling plus WHAM/MBAR, metadynamics, or a constrained mean-force method such as Blue Moon. The project's CV-window exchange implementation is documented in [`c_remd.md`](c_remd.md).
4. For rare transitions with several basins, first solve the sampling problem. An estimator cannot repair missing basin transitions or poor overlap.

Three independent classification axes help prevent category errors:

| Axis | One end | Other end | Typical examples |
|---|---|---|---|
| Sampling | Equilibrium windows | Driven nonequilibrium trajectories | TI / umbrella / MBAR; slow growth / Jarzynski |
| Intervention | Biased but unconstrained | Exactly constrained | Umbrella / metadynamics; Blue Moon |
| Path parameter | Geometric coordinate $\xi(\mathbf R)$ | Alchemical parameter $\lambda$ | PMF methods; FEP / TI / BAR |

These axes are not mutually exclusive labels for whole algorithms. TI is an equilibrium identity along a parameter path; slow growth integrates the same derivative during a driven path. Jarzynski applies to a nonequilibrium protocol. Umbrella sampling uses a bias potential and reconstructs a geometric-coordinate PMF. BAR/MBAR are estimators that can combine equilibrium samples from either kind of state.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf R$ | All nuclear coordinates in the sampled configuration |
| $U_\lambda(\mathbf R)$ | Potential energy at state or alchemical parameter $\lambda$ |
| $\lambda$ | Dimensionless path parameter, usually in $[0,1]$ |
| $\xi(\mathbf R)$ | Scalar geometric collective variable (CV) |
| $V_k(\xi)$ | Bias potential in umbrella window $k$ |
| $T$, $k_B$, $\beta$ | Temperature, Boltzmann constant, and $(k_BT)^{-1}$ |
| $Z_\lambda$, $F_\lambda$ | Configurational partition function and Helmholtz free energy |
| $W$ | Work performed by a driven protocol, with the convention positive work is done on the system |
| $p_k(\mathbf R)$ | Normalized equilibrium probability density in state/window $k$ |
| $P(\xi)$, $F(\xi)$ | Probability density and PMF along $\xi$; $F(\xi)=-k_BT\ln P(\xi)+C$ |
| $N_k$, $H_k$ | Number of samples and histogram/counts from state $k$ |
| $A$ | Generic observable whose equilibrium expectation is sampled |
| $U_A$, $U_B$ | Endpoint potentials for states $A$ and $B$ |
| $H_\lambda$ | Full protocol Hamiltonian when nonequilibrium work is discussed |
| $\kappa_k$, $\xi_k$ | Harmonic umbrella strength and center in window $k$ |
| $u_k$, $f_k$ | Reduced potential and dimensionless MBAR free energy for state $k$ |
| $P_F(W)$, $P_R(W)$ | Forward and reverse work probability densities |
| $C$ | Arbitrary additive constant in a PMF |

Unless stated otherwise, free-energy differences use $\Delta F=F_B-F_A$ and the same temperature. Kinetic partition factors cancel in configurational free-energy differences when masses and constraints are unchanged. They must be included when those assumptions fail or absolute free energies are required.

## 2. Model structure

| Item | Content |
|---|---|
| State space | Configurations $\mathbf R\in\mathcal D$, optionally augmented by a discrete window/state label or protocol time; equilibrium methods sample a Boltzmann density, driven methods sample path ensembles. |
| Observable | $\Delta F$, a PMF $F(\xi)$, or a mean generalized force; computed from energy differences, parameter derivatives, biased histograms, or nonequilibrium work. |
| Control parameters | Temperature, endpoints, $\lambda$ schedule, CV and bins, bias strength/window centers, trajectory length, estimator and overlap thresholds. |
| Approximation chain | Use a finite potential/cell model (omits model and finite-size physics); restrict attention to a chosen path or CV (misses alternatives if it is inadequate); finite sampling leaves tails/unvisited states unresolved; finite windows/bins discard between-point curvature and within-bin detail. Truncate tails only after showing their estimated weight is negligible. |
| Error terms | Hamiltonian/model error; quadrature or binning error; finite-sample and autocorrelation error; overlap/exponential-tail error; incomplete equilibration or hidden-variable error. No universal magnitude applies; each must be measured for the system. |
| Failure criterion | Missing overlap, inconsistent forward/reverse estimates, hysteresis between windows, unresolved basin populations, or PMFs that change materially with bin/window spacing indicate a broken sampling or discretization assumption. |

## 3. What each method estimates

### 3.1 FEP (Zwanzig identity)

**Identity; exact for the two stated equilibrium ensembles.** If samples $\mathbf R$ are drawn from state $A$ at the same $T$,

$$
\Delta F_{A\to B}=-\beta^{-1}\ln\left\langle
e^{-\beta[U_B(\mathbf R)-U_A(\mathbf R)]}\right\rangle_A.
$$

It needs the same coordinates/domain at both states and adequate support of $B$ in the sampled $A$ ensemble. Its cost can be low for a small perturbation. Its dominant error is rare-event weighting: a few frames can carry nearly all exponential weight. One-way FEP is commonly misused for a large charge change, cavity creation, or water/metal adsorption transformation with little overlap.

### 3.2 BAR and MBAR

BAR combines forward and reverse equilibrium samples for two states. Under equilibrium sampling, correct reduced potentials, and adequate bidirectional overlap, its likelihood equation yields a statistically efficient estimate of $\Delta F$. MBAR generalizes the same idea to multiple states. It needs energies of each sampled configuration evaluated in every target state, not only its source state. Cost grows with states times configurations; uncertainty and overlap diagnostics are essential. These estimators do not create overlap or correct non-equilibrium samples.

**MBAR estimator.** For equilibrium samples, correctly evaluated reduced potentials, and adequate overlap, use $u_k(\mathbf R)=\beta U_k(\mathbf R)$ at common $T$ and solve for dimensionless free energies $f_k=-\ln Z_k$ up to an additive constant:

$$
\hat f_i=-\ln\sum_n\frac{e^{-u_i(\mathbf R_n)}}{
\sum_k N_k e^{\hat f_k-u_k(\mathbf R_n)}}.
$$

For multiple temperatures with one potential, use $u_k=\beta_k U$ for configurational reweighting; absolute phase-space free energies additionally require kinetic terms and consistent constraints.

### 3.3 Thermodynamic integration (TI)

**Identity.** For a differentiable Hamiltonian $U_\lambda$ and an equilibrium canonical ensemble at every $\lambda$,

$$
\frac{dF}{d\lambda}=\left\langle\frac{\partial U_\lambda}{\partial\lambda}\right\rangle_\lambda,
\qquad
\Delta F=\int_0^1\left\langle\frac{\partial U_\lambda}{\partial\lambda}\right\rangle_\lambda d\lambda.
$$

The derivation and conditions are given in `slow_growth.md`. TI needs equilibrated windows and numerical quadrature. Errors arise from statistical noise, unsampled transitions, and quadrature between windows. A frequent misuse is treating an unequilibrated parameter ramp as an equilibrium TI average.

### 3.4 Slow growth and Jarzynski

Slow growth drives $\lambda(t)$ and accumulates work along a trajectory. Finite-speed work is not generally $\Delta F$. **Jarzynski equality (theorem):** for initial canonical equilibrium at $A$, a specified protocol, and microscopically reversible Hamiltonian or suitable stochastic dynamics,

$$
\Delta F=-\beta^{-1}\ln\langle e^{-\beta W}\rangle_F.
$$

The equality is exact in the infinite ensemble, but finite samples are often dominated by exponentially rare low-work paths. Crooks' relation and bidirectional BAR usually exploit forward and reverse data more stably. See `slow_growth.md`.

### 3.5 Umbrella sampling and WHAM

Umbrella sampling adds a known bias, often $V_k(\xi)=\tfrac12\kappa_k[\xi-\xi_k]^2$, so each equilibrium window samples a chosen region. WHAM combines overlapping histograms and removes the bias. Its cost is many simulations and analysis; its leading errors are poor neighboring-window overlap, correlated data, and insufficient orthogonal relaxation. A common misuse is reading a biased histogram as the unbiased PMF or assuming that many windows guarantee overlap.

**Discrete WHAM estimator (binning approximation).** For overlapping equilibrium windows and bins $b$ with representative coordinate $\xi_b$, a standard form is

$$
\hat P_b=\frac{\sum_k H_{kb}}{\sum_k N_k\exp(\hat f_k-\beta V_k(\xi_b))},\qquad
e^{-\hat f_k}=\sum_b\hat P_b e^{-\beta V_k(\xi_b)}.
$$

Histogram normalization and bin-width factors must be used consistently. For unequal bins, divide counts by bin width. Additive constants in $F_b=-k_BT\ln P_b+C$ are arbitrary.

### 3.6 Metadynamics

Metadynamics deposits a history-dependent bias in selected CVs to discourage revisiting explored regions. It can cross barriers along those CVs and reconstruct a free-energy surface under the method's convergence assumptions (for well-tempered metadynamics, with the asymptotic bias/free-energy relation and a converged bias). It needs physically adequate CVs, hill-height/width/time-step choices, and convergence checks across independent runs. The principal failure is a hidden slow coordinate: the bias fills the chosen CV while orthogonal degrees of freedom remain unequilibrated. A filled-looking bias is not proof of convergence.

### 3.7 Blue Moon constrained mean force

Blue Moon fixes a geometric coordinate and estimates its derivative from constrained dynamics with a metric correction. It can be economical for a smooth, well-defined one-dimensional coordinate. It needs a constraint implementation, a correctly defined generalized-force estimator, and adequate sampling at each fixed value. Constraint-force averages without the correction are often mislabeled as $dF/d\xi$. Details, assumptions, and the correction are in `blue_moon.md`.

## 4. Decision table

| Problem features | Recommended starting method | Why / condition that changes the choice |
|---|---|---|
| Small molecule, two similar states, equilibrium samples available | BAR; FEP only as a diagnostic for close states | Bidirectional overlap is testable; use staged intermediates if overlap is poor. |
| Alchemical change is large but can be staged | MBAR over a ladder, or TI over equilibrated $\lambda$ windows | Add states where overlap/derivative curvature is poor. |
| Need a PMF along a distance or coordination coordinate | Umbrella + WHAM/MBAR | Explicitly samples overlapping coordinate windows and returns a profile. |
| Smooth 1D coordinate, reliable exact constraints, force precision matters | Blue Moon | Use the metric-corrected force and validate against a restrained/umbrella profile. |
| Several barriers along known low-dimensional CVs; adaptive exploration useful | Well-tempered metadynamics | Only if the chosen CVs capture the slow modes. |
| A reversible alchemical path is already sampled at windows | TI or MBAR | Compare integration and overlap-based estimates where feasible. |
| Only a driven forward protocol is affordable | Jarzynski as a theorem, but test work convergence; preferably add reverse trajectories | A small forward ensemble is rarely adequate when dissipation is large. |
| Forward/reverse protocols are affordable and show overlap | Crooks/BAR | Bidirectional work distributions expose hysteresis and reduce one-sided tail dependence. |
| Water/metal adsorption or desorption, slow solvent reorganization | Umbrella/tempered sampling with multiple coordinates, or staged path plus enhanced sampling | Do not assume a single short ramp or one distance coordinate equilibrates water orientation and surface states. |
| Unknown reaction coordinate, multiple basins and high barriers | First map states and slow modes; combine replica exchange, metadynamics, or multidimensional umbrellas | A free-energy estimator cannot compensate for an unrecognized state variable. |

### Small molecule versus interface

For an isolated small molecule, the reference state and alchemical endpoint are often definable, and rotational/translational factors can be handled explicitly. At a metal/water interface, a "bound" reference can depend on surface site, coverage, lateral cell size, water structure, and the chosen dividing surface. A desorbed molecule may not return during accessible dynamics; water reorientation and diffusion can be slower than the coordinate being biased. Define the thermodynamic states and standard-state corrections before selecting an estimator.

## 5. Interface-specific checks

1. State the reference: bulk solution, vacuum, a specified adsorption site, or a finite-distance restrained state. Define its standard-state and finite-size corrections.
2. Check whether lateral diffusion, water orientation, proton transfer, surface reconstruction, or charge localization is a slow hidden variable.
3. For adsorption/desorption, use both directions when possible. A forward-only trajectory that never detaches does not establish reversibility.
4. Test cell size, slab thickness, water depth, electrostatic boundary conditions, and charge compensation. These affect the thermodynamic state, not just statistical noise.
5. Report the coordinate definition and Jacobian/standard-state convention. A radial PMF and a one-dimensional Cartesian PMF differ by a geometric measure term.

## 6. Failure modes

| Failure | What goes wrong | Diagnostic |
|---|---|---|
| Poor state overlap | Exponential estimators extrapolate from absent configurations | BAR/MBAR overlap matrix, effective sample size, forward/reverse disagreement |
| Hidden slow variable | Conditional samples are not equilibrium at the reported coordinate | Hysteresis, replica-dependent profiles, changing orthogonal distributions |
| Wrong reference state | Numerical answer is precise for an ill-defined process | Write a thermodynamic cycle and inspect each endpoint |
| Biased histogram treated as PMF | Umbrella bias is left in the result | Reweight with WHAM/MBAR and test reconstruction of each window |
| Inadequate CV | Metadynamics or umbrella samples the wrong projection | Compare independent CVs; check transition paths and orthogonal observables |
| Integration/grid error | Sparse $\lambda$ or $\xi$ points miss curvature | Refine where derivatives change rapidly; compare quadrature orders |
| Correlated frames counted as independent | Uncertainty is too small | Estimate integrated autocorrelation or use block/bootstrap analysis |

## 7. Checklist

- [ ] Target quantity, sign convention, temperature, and thermodynamic endpoints stated
- [ ] Reference state and standard-state/finite-size corrections defined
- [ ] Method classification recorded: equilibrium or driven; constrained or biased; geometric or alchemical
- [ ] Hamiltonian, CV, bias/constraint, windows or $\lambda$ schedule, and estimator recorded
- [ ] Overlap, equilibration, autocorrelation, and hidden-coordinate checks reported
- [ ] Uncertainty includes sampling and integration/reweighting contributions
- [ ] Forward/reverse, independent-run, or alternative-method comparison made where feasible

---

## Relation

- 这是**决策入口**。先读这篇判断该用哪种方法，再进对应的专题。
- **[sampling_algorithms.md](sampling_algorithms.md)** —— MD/MC、umbrella、metadynamics/WTMetaD、OPES、REMD、TPS 的总地图。
- **[kinetic_monte_carlo.md](kinetic_monte_carlo.md)** —— 当问题是长时间动力学或速率，而不是平衡自由能时，转向 kMC。
- **[slow_growth.md](slow_growth.md)** / **[reaction_coordinate_umbrella_wham.md](reaction_coordinate_umbrella_wham.md)** /
  **[blue_moon.md](blue_moon.md)** / **[remd_and_free_energy.md](remd_and_free_energy.md)** —— 四条具体路径。
- **[remd.md](remd.md)** —— 副本交换在自由能问题里的位置。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
