# Slow Growth and Thermodynamic Integration

## 0. Read This First

Thermodynamic integration (TI) and slow growth use the same derivative of free energy, but they collect it under different sampling conditions.

**Identity (equilibrium TI).** For a differentiable potential $U_\lambda(\mathbf R)$ and canonical equilibrium at every $\lambda$,

$$
\boxed{\Delta F=\int_0^1\left\langle\frac{\partial U_\lambda}{\partial\lambda}\right\rangle_\lambda d\lambda}
$$

**Definition (protocol work).** In a time-dependent protocol $\lambda(t)$, the work done on the system is

$$
W=\int_0^{\tau}\dot\lambda(t)\,\frac{\partial H(\mathbf z_t;\lambda)}{\partial\lambda}\,dt,
$$

where $\mathbf z_t$ is the phase-space state and $H$ is the protocol Hamiltonian. Slow growth estimates this integral along one or more driven trajectories. It is not an equilibrium TI average at finite speed.

When a finite-rate forward drive dissipates energy, the **mean and typical** forward work exceed $\Delta F$; individual trajectories may fall below it. Thus a one-way work average is generally high-biased. Jarzynski's equality corrects this in the infinite-sample limit, but the exponential average is often controlled by rare low-work trajectories. Forward and reverse work together, analyzed with Crooks/BAR, provide a stronger practical test.

Treat agreement between independent forward and reverse free-energy estimates, together with overlap of their work distributions, as the only reliable practical convergence test for a driven estimate; a small error bar from one direction is not enough. If relevant hidden coordinates cannot relax on the available time scale, use equilibrated umbrella windows with WHAM/MBAR or another enhanced-sampling scheme.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf R$, $\mathbf p$ | Nuclear coordinates and momenta |
| $\mathbf z=(\mathbf R,\mathbf p)$ | Phase-space state |
| $U_\lambda(\mathbf R)$, $H_\lambda(\mathbf z)$ | Potential energy and Hamiltonian at path value $\lambda$ |
| $\lambda\in[0,1]$ | Alchemical or other differentiable control parameter |
| $\tau$, $\dot\lambda$ | Protocol duration and parameter speed |
| $\beta=(k_BT)^{-1}$ | Inverse temperature |
| $F_\lambda$, $Z_\lambda$ | Helmholtz free energy and partition function |
| $X_\lambda=\partial H_\lambda/\partial\lambda$ | Instantaneous generalized force conjugate to $\lambda$; sign is positive derivative |
| $W_F$, $W_R$ | Work for forward $A\to B$ and reverse $B\to A$ protocols |
| $\Delta F=F_B-F_A$ | Forward free-energy difference |
| $\tau_{\rm rel}$ | Relevant relaxation time, including solvent and hidden coordinates |
| $\lambda_0$, $\lambda_1$ | Initial and final values in a linear protocol |
| $\Delta t$, $M$ | MD time step and number of protocol intervals |
| $g(\lambda)=\beta^2\operatorname{Var}_\lambda(X_\lambda)$ | Local thermodynamic metric used as an approximate grid-spacing heuristic |
| $P_F(W)$, $P_R(W)$ | Forward and reverse work probability densities |
| $W_{\rm diss}=W-\Delta F$ | Dissipated work for the forward protocol |

Unless specified, the derivation uses classical canonical configurational free energies at fixed $T$, with unchanged masses and phase-space constraints. Kinetic terms then cancel from $\Delta F$. A changing mass, constraint manifold, or temperature requires including the corresponding partition-function terms.

## 2. Model structure

| Item | Content |
|---|---|
| State space | Configurations $\mathbf R$ in a common domain for every $\lambda$; driven work uses the full trajectory $\mathbf z_t$ and a prescribed protocol. |
| Observable | Equilibrium mean $\langle X_\lambda\rangle_\lambda$ for TI; path work $W$ for slow growth; $\Delta F$ inferred by integration or a nonequilibrium estimator. |
| Control parameters | Endpoint Hamiltonians, coupling function, soft-core parameters, $\lambda$ schedule, window durations, integrator/time step, thermostat, and forward/reverse protocol counts. |
| Approximation chain | A finite Hamiltonian omits model error; finite windows or a finite-rate ramp replace the exact equilibrium derivative by sampled means or nonequilibrium work; finite increments discard higher-order quadrature/work terms; finite trajectory sets may omit rare states or low-work tails. |
| Error terms | Model/endpoint error; incomplete equilibration or dissipative bias; time-discretization error; quadrature error; finite-sample/autocorrelation error; rare-work-tail error. Sizes must be assessed from refinement and bidirectional data. |
| Failure criterion | Forward/reverse estimates disagree beyond uncertainty, work distributions lack overlap, estimates drift with protocol duration/window refinement, or hidden observables retain history. |

## 3. Equilibrium TI: derivation without skipped steps

**Definition.** The configurational partition function and free energy at fixed $T$ are

$$
Z_\lambda=\int_{\mathcal D}e^{-\beta U_\lambda(\mathbf R)}d\mathbf R,
\qquad F_\lambda=-\beta^{-1}\ln Z_\lambda.
$$

Assume (i) the integration domain $\mathcal D$ does not depend on $\lambda$, (ii) $U_\lambda$ is differentiable in $\lambda$, and (iii) differentiation can be interchanged with integration. Then

$$
\frac{dZ_\lambda}{d\lambda}
=\int_{\mathcal D}\frac{d}{d\lambda}e^{-\beta U_\lambda(\mathbf R)}d\mathbf R
=-\beta\int_{\mathcal D}\frac{\partial U_\lambda}{\partial\lambda}e^{-\beta U_\lambda(\mathbf R)}d\mathbf R.
$$

Differentiate $F_\lambda$ and substitute this expression:

$$
\frac{dF_\lambda}{d\lambda}
=-\beta^{-1}\frac{1}{Z_\lambda}\frac{dZ_\lambda}{d\lambda}
=\frac{1}{Z_\lambda}\int_{\mathcal D}\frac{\partial U_\lambda}{\partial\lambda}e^{-\beta U_\lambda(\mathbf R)}d\mathbf R.
$$

The last term is the canonical expectation by definition, so

$$
\frac{dF_\lambda}{d\lambda}=\left\langle\frac{\partial U_\lambda}{\partial\lambda}\right\rangle_\lambda.
$$

Integrating both sides from $0$ to $1$ gives TI. This is an **identity**, not an approximation, under the stated assumptions. In practice, the integral is approximated using finite samples at a finite number of $\lambda$ points.

For a linear potential interpolation $U_\lambda=(1-\lambda)U_A+\lambda U_B$, the integrand is $\langle U_B-U_A\rangle_\lambda$. If the path uses nonlinear soft-core or switching functions, differentiate the actual implemented $U_\lambda$; do not substitute the endpoint difference unless the interpolation is linear.

## 4. Slow growth: what is accumulated

For a protocol with fixed endpoints and continuous $\lambda(t)$, the chain rule gives $dH/dt=(\partial H/\partial\lambda)\dot\lambda$ for the explicit parameter dependence. Hamilton's equations change $H$ through the protocol at the rate above, so the protocol work is

$$
W=\int_0^\tau \frac{\partial H(\mathbf z_t;\lambda)}{\partial\lambda}\dot\lambda(t)dt
=\int_{\lambda(0)}^{\lambda(\tau)}X_\lambda(\mathbf z_t)d\lambda.
$$

For the common linear schedule, $\lambda(t)=\lambda_0+(\lambda_1-\lambda_0)t/\tau$, so $\dot\lambda=(\lambda_1-\lambda_0)/\tau$. With MD step $\Delta t$, the parameter increment is $\Delta\lambda=\dot\lambda\Delta t$. Refining $\Delta t$ tests integration error; increasing $\tau$ reduces driving rate and dissipation. These are distinct convergence tests.

For a thermostat, the system's total energy also exchanges heat with the bath. The work is still the explicit parameter work for Hamiltonian dynamics with a compatible thermostat, but Jarzynski/Crooks applicability depends on the thermostat dynamics preserving the correct canonical equilibrium and microscopic reversibility (or the appropriate stochastic detailed-balance condition).

An implementation usually approximates the integral by increments. A midpoint discretization is

$$
W\approx\sum_{n=0}^{M-1}X_{\lambda_{n+1/2}}(\mathbf z_{n+1/2})(\lambda_{n+1}-\lambda_n).
$$

This is a **numerical approximation** whose error depends on the time step, smoothness of $X_\lambda$, and how the code evaluates the switching work. Accumulate the work from the code's actual discrete Hamiltonian update when available; comparing with a separately integrated derivative is a useful implementation check.

Choose $\Delta t$ from the fastest physical modes and integrator stability, then refine it until accumulated work is unchanged within uncertainty. Choose $\tau$ by comparing independent forward/reverse estimates over slower protocols; there is no universal safe number of steps. For nonuniform schedules, make smaller $\Delta\lambda$ increments where the generalized-force variance, curvature, or state overlap is poor.

In the quasistatic limit, the system remains equilibrated at each $\lambda$, so the ensemble-mean work approaches the TI integral. At finite speed, the trajectory distribution lags behind equilibrium. Define dissipated work $W_{\rm diss}=W-\Delta F$. **Second-law inequality (theorem, under the same conditions as Jarzynski):** $\langle W_{\rm diss}\rangle_F\ge 0$. This is a statement about the mean, not every work realization.

## 5. Jarzynski and Crooks: exact relations, difficult estimates

**Jarzynski equality (theorem).** If the initial states are sampled from canonical equilibrium at $A$, the protocol is specified, and the dynamics obey microscopic reversibility (Hamiltonian or a suitable stochastic dynamics), then

$$
\boxed{e^{-\beta\Delta F}=\left\langle e^{-\beta W}\right\rangle_F.}
$$

The logarithm is taken after averaging the exponential. Jensen's inequality gives

$$
\langle W\rangle_F\ge -\beta^{-1}\ln\langle e^{-\beta W}\rangle_F=\Delta F.
$$

It does not follow that each $W$ exceeds $\Delta F$. Equality holds for a reversible protocol. At finite sample size, high-work trajectories contribute little to $e^{-\beta W}$; rare low-work trajectories can dominate, so an apparently stable running estimate can still be biased high.

**Crooks fluctuation theorem (theorem).** With canonical initial ensembles at both endpoints and paired time-reversed protocols under microscopically reversible dynamics,

$$
\frac{P_F(W)}{P_R(-W)}=e^{\beta(W-\Delta F)}.
$$

At the crossing of the forward distribution and the sign-reversed reverse distribution, $W=\Delta F$. Bidirectional BAR uses samples from both distributions and is generally more statistically efficient than one-sided Jarzynski when the distributions overlap. The theorem does not guarantee useful overlap: strongly dissipative protocols can produce distributions separated by many standard deviations.

## 6. Choosing the $\lambda$ grid and protocol speed

### 6.1 Uniform versus nonuniform spacing

Uniform $\lambda$ is simple and suitable when both the TI integrand and state overlap vary smoothly. It is not a universal optimum. Add points where $\langle X_\lambda\rangle$ has curvature, variance rises, energy distributions separate, or a soft-core interaction changes rapidly.

For nearby equilibrium states, a local overlap metric is

$$
g(\lambda)=\beta^2\operatorname{Var}_\lambda(X_\lambda).
$$

This follows from a second-order expansion of relative entropy between neighboring canonical states; it is a **local approximation** valid for small $\Delta\lambda$ and well-behaved fluctuations. Equal spacing in thermodynamic length $\int\sqrt{g(\lambda)}d\lambda$ is a useful grid heuristic, not a convergence proof. In practice, use pilot windows and overlap diagnostics to refine it.

### 6.2 A rate is not a number of steps alone

Specify both $d\lambda/dt$ and the physical time spent over the path. A path with many integration steps may still be fast relative to solvent rotation, water exchange, surface diffusion, proton transfer, or another slow mode. Estimate relevant relaxation times from autocorrelation functions and transitions, then compare forward/reverse results across slower schedules.

For equilibrium TI, each fixed-$\lambda$ window must be equilibrated and production data must be statistically independent enough for the reported uncertainty. For slow growth, repeat whole protocols from independently equilibrated endpoint configurations; frames within one work trajectory are not independent work samples.

## 7. Convergence tests and practical interpretation

The primary check is bidirectional consistency:

$$
\Delta F_F\simeq -\Delta F_R,
$$

where $\Delta F_F$ is estimated for $A\to B$ and $\Delta F_R$ for $B\to A$ (the sign reversal converts reverse work to the same direction). Agreement should be within uncertainties and persist when the protocol is slowed or the ensemble is enlarged. Inspect work-distribution overlap and the BAR effective sample size; agreement of two noisy point estimates alone is weak evidence.

For equilibrium TI, compare forward and reverse integration, increase window density, and refine quadrature. For linear interpolation, trapezoidal and Simpson estimates can be compared only when their smoothness assumptions are plausible. Endpoint discontinuities or singularities require a path redesign, not merely a denser grid.

Use a thermodynamic cycle where possible: compute a difficult process by two paths with independently estimated legs. Cycle closure is a strong consistency test but shares no guarantee against common model error.

## 8. Failure modes

| Failure | Mechanism | Symptom / response |
|---|---|---|
| One-way finite-rate estimate | Dissipation makes mean forward work exceed $\Delta F$ | Forward average rises with speed; add reverse runs and use BAR/Crooks. |
| Jarzynski tail not sampled | Exponential average is dominated by rare low-work trajectories | Estimate changes with sample count; increase independent protocols or reduce dissipation. |
| Hidden variable is slow | Driven path retains its initial basin or solvent orientation | Direction-dependent structures and persistent hysteresis; add enhanced sampling or change method. |
| Ramp too fast | State lags behind $\lambda(t)$ | Work variance and forward/reverse gap grow; slow the protocol and check autocorrelation. |
| Endpoint overlap absent | States differ too much for a stable path | Add intermediates or redesign soft-core/coupling path. |
| Sparse TI grid | Curved integrand is missed by quadrature | Refine where derivatives/variances change; report grid-refinement shift. |
| Wrong derivative | Code accumulates a different $\partial H/\partial\lambda$ than the implemented energy path | Finite-difference the energy with respect to $\lambda$ at fixed coordinates. |
| Interface water not equilibrated | Bulk-like diffusion and reorientation are slower than path motion | Compare orientational, coordination, and water-exchange distributions in both directions. |
| Endpoint constraint changes omitted | Phase-space measure changes along the path | Include the constraint/kinetic partition contribution or state that a configurational difference is reported. |

## 9. When not to use slow growth

Do not rely on slow growth when $\tau_{\rm rel}$ for a relevant coordinate is much longer than the affordable protocol duration, when the forward and reverse work distributions do not overlap after reasonable slowing, or when the chosen $\lambda$ path changes the interface through a discontinuous state transition. A longer nominal trajectory cannot solve an inaccessible timescale by itself.

Use umbrella sampling along an explicit geometric coordinate when the objective is a PMF and windows can be equilibrated locally. Combine with replica exchange or multiple CVs if water orientation, lateral adsorption site, or protonation is a hidden slow coordinate. Reconstruct with WHAM/MBAR and verify adjacent-window overlap.

## 10. Checklist

- [ ] Endpoint states, $\Delta F$ sign, temperature, and Hamiltonian path documented
- [ ] Formula for $U_\lambda$ and analytic/numerical $\partial H/\partial\lambda$ checked
- [ ] TI windows equilibrated, or slow-growth initial ensembles equilibrated at their endpoints
- [ ] Forward and reverse work distributions, means, uncertainty, and overlap reported
- [ ] Protocol duration varied; work estimate stable with slower driving and more trajectories
- [ ] $\lambda$ grid refined where derivative curvature, variance, or overlap requires it
- [ ] Work is not confused with total energy change or with the finite-rate equilibrium TI integrand
- [ ] Hidden interfacial modes (water orientation/exchange, lateral diffusion, proton transfer) checked
- [ ] If assumptions fail, method changed to equilibrated umbrella/WHAM or another enhanced sampler

---

## Relation

- **[free_energy_overview.md](free_energy_overview.md)** —— 定位。
- **[reaction_coordinate_umbrella_wham.md](reaction_coordinate_umbrella_wham.md)** ——
  平衡方法对照。
- **[blue_moon.md](blue_moon.md)** —— 约束平均力的另一条求法。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
