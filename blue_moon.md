# Blue-Moon Ensemble and Constrained Mean Forces

## 0. Read This First

Suppose a free-energy profile is needed along a scalar coordinate $\xi(\mathbf R)$. One option is to hold $\xi$ fixed, run constrained dynamics, and estimate the generalized force. The raw constraint-force average is generally **not** the derivative of the coordinate PMF because the constrained dynamics and the conditional ensemble at fixed $\xi$ use different measures on the constraint surface.

**Definition.** Let $M$ be the diagonal nuclear mass matrix and

$$
Z(\mathbf R)=\nabla_{\mathbf R}\xi^T M^{-1}\nabla_{\mathbf R}\xi.
$$

Under the assumptions below, with the stated convention for the instantaneous generalized-force estimator $f_\xi$,

$$
\boxed{\frac{dF}{d\xi}
=\frac{\left\langle Z^{-1/2}f_\xi\right\rangle_{c,\xi}}
{\left\langle Z^{-1/2}\right\rangle_{c,\xi}}.}
$$

The subscript $c,\xi$ means an equilibrium constrained ensemble at $\xi=\text{constant}$. The factor $Z^{-1/2}$ is a geometric/mass-metric correction. It is not an optional smoothing factor. A Lagrange multiplier can be used to construct $f_\xi$, but its conversion depends on the constraint equation, sign convention, and whether acceleration/curvature terms are included.

Use this method when the coordinate is smooth, an exact constraint is available, and each fixed-$\xi$ ensemble equilibrates. If exact constraints are cumbersome or the metric/force convention is uncertain, use a harmonic umbrella and reconstruct the PMF with WHAM/MBAR as an independent route.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf R=(\mathbf R_1,\ldots,\mathbf R_N)$ | Nuclear coordinates, dimension $3N$ before constraints |
| $M=\operatorname{diag}(m_1 I_3,\ldots,m_N I_3)$ | Nuclear mass matrix |
| $U(\mathbf R)$ | Potential energy at fixed temperature $T$ |
| $\xi(\mathbf R)$ | Scalar reaction coordinate or collective variable |
| $x$ | A fixed value of $\xi$; the PMF argument |
| $Z=\nabla\xi^T M^{-1}\nabla\xi$ | Scalar mass-metric factor for one constraint |
| $f_\xi$ | Instantaneous generalized-force estimator, with convention stated in Section 3 |
| $\lambda_c$ | Lagrange multiplier in a chosen constraint-force convention |
| $F(x)$ | PMF, $-k_BT\ln P(x)+C$, for the coordinate density $P(x)$ |
| $\langle\cdot\rangle_{c,x}$ | Average in the constrained ensemble at $\xi=x$ |
| $\beta=(k_BT)^{-1}$ | Inverse temperature |
| $P(x)$ | Coordinate probability density with respect to $dx$ |
| $\mathbf y=M^{1/2}\mathbf R$ | Mass-scaled coordinate vector |
| $dS$ | Induced surface element on $\xi=x$ in mass-scaled coordinates |
| $\mathbf a=\nabla_{\mathbf y}\xi/Z$ | Vector field used in the mean-force divergence identity |
| $\nabla\nabla\xi$ | Hessian of the constraint coordinate, entering the acceleration condition |
| $\kappa$, $V_\kappa(\xi)$ | Harmonic umbrella stiffness and its bias potential |
| $U_{\rm Fix}$, $U_{\rm pen}$ | Effective Fixman potential and harmonic penalty potential |

The coordinate measure matters. Here $P(x)$ is a density with respect to $dx$, not a probability for an arbitrarily sized bin. If $\xi$ is a distance, radial and Cartesian PMFs differ by the radial Jacobian unless that factor is included explicitly.

## 2. Model structure

| Item | Content |
|---|---|
| State space | Nuclear phase space restricted by the holonomic condition $\xi(\mathbf R)=x$ and its velocity condition $\nabla\xi^T M^{-1}\mathbf p=0$; there are $3N-1$ unconstrained configurational degrees of freedom for one regular constraint. |
| Observable | PMF derivative $dF/dx$, estimated by a corrected average of a generalized-force observable. Integrating it gives $F(x_2)-F(x_1)$. |
| Control parameters | Coordinate definition, masses, constraint value, thermostat/integrator, sampling duration, force sign convention, and any metric/Fixman correction. |
| Approximation chain | Fixing $\xi=x$ removes normal-coordinate fluctuations; the coarea weight restores the target coordinate measure. Finite trajectories leave force/metric tails unresolved; a finite coordinate grid discards between-point curvature. The stated formula assumes the declared constrained measure and no omitted metric term. |
| Error terms | Incomplete equilibration and autocorrelation; force-estimator convention error; constraint/timestep error; finite sampling of $Z$ and $f_\xi$; coordinate quadrature error. Magnitudes are system-dependent and must be tested. |
| Failure criterion | Corrected derivatives change with timestep/constraint tolerance, show forward/reverse hysteresis, or disagree with an overlapping umbrella profile beyond uncertainty. |

## 3. Constrained dynamics and the generalized force

### 3.1 Lagrange multiplier equation

For a holonomic constraint $g(\mathbf R)=\xi(\mathbf R)-x=0$, constrained Newtonian dynamics can be written

$$
M\ddot{\mathbf R}=-\nabla U+\lambda_c\nabla\xi.
$$

This equation defines the sign of $\lambda_c$ in this note. Different software can use the opposite sign or absorb factors of $Z$. Twice differentiating $\xi(\mathbf R(t))=x$ gives the acceleration condition

$$
\nabla\xi^T\ddot{\mathbf R}
+\dot{\mathbf R}^T(\nabla\nabla\xi)\dot{\mathbf R}=0.
$$

Substituting the equation of motion gives

$$
\lambda_c Z
=\nabla\xi^T M^{-1}\nabla U
-\dot{\mathbf R}^T(\nabla\nabla\xi)\dot{\mathbf R}.
$$

Thus the multiplier contains both a potential-force projection and a curvature/acceleration term. A reported multiplier is not automatically equal to $f_\xi$ or to $dF/d\xi$. One must know how the integrator defines it and which estimator is being averaged.

### 3.2 Coordinate mean-force estimator

For a regular coordinate, a useful instantaneous coordinate mean-force estimator in Cartesian coordinates is

$$
f_\xi(\mathbf R)
=\frac{\nabla\xi^T M^{-1}\nabla U}{Z}
-\beta^{-1}\nabla_{\mathbf R}\cdot\left(\frac{M^{-1}\nabla\xi}{Z}\right).
$$

This definition fixes the sign: a positive value corresponds to increasing $F$ with increasing $\xi$. The first term is the potential gradient projected in the mass-metric direction normal to the surface. The second is a geometric/entropic term; it vanishes only in special coordinate geometries. In practice an equivalent estimator may be built from $\lambda_c$, but the conversion must be derived for the implementation rather than assumed.

## 4. Why the Blue-Moon weight appears

Introduce mass-scaled coordinates $\mathbf y=M^{1/2}\mathbf R$. Then $Z=|\nabla_{\mathbf y}\xi|^2$. The coarea identity states that for a regular scalar coordinate,

$$
\int d\mathbf y\,\delta(\xi(\mathbf y)-x)A(\mathbf y)
=\int_{\xi=x}\frac{A(\mathbf y)}{|\nabla_{\mathbf y}\xi|}\,dS
=\int_{\xi=x}A(\mathbf y)Z^{-1/2}dS.
$$

This is a geometric identity. It says the coordinate-conditional canonical distribution is weighted by $Z^{-1/2}$ relative to the induced surface measure $dS$:

$$
\langle A\rangle_{\xi=x}
=\frac{\int_{\xi=x}A e^{-\beta U}Z^{-1/2}dS}
{\int_{\xi=x}e^{-\beta U}Z^{-1/2}dS}.
$$

Under the constrained-surface sampling convention $\langle A\rangle_{c,x}=\int A e^{-\beta U}dS/\int e^{-\beta U}dS$, substitute $A=f_\xi$ and reweight numerator and denominator:

$$
\langle f_\xi\rangle_{\xi=x}
=\frac{\langle Z^{-1/2}f_\xi\rangle_{c,x}}
{\langle Z^{-1/2}\rangle_{c,x}}.
$$

To verify the conditional mean-force identity, work in mass-scaled coordinates $\mathbf y$, set $\mathbf a=\nabla_{\mathbf y}\xi/Z$, and write $P(x)\propto\int\delta(\xi-x)e^{-\beta U}d\mathbf y$. The integral of a total divergence vanishes when boundary terms vanish:

$$
0=\int\nabla_{\mathbf y}\cdot\left[\delta(\xi-x)e^{-\beta U}\mathbf a\right]d\mathbf y
=\int e^{-\beta U}\left[\delta'(\xi-x)+\delta(\xi-x)\nabla\cdot\mathbf a-\beta\delta(\xi-x)\mathbf a\cdot\nabla U\right]d\mathbf y.
$$

Since $dP/dx\propto-\int\delta'(\xi-x)e^{-\beta U}d\mathbf y$, rearrangement gives

$$
-\beta^{-1}\frac{d\ln P}{dx}
=\left\langle\mathbf a\cdot\nabla U-\beta^{-1}\nabla\cdot\mathbf a\right\rangle_{\xi=x}
=\langle f_\xi\rangle_{\xi=x}.
$$

Combining this result with the coarea reweighting yields the Blue-Moon correction in Section 0. The proof assumes a smooth regular coordinate ($Z>0$), canonical equilibrium, constant masses, vanishing boundary terms, and a constrained sampler whose measure is the stated induced surface measure. Other constrained integrators can induce a different measure; derive the corresponding reweighting factor before applying the formula.

### 4.1 Fixman-potential interpretation

The factor $Z^{-1/2}$ can be incorporated as an effective potential on the constraint surface:

$$
U_{\rm Fix}(\mathbf R)=\frac{1}{2\beta}\ln Z(\mathbf R),
\qquad e^{-\beta U_{\rm Fix}}=Z^{-1/2}.
$$

This sign follows directly from the weighting convention above: configurations with larger $Z$ receive smaller weight in the target coordinate-conditional ensemble. The term "Fixman potential" is used with differing measure conventions in the literature and in codes; compare the actual sampled measure and equation before transferring a sign from another source.

## 5. Blue Moon and umbrella sampling

Umbrella sampling adds a finite bias $V_\kappa(\xi)$ and samples an unconstrained ensemble proportional to $e^{-\beta[U+V_\kappa(\xi)]}$. WHAM/MBAR reweights these windows to recover the unbiased coordinate distribution. Blue Moon instead imposes $\xi=x$ exactly and estimates a derivative with a metric correction. The project's constrained replica-exchange/TI workflow is documented in [`c_remd.md`](c_remd.md).

**Limiting relation.** As a harmonic umbrella stiffness $\kappa\to\infty$, its coordinate distribution becomes concentrated near $x$. Under smoothness, equilibrium, and a consistent treatment of the coordinate measure, the local restrained ensemble approaches a fixed-coordinate conditional ensemble. This does not make finite-$\kappa$ umbrella data identical to constrained dynamics: the finite-width bias must be removed, and the constrained measure still requires its correct metric weighting.

The methods provide useful cross-checks. Agreement between a Blue-Moon integral and a well-overlapped umbrella/WHAM profile tests force conventions and coordinate-measure treatment. Disagreement can also reflect incomplete sampling in either method.

## 6. Constraint implementation and VASP notes

Exact constraints are commonly enforced by SHAKE/RATTLE-style position and velocity corrections or by a Lagrange-multiplier force in the equations of motion. A penalty method instead adds

$$
U_{\rm pen}(\mathbf R)=\frac{\kappa}{2}[\xi(\mathbf R)-x]^2.
$$

A finite $\kappa$ is an umbrella restraint, not an exact holonomic constraint. Its width is approximately $\sqrt{k_BT/\kappa}$ only when the restraint dominates the local coordinate curvature and the restrained distribution is near Gaussian; that estimate is an approximation, not a universal relation. Reweight the bias for a PMF.

For VASP, internal-coordinate constraints are specified through the `ICONST` workflow in versions that support the required MD constraint mode. The exact algorithm, accepted coordinate syntax, available output of constraint forces, and relation of the reported multiplier to $f_\xi$ are version-dependent and **待核** against the installed VASP version/manual. Verify the trajectory and output rather than inferring a Blue-Moon estimator from a fixed coordinate alone. If an external workflow applies only a harmonic penalty, analyze it as umbrella sampling and do not label it exact Blue Moon.

## 7. Interface coordinates: distance and coordination

### 7.1 Distance

For a molecule-metal distance $r=|\mathbf R_a-\mathbf R_b|$, the radial coordinate has a geometric measure. In three dimensions, the unconstrained radial probability contains a factor proportional to $r^2$ in a bulk-like isotropic reference; the corresponding radial PMF includes $-2k_BT\ln r$. An interfacial slab is anisotropic, so do not apply a bulk radial correction blindly. State whether the desired quantity is a one-dimensional Cartesian separation profile, radial PMF, or adsorption free energy with lateral and standard-state factors.

The distance gradient is undefined at $r=0$ and has a nontrivial mass metric. Near a metal surface, a single atom-pair distance may also fail to distinguish adsorption sites, molecular orientation, or coordination rearrangements. Use a robust collective coordinate and inspect the orthogonal degrees of freedom.

### 7.2 Coordination number

A smooth coordination number often has the form

$$
\xi(\mathbf R)=\sum_{ij}s(r_{ij}),
$$

where $s(r)$ is a smooth switching function. Its gradients involve every pair and its curvature enters the constraint-force estimator. Check that $s(r)$ and its derivatives are smooth over the sampled range and that $Z$ stays away from zero. A coordination coordinate can merge distinct bonding motifs into the same scalar value; supplement it with orientation, adsorption-site, or solvent coordinates when these control transitions.

## 8. Failure modes

| Failure | Why it matters | Diagnostic |
|---|---|---|
| Raw multiplier averaged as $dF/d\xi$ | Sign, $Z$, and curvature terms may be missing | Derive the code convention and compare with a finite-width umbrella profile |
| Wrong constrained measure | The Blue-Moon weight is wrong for the sampler | Check integrator documentation and a simple analytic test coordinate |
| Constraint operator differs from coordinate derivative | Projection and $Z$ no longer match the enforced manifold | Finite-difference the constraint coordinate and force response |
| Constraint force too large | Stiff projection creates poor energy conservation and unstable steps | Reduce timestep; inspect constraint residual and kinetic-energy spikes |
| No equilibration at fixed $\xi$ | Average force depends on starting structure | Run both directions and independent starts; inspect water and surface observables |
| Noisy metric weights | $Z^{-1/2}$ fluctuations dominate the corrected mean | Report weight distribution/effective sample size; reparameterize coordinate if needed |
| Singular or nonregular coordinate | $Z\to0$ or coordinate gradient changes discontinuously | Monitor $Z$ and avoid singular configurations |
| One coordinate hides multiple states | Projected PMF averages non-equilibrated basins | Add CVs or use umbrella/replica exchange over orthogonal variables |
| Distance Jacobian omitted | Reported profile corresponds to a different measure | State coordinate measure and standard-state transformation explicitly |

## 9. Checklist

- [ ] $\xi(\mathbf R)$, units, sign, and target PMF measure defined
- [ ] Mass matrix and $Z=\nabla\xi^TM^{-1}\nabla\xi$ evaluated consistently
- [ ] Constraint algorithm, software/version, multiplier convention, and timestep recorded
- [ ] $f_\xi$ includes the required metric/curvature terms or its conversion from $\lambda_c$ is derived
- [ ] $Z^{-1/2}$ correction applied with the sampler's correct constrained measure
- [ ] $Z$, constraint residual, constraint force, and effective sample size monitored
- [ ] Independent starts and forward/reverse scans agree within uncertainty
- [ ] Interface hidden coordinates and distance/coordination measure terms checked
- [ ] Cross-validation against umbrella/WHAM performed where feasible

---

## Relation

- **[c_remd.md](c_remd.md)** —— C-REMD 的力修正依赖本篇的 metric 项。
- **[slow_growth.md](slow_growth.md)** —— 从约束力积分得自由能。
- **[free_energy_overview.md](free_energy_overview.md)** —— 定位。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
