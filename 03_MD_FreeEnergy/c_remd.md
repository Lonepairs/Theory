# Constrained Replica Exchange Molecular Dynamics (C-REMD)

## 0. Read This First

In this project, **C-REMD** means constrained replica exchange along a collective variable (CV). The code also calls the workflow **TI-REMD** because the constrained mean force is collected for thermodynamic integration. The acronym C-REMD is not used consistently across the literature, so this project definition should be stated whenever the method is reported.

C-REMD keeps the physical temperature fixed and creates replicas at different target values of a CV,

$$
\xi(\mathbf R)=x_s, \qquad s=1,\ldots,N_{\rm win}.
$$

Each replica samples a constrained ensemble on one CV surface. Neighboring replicas may exchange configurations so that orthogonal degrees of freedom equilibrate more quickly. The exchange is an equilibration device; the free-energy profile is obtained from the constrained mean force, not from the number of accepted exchanges.

This differs from T-REMD:

| Method | Replica states differ by | Main output |
|---|---|---|
| T-REMD | Temperature $T_s$ | Canonical samples at several temperatures |
| C-REMD | Constrained CV value $x_s$ at a common $T$ | A CV mean-force curve and, after integration, a PMF |

The central distinction is the state measure. A T-REMD swap compares two canonical Boltzmann factors at different $\beta$. A C-REMD swap compares constrained measures on different CV surfaces and must include the coordinate map, kinetic treatment, and any constraint metric/Jacobian. The T-REMD formula cannot be reused by replacing temperature with a CV value.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf R$, $\mathbf P$ | Nuclear coordinates and momenta |
| $U(\mathbf R)$ | Potential energy at the common physical temperature |
| $T$, $\beta=(k_BT)^{-1}$ | Common temperature and inverse temperature |
| $\xi(\mathbf R)$ | Scalar collective variable or reaction coordinate |
| $x_s$ | Target CV value of window/replica $s$ |
| $z_s$ | Full phase-space state in window $s$ |
| $Z(\mathbf R)=\nabla\xi^TM^{-1}\nabla\xi$ | Mass-metric factor for one scalar constraint |
| $f_\xi$ | Generalized mean-force estimator under the stated sign convention |
| $\lambda_c$ | Lagrange multiplier for the constraint equation |
| $A(\xi)$ | PMF, defined up to an additive constant |
| $M_{s\to t}$ | Coordinate/momentum map used to move a state from CV window $s$ to $t$ |
| $J_{s\to t}$ | Absolute Jacobian of that proposal map |

The CV must be defined with units, atom/index conventions, periodic-boundary treatment, and a sign convention. A distance and a coordination number do not have the same coordinate measure, even if both are reported in a plot.

## 2. Model Structure

| Item | Content |
|---|---|
| State space | Phase space restricted to $\xi(\mathbf R)=x_s$ and the compatible velocity constraint in each window |
| Hamiltonian | The same physical $U(\mathbf R)$ and common $T$ in the current project |
| Exchange coordinate | Neighboring CV values, usually $x_s$ and $x_{s+1}$ |
| Within-window observable | Constrained generalized force and its statistical uncertainty |
| Final observable | $dA/d\xi$ and the integrated PMF $A(\xi)$ |
| Main approximations | Finite CV spacing, finite constrained trajectories, imperfect equilibration, numerical constraint error, and a finite-difference/TI quadrature |
| Failure criterion | Mean force depends on the initial structure, adjacent windows do not overlap in orthogonal coordinates, or the integrated profile changes with window spacing and trajectory length |

## 3. Constrained Dynamics

For a holonomic constraint $g(\mathbf R)=\xi(\mathbf R)-x_s=0$, one convenient convention is

$$
M\ddot{\mathbf R}=-\nabla U+\lambda_c\nabla\xi.
$$

The velocity must also remain tangent to the constraint surface:

$$
\nabla\xi^TM^{-1}\mathbf P=0.
$$

The multiplier is not automatically the PMF derivative. Twice differentiating the constraint gives

$$
\lambda_c Z
=\nabla\xi^TM^{-1}\nabla U
-\dot{\mathbf R}^{T}(\nabla\nabla\xi)\dot{\mathbf R}.
$$

It therefore contains a potential-force projection and a coordinate-curvature term. The sign and normalization depend on the implementation. A force printed by a code must be mapped to the estimator used for the PMF before averaging it.

For the coordinate-conditional canonical density, a Blue-Moon form of the mean-force relation is

$$
\frac{dA}{d\xi}
=
\frac{\left\langle Z^{-1/2}f_\xi\right\rangle_{c,\xi}}
{\left\langle Z^{-1/2}\right\rangle_{c,\xi}},
$$

under the stated constrained-measure assumptions. The $Z^{-1/2}$ factor is a metric correction, not a generic smoothing factor. If a code samples a different constrained measure, the reweighting must be re-derived.

A harmonic penalty,

$$
U_{\rm pen}(\mathbf R)=\frac{\kappa}{2}[\xi(\mathbf R)-x_s]^2,
$$

is an umbrella window, not an exact holonomic constraint. It requires bias removal with WHAM/MBAR rather than being labeled Blue Moon by default.

## 4. Exchange Between Constrained Windows

The target density in window $s$ is a constrained distribution, schematically

$$
\pi_s(z)\propto e^{-\beta H(z)}\,\delta[\xi(\mathbf R)-x_s],d\mu_s(z),
$$

where $d\mu_s$ contains the chosen constrained phase-space measure. A state at $x_s$ cannot simply be assigned to $x_t$ if it violates the new constraint. The exchange proposal therefore needs a map $M_{s\to t}$, such as a coordinate adjustment followed by a velocity projection or rescaling.

For a reversible pair proposal, the general Metropolis ratio has the form

$$
r=
\frac{\pi_t(M_{s\to t}z_s)\,\pi_s(M_{t\to s}z_t)}
{\pi_s(z_s)\,\pi_t(z_t)}
\left|J_{s\to t}J_{t\to s}\right|,
\qquad
P_{\rm acc}=\min(1,r).
$$

The exact expression depends on the coordinate map, momentum treatment, constraint metric, and whether the replicas use hard constraints or finite umbrellas. A potential-only expression is valid only after those terms cancel by construction.

For comparison, two harmonic umbrella windows at the same $T$ have the familiar exchange ratio

$$
r_{\rm umb}=\exp\{-\beta[(U_i+V_i(\xi_j))+(U_j+V_j(\xi_i))
-(U_i+V_i(\xi_i))-(U_j+V_j(\xi_j))]\},
$$

provided the coordinates are not otherwise transformed. Hard constrained windows are not automatically equivalent to this formula.

## 5. The Current C-REMD Implementation

The project implementation is [`../MLstatics/REMD/C-REMD/TI-REMD.py`](../MLstatics/REMD/C-REMD/TI-REMD.py), with parameters in [`../MLstatics/REMD/C-REMD/INCAR`](../MLstatics/REMD/C-REMD/INCAR).

### 5.1 Window definition

The current `INCAR` sets:

```text
TEBEG = 300 K
TEEND = 300 K
RECVVALUE = 0.5, 0.6, 0.7, 0.85, 1.0, 1.3, 1.6, 1.9, 2.2
LBLUEOUT = .TRUE.
```

Thus this is not a temperature ladder. It is a nine-window, fixed-temperature CV calculation. `ICONST` is expected to begin with an `R` record followed by two atom indices; the script uses that pair as the distance-like CV.

### 5.2 Initial and subsequent configurations

`init_pre()` creates one directory per target CV. If `REINIT` and `REINCREM` are available, it selects the closest frame from an `XDATCAR` trajectory and shifts the second atom along the current pair vector until the target distance is reached. Otherwise it starts from the root `POSCAR` and applies the same geometric adjustment.

`REMD_pre()` copies the previous replica's `CONTCAR` into the next window and again moves the selected atom pair to the new target CV. The exchange therefore changes a complete configuration plus a deterministic coordinate adjustment; it is not a simple temperature-slot swap.

### 5.3 Force and CV data

`vasp_force()` reads VASP `REPORT` lines containing:

```text
b_m>   constraint-force data
cc>    actual CV data
```

The first 200 entries are discarded. `block_err()` fits the block-error curve with an arctangent and returns an asymptotic standard-error estimate for the force. `TI_log()` records the mean CV, mean force, and estimated error in `TI-FORCE.log`.

The intended thermodynamic-integration relation is

$$
A(x_b)-A(x_a)=\int_{x_a}^{x_b}
\frac{dA}{d\xi}\,d\xi,
$$

with the force convention and Blue-Moon correction stated explicitly. The current script records force points but does not itself perform the final PMF integration.

### 5.4 Current exchange test

`rep_exchange()` compares adjacent CV windows. In the current code it computes

$$
p_{\rm code}=\exp\left[-\beta\,(s_i+s_j)\,|\bar\xi_i-\bar\xi_j|\,\mathrm{eV}\right],
$$

where $s_i$ and $s_j$ are the force block-error estimates. It caps the result at one and swaps the replica IDs when a uniform random number is below this value.

This is a **heuristic exchange score in the present implementation**, not a demonstrated constrained-ensemble Metropolis ratio. It has dimensions that depend on how `b_m>` is reported, and it does not visibly include the potential-energy change, the coordinate-map Jacobian, momentum treatment, or constraint metric. A production claim of detailed balance requires either a derivation for this exact proposal or a replacement with an acceptance rule whose target measure is explicit.

### 5.5 `INCAR` Parameters and Script Mapping

`TI-REMD.py` reads the `INCAR` located beside it. The active C-REMD file is [`../MLstatics/REMD/C-REMD/INCAR`](../MLstatics/REMD/C-REMD/INCAR). Python removes comments after `#`, removes spaces around ordinary values, and stores the result as strings; values are converted to `int` or `float` only where the table below says so.

#### REMD-driver parameters read directly by `TI-REMD.py`

| `INCAR` key | Current value | Script location/use | Effect |
|---|---:|---|---|
| `RECVVALUE` | `0.5,0.6,0.7,0.85,1.0,1.3,1.6,1.9,2.2` | `readcv()` → `init_pre()` and `REMD_pre()` | Nine target CV windows; values are converted to floats. Directory names are the CV multiplied by 100, e.g. `050`, `060`, and `220`. |
| `RENSWINIT` | `1000` | `init_pre()` | Assigned to generated `NSW` for the initial constrained run in every CV window. |
| `RENSWRUN` | `1200` | `REMD_pre()` | Assigned to generated `NSW` for every subsequent production batch. |
| `REQSUB` | `vasp.sh` | `init_pre()` and `REMD_pre()` | File copied into each window and submitted with `qsub`. |
| `REITER` | `5` | main loop | Controls the number of production batches through `while jname / 10 <= REITER`. |
| `RECVINIT` | `3.54557` | `init_pre()` | Starting CV used to reconstruct the CV value of frames in `REINIT`. |
| `REINCREM` | `-0.0012` | `init_pre()` | CV increment assigned to successive frames in the `REINIT` trajectory. |
| `REINIT` | `sg/XDATCAR` | `init_pre()` | Relative path to the initial trajectory read with ASE; the closest frame to each target CV is selected. If reading fails, the script falls back to the root `POSCAR`. |
| `TEBEG` | `300` | `rep_exchange()` | Common temperature used in the current exchange-score expression through `1/(k_B*TEBEG)`. |

`RECVVALUE`, `RENSWINIT`, `RENSWRUN`, `REQSUB`, `REITER`, `RECVINIT`, `REINCREM`, and `REINIT` are Python-driver parameters. They are skipped when the script writes the generated VASP `INCAR` because every key beginning with `RE` is filtered out.

#### VASP keys checked, overwritten, or consumed outside the Python driver

| `INCAR` key | Current value | Relationship to `TI-REMD.py` |
|---|---:|---|
| `IBRION` | `0` | `incar_read()` requires exactly the string `0`; otherwise the driver exits. |
| `TEBEG` | `300` | Read by `rep_exchange()` and also passed to generated VASP jobs unchanged unless the source file is changed. |
| `TEEND` | `300` | Not read directly by Python; passed to VASP. It should match `TEBEG` for this fixed-temperature workflow. |
| `NSW` | `20000` in the source | Not retained: `init_pre()` replaces it with `RENSWINIT`, and `REMD_pre()` replaces it with `RENSWRUN`. |
| `LBLUEOUT` | `.TRUE.` | Not read by Python; VASP uses it to emit Blue-Moon constraint information in `REPORT`, which `vasp_force()` then parses. |
| `POTIM`, `SMASS`, `MDALGO` | `0.5`, `2`, `2` | Not read by Python; passed to VASP and determine the MD timestep and thermostat/integration behavior. |
| `ICONST` | external file | Not an `INCAR` key. `ICONST_READ()` requires its first non-empty line to start with `R` and uses the next two fields as atom indices for the distance-like CV. |
| electronic/output keys | e.g. `ENCUT`, `EDIFF`, `ISMEAR`, `SIGMA`, `LWAVE`, `LCHARG` | Not interpreted by the driver; copied to generated jobs and consumed by VASP. |

The important distinction is that `NSW`, `TEBEG`, and `TEEND` in the source `INCAR` are templates. The generated per-window files receive dynamic values from the driver, while the `RE*` keys remain only in the parent configuration and control Python behavior.

## 6. C-REMD Versus T-REMD

| Question | T-REMD | C-REMD in this project |
|---|---|---|
| What differs between replicas? | $T_s$ | Constraint value $x_s$ |
| Physical temperature | Ladder of temperatures | Common 300 K |
| Configuration state | Canonical at a temperature slot | Restricted to a CV surface |
| Exchange proposal | Usually swap coordinates between slots; momenta need a stated treatment | Copy a configuration and enforce the new CV value |
| Acceptance basis | $\Delta\beta$ times energy difference | Constrained measures, map/Jacobian, and possibly bias energies |
| Main statistic | Per-edge acceptance and replica round trips | Mean force, metric correction, window overlap, and PMF convergence |
| Free-energy output | Requires T-WHAM/MBAR or another estimator | TI of corrected constrained mean forces, or WHAM/MBAR for umbrella windows |
| Current script | `T-REMD/REMD.py` | `C-REMD/TI-REMD.py` |

The two methods can be combined, but the combined target density must be written with both temperature and CV/Hamiltonian labels. Do not pool their samples as though they came from one canonical ensemble.

## 7. Failure Modes

| Failure | Why it matters | Diagnostic |
|---|---|---|
| Calling a heuristic score an acceptance probability | Detailed balance may not hold | Derive the exact proposal ratio or label the method heuristic |
| Moving only one atom to enforce a CV | The map can distort local geometry and change the energy abruptly | Compare pre/post-map energy, bond lengths, forces, and constraint residual |
| Ignoring periodic images | The raw pair vector may not be the minimum-image vector | Test a wrapped and unwrapped pair across the cell boundary |
| Retaining incompatible velocities | A copied velocity can violate the new constraint | Project or regenerate velocities and verify $\dot\xi=0$ |
| Averaging raw `b_m>` as $dA/d\xi$ | Sign, curvature, and metric terms may be missing | Compare with a Blue-Moon derivation and an umbrella/WHAM profile |
| Poor orthogonal equilibration | Neighboring CV windows can exchange labels without sampling the same basin | Compare independent starts, basin populations, and within-window autocorrelation |
| CV spacing too wide | Exchange and TI quadrature both become unreliable | Refine windows where force or structure changes rapidly |
| `block_err()` is under-resolved | A short trajectory cannot support the asymptotic fit | Increase `RENSWRUN`, inspect block-size curves, and report effective sample size |
| Incomplete force logging | The current code logs accepted pairs asymmetrically and does not integrate the curve | Reconstruct all windows explicitly before computing a PMF |
| Directory order used as CV order | Adjacent list entries may not be neighboring CV values | Sort windows numerically before pairing |

## 8. Checklist

- [ ] State explicitly that C-REMD means constrained CV exchange in this project
- [ ] Define $\xi(\mathbf R)$, units, atom indices, sign, and periodic-boundary convention
- [ ] Record common $T$, `ICONST`, constraint algorithm, VASP version, and `LBLUEOUT` behavior
- [ ] Verify target CV values and actual `cc>` values for every window
- [ ] Verify the velocity constraint after every configuration-map operation
- [ ] Derive or validate the exchange ratio for the exact coordinate/momentum map
- [ ] Record attempted and accepted exchanges for every neighboring CV edge
- [ ] Monitor force block-size stability, autocorrelation, and effective sample size
- [ ] Apply the correct Blue-Moon metric/measure correction, or state why it cancels
- [ ] Integrate the mean-force curve with a documented quadrature and propagate uncertainty
- [ ] Compare against an umbrella/WHAM profile or an independent constrained calculation
- [ ] Test CV spacing, trajectory length, timestep, and constraint tolerance

## 9. References

- Sugita and Okamoto, *Replica-exchange molecular dynamics method for protein folding simulation*, Chem. Phys. Lett. 314, 141 (1999), [doi:10.1016/S0009-2614(99)01123-9](https://doi.org/10.1016/S0009-2614(99)01123-9).
- Sprik and Ciccotti, *Free energy from constrained molecular dynamics*, J. Chem. Phys. 109, 7737 (1998), [doi:10.1063/1.477419](https://doi.org/10.1063/1.477419).
- Chodera et al., *Use of the weighted histogram analysis method for the analysis of simulated and parallel tempering simulations*, J. Chem. Theory Comput. 3, 26 (2007), [doi:10.1021/ct0502864](https://doi.org/10.1021/ct0502864).
- Rosta and Hummer, *Thermostat artifacts in replica exchange molecular dynamics simulations*, J. Chem. Theory Comput. 5, 1393 (2009), [doi:10.1021/ct800557h](https://doi.org/10.1021/ct800557h).
- Fajer, Hamelberg, and McCammon, *Replica-Exchange Accelerated Molecular Dynamics (REXAMD) Applied to Thermodynamic Integration*, J. Chem. Theory Comput. 4 (2008), [doi:10.1021/ct800250m](https://doi.org/10.1021/ct800250m).

---

## Relation

- **[remd.md](remd.md)** —— 共同框架。
- **[t_remd.md](t_remd.md)** —— 温度型对照。
- **[blue_moon.md](blue_moon.md)** —— 约束平均力的来源，C-REMD 的力修正依赖它。
- **[slow_growth.md](slow_growth.md)** —— 另一种从约束路径求自由能的方式。

## References

正文中出现的来源：

- [doi:10.1016/S0009-2614(99)01123-9](https://doi.org/10.1016/S0009-2614(99)
- [doi:10.1063/1.477419](https://doi.org/10.1063/1.477419)
- [doi:10.1021/ct0502864](https://doi.org/10.1021/ct0502864)
- [doi:10.1021/ct800557h](https://doi.org/10.1021/ct800557h)
- [doi:10.1021/ct800250m](https://doi.org/10.1021/ct800250m)
