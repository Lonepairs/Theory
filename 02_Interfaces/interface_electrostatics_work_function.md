# Interface Electrostatics and Work Function

## 0. Read This First

This note is for the researcher who wants to explain why water changes a metal work function. Three quantities are often collapsed into one plot or one number: the plane-averaged potential, a potential reconstructed from a charge-density difference, and the work function. They are related, but they have different references and different approximations. If they are not separated, a Bader charge or a potential step can be reported as a work function even though no vacuum level or Fermi level was defined.

Let $V(\mathbf r)$ be a scalar potential on a periodic cell, let $A$ be the in-plane area, let $z$ be the surface-normal coordinate, let $E_{\text{vac}}$ be the vacuum energy level extracted from a plateau, and let $E_{\text{F}}$ be the Fermi energy from the same converged electronic calculation. The work function is defined by

$$
\boxed{W=E_{\text{vac}}-E_{\text{F}}}
$$

The definition requires an actual vacuum reference and a Fermi level. A potential step, a charge integral, or a Bader partition does not supply either one by itself. The slab geometry, vacuum, dipole correction, and SCF settings must therefore be audited with `surface_slab_model.md` and `vasp_scf_paw.md` before interpreting $W$.

The three layers of analysis are:

1. $\bar V(z)$ is a spatial average of the code's local potential.
2. A charge-derived potential is obtained by solving Poisson's equation for a stated charge distribution and boundary condition.
3. $W$ is an energy difference between a vacuum level and the Fermi level.

The first can diagnose a field, the second can explain a dipole, and only the third is the work function. The difference-density conventions in `charge_density_difference.md` and the partition warning in `bader_charge.md` are essential when a charge-derived explanation is attempted.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf r=(x,y,z)$ | Position in the periodic cell; $z$ is normal to the interface |
| $A$ | In-plane cell area |
| $V(\mathbf r)$ | Local scalar potential on the three-dimensional grid, in the code's energy convention |
| $\bar V(z)$ | Plane-averaged potential at coordinate $z$ |
| $\Delta z$ | Width of a one-dimensional $z$ bin |
| $N_z$ | Number of grid planes or bins along $z$ |
| $\phi(\mathbf r)$ | Electrostatic potential in volts for a stated charge convention |
| $\rho(\mathbf r)$ | Charge density in coulombs per volume |
| $e$ | Positive elementary charge |
| $\epsilon_0$ | Vacuum permittivity |
| $p_z$ | Dipole moment normal to the slab, $p_z=\int z\rho(\mathbf r)d\mathbf r$ |
| $E_{\text{vac}}$ | Vacuum energy level read from a sufficiently flat $\bar V(z)$ region |
| $E_{\text{F}}$ | Fermi energy reported by the same calculation and reference convention |
| $W$ | Work function, $E_{\text{vac}}-E_{\text{F}}$ |
| $\Delta V$ | A stated potential-energy step; the sign convention must be declared |
| $\Delta\rho$ | Charge-density difference relative to named reference states |

The symbol $V$ is used for the potential written by the electronic-structure code. When a voltage rather than an electron energy is intended, the symbol $\phi$ is used explicitly. This avoids silently mixing volts and electronvolts.

## 2. Plane averaging and the $z$ grid

**Definition.** For a cell with constant in-plane area $A$, the plane average of a scalar field is

$$
\bar V(z)=\frac{1}{A}\int_A V(x,y,z)\,dx\,dy.
$$

The same definition applies to a charge density or a difference density. In a grid calculation, divide the cell into $N_z$ bins of width $\Delta z$. Let $z_0$ be the binning origin, let $i$ index the $z$ bins, and let $j$ index in-plane grid points; if bin $i$ contains grid values $V_{ij}$ with in-plane quadrature weights $w_j$ normalized so that $\sum_jw_j=1$, the discrete estimator is

$$
\bar V(z_i)\approx\sum_jw_jV_{ij},\qquad z_i=z_0+(i+\tfrac12)\Delta z.
$$

Here $z_0$ is the declared origin of the binning. A simple arithmetic mean is valid only for a uniform in-plane grid and equal cell weights. Use the same coordinate origin and bin edges when comparing total, slab, water, or reference potentials.

The raw plane average contains atomic oscillations near nuclei and is often too corrugated for a vacuum-level readout. Let $g(z)$ be a normalized smoothing window chosen from the bulk periodicity. A macroscopic average convolves $\bar V(z)$ with this window:

$$
\bar V_{\text{macro}}(z)=\int g(z-z')\bar V(z')\,dz',\qquad \int g(z)\,dz=1.
$$

This is a smoothing approximation, not a change to the underlying potential. Record the window width because an overlong window can erase a real interfacial step.

## 3. From $\bar V(z)$ to a vacuum level

The vacuum level is read from a region where the potential is both flat and free of density tails. Choose an interval $I_{\text{vac}}$ away from the slab, and let $|I_{\text{vac}}|$ denote its length. Define

$$
E_{\text{vac}}=\frac{1}{|I_{\text{vac}}|}\int_{I_{\text{vac}}}\bar V(z)\,dz.
$$

The integral is an average; the definition is meaningful only if the slope and curvature over the interval are below declared thresholds. A discrete estimate uses the mean of the bins in $I_{\text{vac}}$ and its standard deviation as a plateau uncertainty.

If the vacuum interval is too short, the symptoms are a drifting plateau value when the interval endpoints move, a large bin-to-bin variance, or different values on the two sides of a slab. A potential that looks visually flat over two or three grid planes is not evidence of a converged vacuum. Increase $t_{\text{vac}}$ according to `surface_slab_model.md`, refine the $z$ grid, and inspect the slope of $\bar V(z)$.

For a symmetric slab, the two vacuum plateaus should agree within numerical noise after any smoothing. For an asymmetric slab, the two plateaus can differ physically because the two surfaces have different dipoles. They must nevertheless be locally flat. A linear ramp across both vacuum regions indicates a residual periodic field, not a meaningful work-function difference.

## 4. Work function and sign convention

**Definition.** With energies measured in one common reference, the work function is

$$
W=E_{\text{vac}}-E_{\text{F}}.
$$

The sign is chosen so that a positive $W$ means an electron at the Fermi level must gain positive energy to reach the vacuum level. In an insulator, replace $E_{\text{F}}$ by a clearly stated chemical potential or band-edge convention; the metal definition uses the Fermi level.

An experimental photoemission or Kelvin-probe value includes temperature, defects, adsorbate coverage, and sometimes a contact potential. A zero-temperature PBE slab is a model value for the specified clean or hydrated structure. PBE often underestimates metal work functions because the exchange-correlation approximation and surface dipole are imperfect; the direction is common but not a license to add a universal correction. Compare like coverage, termination, temperature, and reference.

The code's potential zero is arbitrary. Adding a constant $C$ to both $E_{\text{vac}}$ and $E_{\text{F}}$ leaves $W$ unchanged:

$$
(E_{\text{vac}}+C)-(E_{\text{F}}+C)=E_{\text{vac}}-E_{\text{F}}.
$$

Subtracting a vacuum level from a Fermi energy taken from another calculation with a different cell or charge state does not have this cancellation and is not a work function.

## 5. Potential from charge density: a different object

**Definition.** Given a charge density $\rho(\mathbf r)$ and boundary conditions, the electrostatic potential $\phi(\mathbf r)$ satisfies Poisson's equation

$$
\nabla^{2}\phi(\mathbf r)=-\frac{\rho(\mathbf r)}{\epsilon_0}.
$$

For a planar average $\bar\rho(z)$, the one-dimensional equation is

$$
\frac{d^{2}\bar\phi}{dz^{2}}=-\frac{\bar\rho(z)}{\epsilon_0}.
$$

Two integrations are required. First, integrate once to obtain the field $\mathcal E_z(z)=-d\bar\phi/dz$; second, integrate the field to obtain $\bar\phi(z)$, plus an arbitrary additive constant and a boundary condition. Therefore a charge-density difference determines a potential change only after the cell, neutrality condition, boundary condition, and integration constant are specified.

For an interface dipole, define the dipole moment per cell by

$$
p_z=\int_{\text{cell}}z\rho(\mathbf r)\,d\mathbf r.
$$

For a neutral sheet in an isolated-slab convention, the electrostatic potential step in volts is

$$
\Delta\phi=-\frac{p_z}{\epsilon_0A}.
$$

If $V_e$ denotes electron potential energy, $V_e=-e\phi$, so the corresponding energy step is

$$
\Delta V_e=-e\Delta\phi=\frac{ep_z}{\epsilon_0A}.
$$

The sign depends on the direction chosen for $z$ and on whether the plotted quantity is voltage or electron energy. State both before comparing a charge-derived step with a `LOCPOT` step.

## 6. Dipole layers and asymmetric-slab fields

A localized interface dipole changes the constant potential on one side relative to the other. It does not, by itself, define the Fermi level. A water orientation that changes $p_z$ can therefore change $E_{\text{vac}}$ and $W$ while leaving the metal band filling nearly unchanged.

In a periodically repeated asymmetric slab, the cell has a net dipole. Under ordinary three-dimensional periodic electrostatics, the compensating field extends through the vacuum. In $\bar V(z)$ this appears as a nonzero slope in one or both nominal vacuum regions, often with unequal slopes at the two ends. The computed $W$ then depends on the chosen vacuum interval and $L_z$.

**Diagnostic.** Fit a line to each vacuum interval. If the slopes exceed the tolerance, repeat with the normal dipole correction enabled and with a larger vacuum. Check that the corrected slopes approach zero and that the plateau difference converges. A correction that changes the slope but leaves a large dependence on $L_z$ has not established convergence.

The correction removes an image interaction under the selected boundary convention. It does not repair a non-neutral cell, an incorrectly chosen dipole center, or a water molecule that has evaporated into the vacuum. Inspect charge neutrality, atomic positions, and the density profile as well as the potential.

## 7. Reading `LOCPOT` without changing the question

`LOCPOT` is a three-dimensional grid written in the code's local-potential convention. The file contains cell vectors, grid dimensions, and values on that grid; the numerical unit is normally electronvolts for the potential-energy quantity used by VASP. Confirm the exact output mode (`LVTOT` or `LVHAR`) and VASP version before interpreting which ionic, Hartree, and exchange-correlation terms are included.

The values are not a charge density and should not be read as volts without an explicit conversion from electron energy. A raw number such as `5.2` is a potential-energy value in the file's convention, not an absolute vacuum energy and not a work function.

The safe workflow is:

1. Read the cell and grid dimensions from `LOCPOT`, preserving the code's ordering.
2. Reconstruct $z_i$ from the lattice vector and form $\bar V(z_i)$ with the same bin origin used for every comparison.
3. Plot raw and macroscopic averages; mark slab, density tails, and candidate vacuum intervals.
4. Fit slopes and report plateau means and standard deviations separately for each side.
5. Read $E_{\text{F}}$ from the same calculation output and subtract it from the selected plateau.

The zero of `LOCPOT` is arbitrary. A plateau value is not an absolute electron energy until it is combined with the Fermi level from the same calculation. A raw grid line is not a vacuum level, and a macroscopic average is not automatically a work function.

## 8. What Bader charge and charge differences can and cannot say

A Bader analysis partitions a density into basins, as defined in `bader_charge.md`. A difference density can show where electrons accumulate or deplete, as defined in `charge_density_difference.md`. Neither operation supplies $E_{\text{F}}$ or a vacuum reference.

Suppose a charge difference gives $p_z$ and therefore a charge-derived $\Delta V_e$. That step explains an electrostatic contribution under a chosen reference state. It is not $W$ because

$$
W=(E_{\text{vac}}-E_{\text{ref}})-(E_{\text{F}}-E_{\text{ref}})
$$

requires the Fermi-level term and the same energy reference $E_{\text{ref}}$. A Bader charge is a basin integral, not an energy eigenvalue. Calling it a work function confuses a spatial partition with an energy difference.

## 9. Model structure

| Item | Content |
|---|---|
| State space | A periodic electronic density and local potential on a three-dimensional cell, with a planar coordinate $z$, a selected vacuum region, and a Fermi level for the converged metal state. |
| Observable | $\bar V(z)$, vacuum plateau values, potential steps, dipole moment, and work function $W=E_{\text{vac}}-E_{\text{F}}$; charge-derived potentials are explanatory observables with stated boundary conditions. |
| Control parameters | Vacuum thickness, slab symmetry, dipole correction, $z$-grid and bin origin, macroscopic-average window, `LOCPOT` output mode, Fermi-level extraction, XC/PAW setup, k mesh, and smearing. |
| Approximation chain | Three-dimensional periodic electrostatics; plane averaging; finite $z$ binning; optional macroscopic smoothing; finite vacuum plateau; dipole correction for asymmetry; extraction of $E_{\text{F}}$ from a finite-k finite-smearing metal. Each step discards spatial, boundary, or electronic-resolution information. |
| Error terms | Vacuum-thickness error is estimated by the half-range of $W$ over an $L_z$ series; $z$-binning error by the change when $\Delta z$ is halved; smoothing error by the spread over declared windows; Fermi-level extraction error by the k-point, smearing, and SCF spread in $E_{\text{F}}$; dipole-field error by the residual slope and the interval-to-interval spread in $W$. |
| Failure criterion | No flat vacuum plateau, unequal residual slopes after correction, $W$ changes beyond tolerance under vacuum or grid refinement, the Fermi reference comes from another calculation, or a charge/Bader number is reported as $W$. |

## 10. Failure modes

| Symptom | Cause | Diagnosis and repair |
|---|---|---|
| $W$ changes when the vacuum interval is moved | Plateau is too short or a field remains | Fit slopes, increase vacuum, correct the dipole, and report interval uncertainty |
| Two sides have different slopes | Periodic image field in an asymmetric slab | Enable the normal dipole correction and repeat an $L_z$ series |
| `LOCPOT` values differ by a constant between runs | Arbitrary potential zero | Use $E_{\text{vac}}-E_{\text{F}}$ within each run, not raw values |
| Charge-derived step disagrees with `LOCPOT` | Different charge reference, boundary condition, or sign convention | Match grids and references, solve Poisson's equation with stated boundaries, and compare $\Delta V_e$ rather than $W$ |
| $W$ oscillates with k mesh or smearing | Metallic $E_{\text{F}}$ is under-resolved | Follow the metal convergence tests in `vasp_scf_paw.md` |
| Smoothing changes the apparent step | Window is comparable to the interface width | Report raw and macroscopic averages and vary the window |
| Bader charge is assigned a work-function label | Spatial partition was mistaken for energy | Report Bader and $W$ as separate quantities with separate references |

## 11. Checklist

- [ ] Define $z$ direction, cell area, bin origin, $\Delta z$, and macroscopic-average window
- [ ] Record `LOCPOT` output mode, VASP version, units, grid dimensions, and potential convention
- [ ] Plot raw $\bar V(z)$ and smoothed $\bar V_{\text{macro}}(z)$ with both vacuum intervals marked
- [ ] Fit vacuum slopes and report plateau mean, standard deviation, and interval boundaries
- [ ] Extract $E_{\text{F}}$ from the same converged calculation and report $W=E_{\text{vac}}-E_{\text{F}}$
- [ ] State symmetric/asymmetric slab choice and dipole-correction settings
- [ ] Repeat vacuum and $z$-grid tests; record which error converges last
- [ ] If using charge-derived potentials, state $\rho$, reference states, neutrality, Poisson boundary condition, and sign convention
- [ ] Keep Bader charges and difference-density dipoles separate from the work function
- [ ] Cross-check slab geometry and finite-size choices against `surface_slab_model.md`

Verified: $$ pairs balanced, no nested $, all carets have a base.

---

## Relation

- **[surface_slab_model.md](surface_slab_model.md)** —— 功函数对真空层厚度敏感，先把 slab
  建对。
- **[fft_in_vasp.md](../01_DFT/fft_in_vasp.md)** —— `LOCPOT` 写在 FFT 网格上。
- **[charged_interface_thermodynamics.md](charged_interface_thermodynamics.md)** —— 带电体系
  的势对齐是本篇方法直接推广。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
