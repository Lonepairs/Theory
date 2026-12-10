# Charged-Interface Thermodynamics

## 0. Read This First

This note is for the researcher who wants to model an electrode at a prescribed charge or potential and then compare adsorption, water structure, or work-function changes. A charged periodic slab is not automatically an electrode at a known electrochemical potential. The electron count, compensating background, electrostatic boundary condition, and energy reference must all be stated.

**Definition.** For a metal slab with surface charge density $\sigma$ and electrode potential $\Phi$, the differential capacitance per area is

$$
C_{\mathrm{diff}}=\frac{d\sigma}{d\Phi}.
$$

The zero-charge potential (PZC) is the potential at which the chosen electrode region has zero excess charge under a declared charge partition and reference. The central reporting distinction is

$$
\boxed{\text{charge control }(N_e,\ \sigma)\neq\text{potential reference }(E_{\mathrm F},\ E_{\mathrm{vac}},\ \Phi_{\mathrm{SHE}}),\qquad W=E_{\mathrm{vac}}-E_{\mathrm F}.}
$$

In VASP, changing `NELECT` changes the number of electrons and normally leaves a uniform compensating background in the periodic cell. `IDIPOL` and `LDIPOL` alter the electrostatic treatment of a dipole; they do not add or remove electrons and do not define a reference electrode. The potential obtained from a charge difference or Bader partition is an electrostatic contribution with a chosen boundary condition, not a work function, because it lacks the Fermi-level reference.

For a water/metal interface, the observable of interest may be an adsorption free energy, a work function, a PZC, or a capacitance. Each requires a different reference and sampling protocol. Check `interface_electrostatics_work_function.md`, `bader_charge.md`, `surface_slab_model.md`, and `vasp_scf_paw.md` before interpreting a charged result. Use `reaction_coordinate_umbrella_wham.md` for charged-state free-energy sampling and `cross_method_validation.md` for the final uncertainty claim.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $N_e$ | Number of explicit electrons in the periodic calculation |
| $N_e^0$ | Electron count of the neutral reference cell |
| $q=e(N_e^0-N_e)$ | Net positive charge of the explicit system; $e>0$ |
| $\rho_{\mathrm{bg}}$ | Uniform compensating background charge density used by a periodic code |
| $A$ | In-plane area of one interface or surface |
| $Q$ | Excess charge assigned to a stated electrode or interfacial region |
| $\sigma=Q/A$ | Surface charge density under that assignment |
| $\Phi$ | Electrostatic electrode potential in volts, with a stated reference |
| $E_{\mathrm F}$ | Fermi energy reported by the converged electronic calculation |
| $E_{\mathrm{vac}}$ | Vacuum energy level from a flat potential plateau |
| $W$ | Work function, $E_{\mathrm{vac}}-E_{\mathrm F}$ |
| $\Phi_{\mathrm{SHE}}$ | Potential on a standard hydrogen electrode scale, after an explicit alignment convention |
| $\mathrm{PZC}$ | Potential at which the assigned electrode excess charge is zero |
| $C_{\mathrm{diff}}$ | Differential capacitance per area, $d\sigma/d\Phi$ |
| $\Delta V(z)$ | Planar-averaged potential difference under a stated reference |
| $L$ | Characteristic periodic length in a finite-size correction |
| $\alpha$ | Madelung constant for a stated periodic lattice and convention |
| $Q_{\mathrm{quad}}$ | Quadrupole moment entering a Makov--Payne-type expansion |
| $\epsilon$ | Dielectric constant used by a finite-size correction, if the assumptions apply |

The sign of $q$, $Q$, and $\sigma$ must be declared. Here $q>0$ means the explicit cell has lost electrons. Electron potential energy and electrostatic voltage have opposite signs: if $\phi$ is voltage, an electron has energy $-e\phi$.

## 2. Electron number and compensating background

### 2.1 What `NELECT` changes

**Definition.** In a fixed nuclear cell, `NELECT` specifies the total number of explicit electrons used to construct the Kohn--Sham density. Relative to a neutral reference with $N_e^0$, the explicit charge is

$$
q=e(N_e^0-N_e).
$$

If $N_e<N_e^0$, the slab is explicitly positively charged. If $N_e>N_e^0$, it is negatively charged. Spin occupations, smearing, and band filling determine how the extra or missing electrons are distributed, so the integer or fractional electron count is not by itself a local surface charge.

### 2.2 Why a periodic code needs a background

Three-dimensional periodic electrostatics cannot solve Poisson's equation for a non-neutral cell without an additional convention. VASP therefore introduces a compensating background charge for a charged periodic cell. The total cell charge used by the periodic Poisson solve is neutral in the code's convention, but the background is not a physical counter-ion or electrolyte.

The background changes the electrostatic energy and potential reference. For a slab, it is spread through the cell and can interact with the slab, vacuum, and dipole correction. Increasing vacuum does not automatically make this interaction vanish in the same way as a localized neutral image interaction. A charged slab calculation is consequently a finite-size model of an electrode plus an implicit compensating environment, not an isolated charged object.

Record whether the compensating background is uniform, where the charge is localized, and which correction or grand-canonical method is used. If an explicit counter-ion or electrolyte is present, the background may still be present unless the total cell is neutral; inspect the actual total electron and ionic charges.

### 2.3 `NELECT` versus `IDIPOL` and `LDIPOL`

`NELECT` controls electron number. `IDIPOL` selects the direction in which VASP evaluates a dipole correction, and `LDIPOL` activates the corresponding correction to the electrostatic potential/energy under the slab convention. These tags act on the treatment of a dipole generated by a specified charge distribution; they do not set $N_e$, $q$, $\sigma$, or an electrode potential.

The distinction can be written as two separate operations:

$$
N_e\ \longrightarrow\ \rho_{\mathrm{explicit}}(\mathbf r),
$$

and, after the density is obtained,

$$
(\rho_{\mathrm{explicit}},\rho_{\mathrm{ions}})\ \longrightarrow\ V_{\mathrm{periodic}}(\mathbf r)+V_{\mathrm{dipole\ correction}}(\mathbf r;\mathrm{IDIPOL},\mathrm{LDIPOL}).
$$

The second line is an electrostatic boundary convention. Enabling a dipole correction cannot neutralize a cell, and setting `NELECT` cannot remove the periodic field created by an asymmetric slab. Use both only when both physical and boundary requirements are present, and verify the potential slope as in `interface_electrostatics_work_function.md`.

## 3. Potential references and alignment

### 3.1 Vacuum and Fermi references

For a metallic slab with a flat vacuum plateau, define

$$
W=E_{\mathrm{vac}}-E_{\mathrm F}.
$$

This is invariant to an arbitrary constant added to the local potential and the eigenvalues in the same calculation. It is not invariant if $E_{\mathrm{vac}}$ and $E_{\mathrm F}$ are taken from different charge states, cells, or potential conventions.

The electrostatic voltage $\Phi$ of an electrode is related to an electron energy only after choosing a reference and sign convention. A useful differential statement is

$$
dE_{\mathrm F}=-e\,d\Phi_{\mathrm{metal}},
$$

when the metal chemical potential is the electrode potential and the nuclear geometry, temperature, and electronic convention are held fixed. The absolute additive constant remains undetermined until a reference such as vacuum, an internal potential, or an experimental electrode scale is supplied.

### 3.2 Internal and electrode references

An internal reference may be a bulk-like metal layer potential, a deep core level, or a solvent redox level, provided it is stable and defined consistently across the series. For a charged slab, the interior potential can shift with the background and field; test that the proposed reference is spatially flat and localized.

To report a SHE-scale potential, define an alignment equation such as

$$
\Phi_{\mathrm{SHE}}=\Phi_{\mathrm{model}}+\Delta_{\mathrm{model}\rightarrow\mathrm{SHE}},
$$

where $\Delta_{\mathrm{model}\rightarrow\mathrm{SHE}}$ is an explicitly documented theoretical or experimental alignment. The value cannot be inferred from `NELECT` alone. The water orientation, surface dipole, pH, and implicit/explicit solvation model all enter the alignment.

### 3.3 Why a Bader-derived potential is not a work function

A Bader analysis gives basin populations

$$
N_A=\int_{\Omega_A}n(\mathbf r)\,d\mathbf r,qquad q_A=Z_A-N_A,
$$

under the convention in `bader_charge.md`. A charge-density difference can be inserted into Poisson's equation to obtain a potential step after boundary conditions are specified. That step can explain an interface dipole, but the work function requires

$$
W=(E_{\mathrm{vac}}-E_{\mathrm{ref}})-(E_{\mathrm F}-E_{\mathrm{ref}}).
$$

The second term is absent from a Bader charge or a dipole integral. Therefore a statement such as "the Bader charge implies a 0.4 eV work-function change" is incomplete unless the Fermi-level shift and the common reference are also calculated. Report Bader redistribution and $W$ as separate observables.

## 4. Surface charge, PZC, and capacitance

### 4.1 Charge assignment

Define an electrode excess charge relative to a matched neutral reference. One possible assignment is

$$
Q_{\mathrm{electrode}}=\int_{\Omega_{\mathrm{electrode}}}[\rho(\mathbf r)-\rho^0(\mathbf r)]\,d\mathbf r,
$$

with a stated spatial region $\Omega_{\mathrm{electrode}}$ or a Bader/layer convention. The total charge is an identity only when the reference cell, nuclei, electron count, and grid are compatible. Different partitions shift charge between electrode, water, and background while preserving the total.

For a series of electron counts, compute $\sigma_i=Q_i/A$ and align each calculation to a common potential convention. The PZC is the root of

$$
\sigma(\Phi_{\mathrm{PZC}})=0.
$$

With discrete data, interpolate only over a locally monotonic region and report the fit form and uncertainty. A linear fit $\sigma=a(\Phi-\Phi_0)$ defines $\Phi_0$ as an estimated PZC, not an exact property of a finite slab.

### 4.2 Differential capacitance

The differential capacitance per area is

$$
C_{\mathrm{diff}}=\frac{d\sigma}{d\Phi}.
$$

For two nearby points, a central finite-difference estimator is

$$
C_{\mathrm{diff}}(\Phi_i)\approx\frac{\sigma_{i+1}-\sigma_{i-1}}{\Phi_{i+1}-\Phi_{i-1}}.
$$

The approximation requires the same cell, surface structure, solvent state, charge partition, and potential alignment at all three points. If the potential is nonmonotonic or the interface reconstructs between points, this derivative does not represent a single branch capacitance.

Thermodynamically, a grand-canonical free energy $\Omega(\Phi)$ obeys, under a fixed reference and sign convention,

$$
\frac{d\Omega}{d\Phi}=-A\sigma,
$$

so that

$$
\frac{d^2\Omega}{d\Phi^2}=-A\,C_{\mathrm{diff}}.
$$

This identity assumes $\Phi$ is the control variable conjugate to charge and that the same thermodynamic state branch is followed. A fixed-$N_e$ DFT series is not automatically a grand-canonical calculation; Legendre transformation and potential alignment are required.

### 4.3 Why PZC and capacitance are difficult

The charge increment per electron is small relative to the total ionic and electronic charge, so finite slab size and charge partition dominate the signal. Explicit water has slow orientation and proton-transfer modes; short AIMD trajectories can assign different solvent dipoles at the same $N_e$. The compensating background introduces an unphysical long-range component, while the surface dipole and vacuum plateau shift together.

PZC also depends on the surface termination, coverage, pH or proton chemical potential, temperature, and the definition of the electrode region. A PZC from a clean symmetric slab cannot be transferred to a one-sided hydrated slab without a thermodynamic path. Use `aimd.md` for trajectory uncertainty and `cross_method_validation.md` for the conclusion-level error budget.

## 5. Charged-slab finite-size corrections

### 5.1 Makov--Payne-type expansion

For a localized charged defect of charge $q$ in a cubic, isotropic dielectric under three-dimensional periodic boundary conditions, the leading image interaction has the asymptotic form

$$
E_{\mathrm{MP}}(L)=\frac{\alpha q^2}{2\epsilon L}-\frac{2\pi qQ_{\mathrm{quad}}}{3\epsilon L^3}+O(L^{-5}).
$$

This is an approximation derived from a multipole expansion: the charge is localized compared with $L$, the dielectric response is represented by a scalar $\epsilon$, and the periodic lattice and boundary convention match $\alpha$. The first term is monopole-image interaction; the second is a quadrupole term under the stated convention.

A charged metal slab violates the main assumptions. The charge is extended along the surface, the dielectric response is anisotropic and metallic, the compensating background is delocalized, and the relevant repeat length is not a single cubic $L$. Applying the formula mechanically can produce a number with no controlled physical meaning. It may be useful as a sensitivity estimate only if a geometry-specific derivation and size series support it.

### 5.2 Lany--Zunger-style alignment correction

Lany--Zunger corrections separate an electrostatic image-charge contribution from a potential-alignment contribution. In schematic form,

$$
E_{\mathrm{corr}}=E_{\mathrm{image}}+q\,\Delta V_{\mathrm{align}},
$$

where $\Delta V_{\mathrm{align}}$ is measured in a bulk-like region relative to a neutral reference. The alignment term repairs the fact that the average potential in a finite charged cell is shifted by periodic images and the background.

The method assumes a localized defect in a host with a well-defined bulk-like reference region and a separable far-field potential. A surface slab may lack both: vacuum is not bulk, the metal screens charge nonlocally, and an asymmetric interface has a real dipole rather than a defect-like far field. A core-level or interior-potential alignment can still be a diagnostic, but it is not a universal correction for a charged electrode. Compare corrected and uncorrected size series and state the residual dependence.

### 5.3 Slab-specific alternatives and limits

For an electrode, a neutral explicit counter-charge, a continuum electrolyte, a constant-potential method, or a grand-canonical electronic approach may represent the intended thermodynamics better than a uniform background. Each introduces its own model parameters and must be validated. A dipole correction can remove a periodic field from a neutral or charged slab under a selected boundary convention, but it cannot replace the physical countercharge or define the electrochemical reference.

## 6. Model structure

| Item | Content |
|---|---|
| State space | Periodic electronic densities and nuclear configurations of a metal/water slab at specified $N_e$, ionic composition, cell, background convention, and solvent state; potential references are additional observables, not state variables by themselves. |
| Observable | $Q$, $\sigma$, $E_{\mathrm F}$, $E_{\mathrm{vac}}$, $W$, PZC, $C_{\mathrm{diff}}$, potential steps, and free-energy differences on a declared charge or potential branch. |
| Control parameters | `NELECT`, spin and smearing, cell area/vacuum, `IDIPOL`/`LDIPOL`, dipole plane, neutralizing-background convention, solvent/water configuration, charge partition, potential reference, and finite-size correction. |
| Approximation chain | Fixed electron number represents charge control; periodic Poisson solve adds a background; dipole correction changes the boundary field; finite slab/vacuum approximates an interface; charge partition defines $Q$; alignment maps code energies to vacuum, internal, or SHE references. Each step discards or replaces an electrochemical degree of freedom. |
| Error terms | Background/image interaction; finite slab and vacuum error; potential-alignment error; charge-partition error; SCF/k-point/smearing error from `vasp_scf_paw.md`; solvent sampling error from `aimd.md`; finite-size-correction model error. |
| Failure criterion | PZC or capacitance changes under charge spacing, cell size, water sampling, or partition; the vacuum potential has a residual slope; a correction relies on invalid localized-defect assumptions; or a charge-derived potential is reported as a work function without $E_{\mathrm F}$ and a common reference. |

## 7. Failure modes

| Symptom | Cause | Diagnosis and repair |
|---|---|---|
| Changing `NELECT` changes the apparent vacuum field strongly | Uniform background and slab dipole interact | Check `IDIPOL`/`LDIPOL`, vacuum series, and a neutral countercharge model |
| PZC depends on Bader versus layer charge | Charge partition changes the electrode boundary | Report the convention and compare only matched series |
| $C_{\mathrm{diff}}$ is noisy or negative unexpectedly | Charge spacing, solvent sampling, or branch switching is inadequate | Refine charge points, run replicas, inspect structure, and fit locally |
| Work function shifts but inferred charge does not | Water/surface dipole or Fermi-level alignment changed | Separate $E_{\mathrm{vac}}$ and $E_{\mathrm F}$ contributions |
| Makov--Payne correction grows with vacuum | Slab is not a localized cubic defect | Do not extrapolate the formula; use slab-specific size tests |
| Lany--Zunger alignment is unstable | No bulk-like reference region or real interface field | Test layer-resolved potentials/core levels and report residual alignment error |
| Charged slab does not converge SCF | Metallic charge sloshing or poor smearing/mixing | Follow `vasp_scf_paw.md`; reduce mixing and tighten k-point/smearing tests |
| Bader-derived potential is called a work function | Missing Fermi-level term and energy reference | Report charge-derived step separately and compute $W=E_{\mathrm{vac}}-E_{\mathrm F}$ |
| Different water snapshots give different PZC | Slow solvent orientation or proton transfer | Use `aimd.md` block/replica analysis and umbrella sampling if needed |

## 8. Checklist

- [ ] Neutral reference electron count $N_e^0$, charged `NELECT`, sign of $q$, spin, and smearing recorded
- [ ] Ionic composition, explicit countercharge if any, and uniform-background convention stated
- [ ] `IDIPOL`, `LDIPOL`, dipole direction/plane, vacuum thickness, and residual vacuum slope recorded
- [ ] $E_{\mathrm F}$ and $E_{\mathrm{vac}}$ extracted from the same calculation when reporting $W$
- [ ] Potential reference stated: vacuum, internal layer/core level, SHE alignment, or another electrode scale
- [ ] Electrode charge region or partition, area $A$, and PZC sign convention defined
- [ ] Charge series includes enough points to fit $\sigma(\Phi)$ and estimate $C_{\mathrm{diff}}$ with uncertainty
- [ ] Water configurations, equilibration, replicas, and block/autocorrelation uncertainty recorded
- [ ] Makov--Payne or Lany--Zunger assumptions checked; if used, correction and residual size dependence reported
- [ ] Bader charge, dipole-derived potential step, and work function kept as separate quantities
- [ ] Cross-checks against `interface_electrostatics_work_function.md`, `bader_charge.md`, `surface_slab_model.md`, and `vasp_scf_paw.md` completed

Verified: $$ pairs balanced, no nested $, all carets have a base.

---

## Relation

- **[interface_electrostatics_work_function.md](interface_electrostatics_work_function.md)** ——
  势参比的来源。
- **[constant_potential_dft.md](constant_potential_dft.md)** —— 从固定电荷走到固定电位的
  grand-canonical DFT、solvated jellium 和 JDFT。
- **[surface_slab_model.md](surface_slab_model.md)** —— 带电平板的背景电荷处理。
- **[dft_model_validation.md](../05_Validation/dft_model_validation.md)** —— 带电体系的模型误差比中性体系大，
  必须先划清数值与物理的界线。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
