# Constant-Potential DFT for Electrochemical Interfaces

## 0. Read This First

An electrode in an electrochemical cell is not a closed system. It exchanges
electrons with an external circuit, and the experimental control variable is the
**electrode potential**, not the electron count. Constant-potential DFT makes
this open-system character explicit:

$$
\boxed{\;
\Omega(\mu_e)=E[N_e]-\mu_e N_e,\qquad
\left.\frac{\partial \Omega}{\partial N_e}\right|_{\mu_e}=0
\;\Longleftrightarrow\;
\frac{\partial E}{\partial N_e}=\mu_e
\;}
$$

At fixed $\mu_e$, the electron number $N_e$ is optimized, just as atomic
positions are optimized at fixed external pressure. The electronic chemical
potential is tied to the electrode potential,

$$
\mu_e=-e\Phi+\text{reference},
$$

up to the sign and reference convention of the code.

The distinction from a conventional charged-slab calculation is important:

- **constant charge:** fix $N_e$, compute $E(N_e)$; the potential is an output;
- **constant potential:** fix $\mu_e$ (or $\Phi$), minimize $\Omega$ over $N_e$;
  the charge is an output.

A constant-charge calculation can approximate a constant-potential result only
after a correction and only if the capacitance is known. At an interface with a
double layer, solvent, or adsorbates, that correction is often the physics you
are trying to compute.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $N_e$ | number of electrons |
| $\mu_e$ | electronic chemical potential (Fermi level) |
| $\Phi$ | electrode potential relative to a reference |
| $E$ | DFT total energy at fixed $N_e$ |
| $\Omega$ | grand potential at fixed $\mu_e$ |
| $\sigma$ | surface charge density |
| $C$ | differential capacitance |
| $E_F$ | Fermi level |
| $E_{\rm vac}$ | vacuum level |
| $W=E_{\rm vac}-E_F$ | work function |
| $\Phi_{\rm PZC}$ | potential of zero charge |
| $A$ | Helmholtz free energy (when temperature/entropy are included) |
| $\rho_e(\mathbf r)$ | electron density |
| $\rho_{\rm ion}(\mathbf r)$ | ionic charge density in the electrolyte model |
| $\epsilon$ | dielectric response of the solvent model |

## 2. Why constant potential matters

Potential changes the driving force for electron transfer, the coverage of
adsorbed intermediates, the double-layer field, and the activation barrier. A
constant-charge model misses three effects:

1. **Charge flow.** The electrode charges or discharges as the reaction proceeds.
2. **Field-dependent adsorption.** A polar or charged intermediate responds to
   the interfacial field.
3. **Capacitive energy.** The double layer stores energy that depends on
   potential.

The computational hydrogen electrode (CHE) is a useful limiting case. It avoids
explicit electrons by using the reaction

$$
\mathrm{H^+ + e^- \rightleftharpoons \tfrac12 H_2}
$$

at $U=0$ and pH 0, and shifts the free energy by $-eU$ per electron. CHE is
cheap and transparent, but it does not describe the interfacial field, the
double-layer capacitance, solvent reorganization, or potential-dependent
barriers. Constant-potential DFT is the explicit alternative when those effects
are the target.

## 3. Ways to impose a potential

### 3.1 Charged slab with a compensating background

The simplest approach is to add or remove electrons in a periodic slab
calculation and add a uniform background charge to keep the cell neutral. In
VASP this is controlled by `NELECT`; dipole corrections and vacuum spacing are
essential.

This is **constant charge**, not constant potential. It also introduces:

- finite-size effects from the charged periodic images;
- a background that does not screen like an electrolyte;
- a potential that depends on the cell and vacuum;
- artifacts in the electrostatic potential and work function.

It is acceptable for small net charges and neutral references, but it is not a
potentiostat.

### 3.2 Iterative charging to a target potential

A practical constant-potential scheme repeats the calculation while adjusting
$N_e$ until a potential observable reaches the target. The observable can be:

- the work function of the slab;
- the Fermi level relative to a reference;
- the inner potential;
- a fitted electrostatic potential in the solvent region.

The update is a root-finding problem,

$$
N_e^{(k+1)}=N_e^{(k)}
+\frac{\Phi_{\rm target}-\Phi[N_e^{(k)}]}{C},
$$

where $C$ is an estimate of the differential capacitance. Convergence is fast
when $C$ is reasonable, but charge sloshing and metastable electronic states can
break the iteration.

### 3.3 Solvated jellium

The solvated jellium method (SJM) combines a charged electrode, an implicit
solvent, and a countercharge distribution. The countercharge screens the
electrode charge, and the electron number is varied to hold the potential. SJM
is a practical compromise between a full explicit electrolyte and a bare
charged slab: it retains a realistic double-layer field at a fraction of the
cost.

### 3.4 Joint DFT and continuum electrolytes

Joint density functional theory (JDFT) treats the electronic density and the
electrolyte density in one free-energy functional. The electrolyte is a
continuum with a dielectric response and an ionic charge distribution; the
electrode potential is imposed through the electrochemical potential. This
gives a thermodynamically consistent interface, at the cost of a continuum
approximation for the solvent and ions.

Related approaches use an effective screening medium (ESM), a constant inner
potential, or a grand-canonical implicit-solvent functional. They differ in
which potential is held fixed and how the countercharge is represented.

### 3.5 Machine-learned surrogates

A recent route trains a model on constant-potential DFT and predicts the
grand-canonical energy as a function of geometry and potential. This can make
potential-dependent MD or screening affordable, but the surrogate inherits the
reference method's solvent model and the training set's potential range. It does
not remove the need for a consistent reference.

## 4. Thermodynamics at fixed potential

The relevant free energy is the grand potential $\Omega$. For a reaction
$A\to B$,

$$
\Delta\Omega(\Phi)=\Omega_B(\Phi)-\Omega_A(\Phi),
$$

and the potential dependence is not simply $-ne\Phi$ unless the charge states
are well defined and the capacitance is constant. The derivative gives the
charge,

$$
\frac{\partial \Omega}{\partial \Phi}=-Q,
$$

and the second derivative gives the differential capacitance,

$$
C=\frac{\partial Q}{\partial \Phi}
=-\frac{\partial^2 \Omega}{\partial \Phi^2}.
$$

The potential of zero charge (PZC) is the potential at which the electrode
charge vanishes. It is a useful reference because the double-layer field
reverses sign there.

### 4.1 Referencing

An absolute electrode potential requires a reference. Common choices are:

| Reference | Meaning | Caveat |
|---|---|---|
| vacuum level | isolated electron at rest | requires a clean vacuum region and dipole correction |
| work function | $E_{\rm vac}-E_F$ | surface-dependent; not the same as the electrochemical potential |
| SHE | standard hydrogen electrode | absolute value is convention-dependent (~4.4–4.5 V) |
| PZC | zero electrode charge | measured or computed for a specific surface and electrolyte |
| CHE | H$^+$/H$_2$ reference | thermodynamic, not an explicit potential |

Do not mix a work-function shift with an SHE-referenced potential without an
explicit alignment. The vacuum level, the Fermi level, and the electrolyte
potential are different quantities.

## 5. Practical protocol

1. **Decide the ensemble.** Constant charge or constant potential? If constant
   potential, which observable defines the potential?
2. **Converge the neutral reference.** Cutoff, $k$-points, smearing, vacuum,
   dipole correction, and solvent cavity.
3. **Choose the electrolyte model.** Vacuum, implicit solvent, implicit
   electrolyte, or explicit ions. Record the model; it is part of the result.
4. **Set the reference.** Work function, SHE, PZC, or a computed alignment.
5. **Converge with respect to $N_e$ or $\Phi$.** Tighten the potential tolerance
   and check that the charge is stable.
6. **Check finite-size effects.** Repeat in a larger cell or with a different
   vacuum spacing. Charged cells converge slowly.
7. **Check the electrostatic potential.** Plot the planar average; a plateau in
   the vacuum or electrolyte region is the signature of a well-defined reference.
8. **Check the charge response.** Compute $C$ or at least $dQ/d\Phi$ over the
   relevant window.
9. **Repeat important states.** Adsorption, coverage, and barrier calculations
   can land in different electronic states at the same potential.

For a barrier at fixed potential, do not simply run a fixed-charge NEB and shift
the result. The charge state of the transition state can differ from the
endpoints; the barrier must be computed at the same $\mu_e$, or corrected with a
consistent grand-potential treatment.

## 6. Model structure

| Item | Content |
|---|---|
| State space | Atomic positions, electron density, and an electrolyte charge distribution |
| Ensemble | Fixed $N_e$ (closed) or fixed $\mu_e$/$\Phi$ (open) |
| Observable | Grand potential, charge, capacitance, adsorption energy, barrier |
| Control parameters | Potential reference, solvent model, ion concentration, cell size, vacuum, dipole correction, smearing |
| Approximation chain | XC functional; pseudopotential; implicit solvent/electrolyte; finite cell; finite $k$-mesh; potential observable; countercharge model |
| Error terms | Background-charge artifact; finite-size; solvent model; reference drift; band alignment; capacitance nonlinearity; metastable states |
| Failure criterion | Potential not single-valued; charge diverges; result changes sign with cell size; reference cannot be reproduced |

## 7. Failure modes

| Symptom | Likely cause | Check |
|---|---|---|
| Potential drifts during SCF | incomplete screening or charge sloshing | tighten mixing; check countercharge; restart from a good density |
| Result depends strongly on cell size | charged periodic images | repeat with larger cell/vacuum; use a screened model |
| Work function changes with vacuum | dipole not corrected | apply dipole correction; check planar potential |
| Adsorption energy depends on $N_e$ path | constant-charge calculation | recompute at fixed potential; compare $C$ |
| PZC shifted from experiment | solvent/ion model or surface termination | state the model; test a different termination |
| Barrier changes sign with potential | transition-state charge differs | compute at fixed $\mu_e$; check charge along the path |
| Reference potential inconsistent | vacuum/SHE/PZC mixed | write the alignment explicitly; use one reference |
| Capacitance unphysical | continuum solvent or background artifact | compare to experiment; check ion concentration |

## 8. Checklist

- [ ] ensemble stated: constant charge or constant potential
- [ ] potential observable and reference defined
- [ ] electrolyte/solvent model recorded
- [ ] dipole correction and vacuum treatment
- [ ] finite-size test at the target potential
- [ ] electrostatic potential plateau verified
- [ ] charge and capacitance reported
- [ ] adsorption/barrier calculation repeated at fixed potential
- [ ] metastable electronic states checked
- [ ] reference alignment documented

---

## Relation

- **[charged_interface_thermodynamics.md](charged_interface_thermodynamics.md)** —
  the thermodynamic bookkeeping for charged interfaces.
- **[interface_electrostatics_work_function.md](interface_electrostatics_work_function.md)** —
  work function, dipole, and potential alignment.
- **[surface_slab_model.md](surface_slab_model.md)** — the slab and background
  construction that constant-potential calculations inherit.
- **[free_energy_overview.md](../03_MD_FreeEnergy/free_energy_overview.md)** —
  how potential-dependent free energies fit into the broader free-energy
  workflow.

## References

- P. Lindgren, G. Kastlunger, and A. A. Peterson, *Electrochemistry from the
  atomic scale, in the electronically grand-canonical ensemble*, J. Chem. Phys.
  **157**, 180902 (2022).
  [doi:10.1063/5.0123656](https://doi.org/10.1063/5.0123656)
- G. Kastlunger, P. Lindgren, and A. A. Peterson, *Controlled-potential
  simulation of elementary electrochemical reactions: Proton discharge on metal
  surfaces*, J. Phys. Chem. C **122**, 12771 (2018).
  [doi:10.1021/acs.jpcc.8b02465](https://doi.org/10.1021/acs.jpcc.8b02465)
- N. G. Hörmann, O. Andreussi, and N. Marzari, *Grand canonical simulations of
  electrochemical interfaces in implicit solvation models*, J. Chem. Phys.
  **150**, 041730 (2019).
  [doi:10.1063/1.5054580](https://doi.org/10.1063/1.5054580)
- K. Letchworth-Weaver and T. A. Arias, *Joint density functional theory of the
  electrode-electrolyte interface: Application to fixed electrode potentials,
  interfacial capacitances, and potentials of zero charge*, Phys. Rev. B **86**,
  075140 (2012).
  [doi:10.1103/PhysRevB.86.075140](https://doi.org/10.1103/PhysRevB.86.075140)
- J. K. Nørskov, J. Rossmeisl, A. Logadottir, L. Lindqvist, J. R. Kitchin, T.
  Bligaard, and H. Jónsson, *Origin of the overpotential for oxygen reduction at
  a fuel-cell cathode*, J. Phys. Chem. B **108**, 17886 (2004).
  [doi:10.1021/jp047349j](https://doi.org/10.1021/jp047349j)
- X. Chen, M. El Khatib, P. Lindgren, A. Willard, A. J. Medford, and A. A.
  Peterson, *Atomistic learning in the electronically grand-canonical ensemble*,
  npj Comput. Mater. **9**, 73 (2023).
  [doi:10.1038/s41524-023-01007-6](https://doi.org/10.1038/s41524-023-01007-6)
