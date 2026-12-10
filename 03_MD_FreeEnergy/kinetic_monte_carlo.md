# Kinetic Monte Carlo (kMC)

## 0. Read This First

Kinetic Monte Carlo simulates rare-event dynamics over time scales that MD
cannot reach. It does not integrate forces. It treats the system as a Markov
jump process between metastable states and advances time by drawing waiting
times from the total escape rate.

The central inputs are:

1. a **state space** (lattice configurations, defect positions, adsorption
   patterns, or off-lattice minima);
2. an **event catalog** (allowed transitions and their local environments);
3. **rates** for each event.

$$
\boxed{\;
k_{i\to j}=\nu_{ij}\exp\left(-\frac{E_{a,ij}}{k_BT}\right),
\qquad
\Delta t=-\frac{\ln u}{R_{\rm tot}},
\qquad
P_{i\to j}=\frac{k_{i\to j}}{R_{\rm tot}}
\;}
$$

with $R_{\rm tot}=\sum_j k_{i\to j}$ and $u$ a uniform random number in
$(0,1]$. The first equation is a rate model; the second and third are the
residence-time (BKL) algorithm.

kMC is not a free-energy method. A long kMC run samples a **kinetic** trajectory,
not a Boltzmann ensemble, unless the rates satisfy detailed balance and the
system is ergodic. If the question is an equilibrium free energy, use MD/MC or
enhanced sampling; if the question is a rate or a long-time mechanism, kMC is
the natural tool.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $i,j$ | metastable states |
| $k_{i\to j}$ | rate from state $i$ to state $j$ |
| $\nu_{ij}$ | attempt frequency / prefactor |
| $E_{a,ij}$ | activation barrier |
| $R_i=\sum_j k_{i\to j}$ | total escape rate from state $i$ |
| $\Delta t$ | time increment |
| $P_i(t)$ | probability of state $i$ at time $t$ |
| $q$ | partition function |
| $q^\ddagger$ | transition-state partition function |
| $T$ | temperature |
| $t$ | physical time |
| $N_s$ | number of sites or states |
| $\Gamma$ | event catalog |

## 2. Master equation and detailed balance

The probability distribution evolves by the master equation,

$$
\frac{dP_i}{dt}
=\sum_{j\ne i}\left[k_{j\to i}P_j-k_{i\to j}P_i\right].
$$

At equilibrium, the net flux between every pair vanishes:

$$
k_{i\to j}P_i^{\rm eq}=k_{j\to i}P_j^{\rm eq}.
$$

This detailed-balance condition is a strong consistency check on a rate catalog.
If the rates are built from independent approximations (different barriers,
different prefactors, different references), they may violate it and produce a
spurious steady state.

## 3. Rate models

### 3.1 Harmonic transition-state theory

The standard rate is

$$
k=\frac{k_BT}{h}\frac{q^\ddagger}{q}
\exp\left(-\frac{E_a}{k_BT}\right),
$$

where $q$ and $q^\ddagger$ are the partition functions of the initial state and
the transition state. In the harmonic approximation,

$$
k=\nu\exp\left(-\frac{E_a}{k_BT}\right),
\qquad
\nu=\frac{\prod_{i=1}^{3N}\nu_i}{\prod_{i=1}^{3N-1}\nu_i^\ddagger},
$$

the Vineyard prefactor. The barrier $E_a$ is the energy difference between the
saddle point and the initial minimum, including zero-point corrections if they
are retained.

### 3.2 Where the numbers come from

| Source | Use | Caveat |
|---|---|---|
| NEB / CI-NEB | barrier for a specific event | path dependence; convergence |
| dimer method | saddle search without a path | needs a good initial direction |
| harmonic TST | prefactor from normal modes | harmonic approximation; imaginary mode |
| Brønsted–Evans–Polanyi | barrier from a reaction energy | empirical; family-specific |
| cluster expansion | lateral interactions | truncation; fit error |
| MLIP | fast energies and barriers | inherits training error; uncertainty |
| experiment | fitted rate | limited conditions; effective parameters |

For a lattice kMC, rates are usually tabulated by local environment: species,
coordination, coverage, strain, and nearest-neighbour pattern. The table is a
**rate catalog**. For an off-lattice kMC, rates are computed on the fly for the
current state.

## 4. Algorithms

### 4.1 Residence-time (BKL) algorithm

At each step:

1. list all events $j$ available from the current state $i$;
2. compute $R_i=\sum_j k_{ij}$;
3. draw $u_1,u_2\in(0,1]$;
4. choose event $j$ with cumulative probability $k_{ij}/R_i$;
5. advance time by $\Delta t=-\ln(u_2)/R_i$;
6. apply the event and repeat.

This is rejection-free: every step executes an event. The cost per step is
proportional to the number of available events (or logarithmic with a tree).

### 4.2 Alternative algorithms

| Algorithm | Idea | When used |
|---|---|---|
| first-reaction method | draw a time for every event, execute the earliest | simple; expensive with many events |
| null-event / rejection kMC | propose an event and accept with a rate-dependent probability | easy to add; can be inefficient |
| BKL / residence-time | cumulative-rate selection | standard lattice kMC |
| tree-based selection | binary tree of rates | many events; fast updates |
| off-lattice / adaptive kMC | discover events on the fly | no predefined lattice |
| object kMC | coarse-grained objects (islands, clusters) | growth and coarsening |

### 4.3 Lattice kMC

The lattice fixes the state space: sites, species, and local configurations. The
event catalog is finite and can be precomputed. Typical events are:

- adsorption, desorption, surface diffusion;
- hop to a neighbouring site;
- exchange with a subsurface atom;
- reaction between neighbours;
- cluster nucleation, attachment, or detachment.

The lattice approximation is powerful when the relevant states are genuinely
lattice-like. It fails when reconstruction, strain, or a liquid-like environment
makes the lattice itself dynamic.

### 4.4 Off-lattice and adaptive kMC

Off-lattice kMC works with continuous minima. At each state, it must find the
relevant escape events. Adaptive kMC does this on the fly with saddle searches
(dimer, NEB, or local optimization), then reuses events by topology or local
environment. The hard part is **event discovery**: a missed low-barrier event
can trap the trajectory in the wrong state.

### 4.5 Superbasins and flicker

A superbasin is a set of states connected by fast, reversible events with a slow
escape. A naive kMC run spends most of its time cycling inside the basin and
makes little progress in physical time. Remedies include:

- **accelerated superbasin methods** that detect and escape the basin;
- **basin hopping** or coarse-graining of fast states;
- **flicker detection** for events that immediately reverse;
- **rate catalog updates** that merge equivalent states.

Do not hide a superbasin by increasing the brute-force step count. Diagnose it
from the event trace: a small set of states repeating with short waiting times.

## 5. Workflow

1. **Define the state and the question.** Diffusion coefficient, growth rate,
   coverage, selectivity, or ordering kinetics?
2. **Choose lattice or off-lattice.** Is the lattice stable over the relevant
   conditions?
3. **Enumerate events.** Include adsorption, desorption, diffusion, reaction,
   and reconstruction channels. Document what is excluded.
4. **Compute rates.** Use a consistent reference and a consistent prefactor
   model.
5. **Build and validate the catalog.** Check detailed balance and compare a few
   rates with MD or experiment.
6. **Run and diagnose.** Track event frequencies, residence times, and the
   state distribution.
7. **Check sensitivity.** Vary the barrier by a few $k_BT$, the prefactor by an
   order of magnitude, and the cell size.
8. **Report.** State the lattice, event list, rate model, temperature, and
   time-span.

## 6. Coupling to MLIPs

An MLIP can supply energies and barriers for kMC in three ways:

- **offline catalog:** compute barriers for a finite set of local environments,
  then interpolate or tabulate;
- **on-the-fly rates:** call the MLIP for saddle searches during the kMC run;
- **hybrid:** use the MLIP for fast screening and DFT for selected events.

The MLIP error becomes a rate error through the exponential. A barrier error of
$0.1$ eV changes a rate by a factor of about $e^{0.1/k_BT}\approx 50$ at 300 K.
Report the barrier uncertainty and, where possible, propagate it to the rate.

## 7. Model structure

| Item | Content |
|---|---|
| State space | Lattice occupations, defect positions, or off-lattice minima |
| Observable | Trajectory, rates, diffusion coefficient, coverage, selectivity, ordering |
| Control parameters | Temperature, pressure/chemical potential, cell size, event catalog, rate model |
| Approximation chain | State discretization; event completeness; rate theory; prefactor; lateral interactions; finite size |
| Error terms | Missing events; barrier error; prefactor error; lattice rigidity; superbasin; boundary conditions; MLIP error |
| Failure criterion | Trajectory trapped in a superbasin; rate changes by orders of magnitude with a small barrier perturbation; result depends on cell size |

## 8. Failure modes

| Symptom | Likely cause | Check |
|---|---|---|
| No dynamics at low $T$ | missing low-barrier event or wrong barrier | event search; compare with MD |
| Rate depends on random seed | insufficient events or superbasin | longer run; event trace; multiple seeds |
| Arrhenius plot is curved | temperature-dependent mechanism or prefactor | separate rate regimes; inspect events |
| Result depends on cell size | finite-size or periodic-image artifact | repeat at larger cell |
| Coverage stuck at a nonphysical value | rate catalog missing lateral interactions | compare with experiment/MD |
| Detailed balance violated | inconsistent forward/reverse rates | check $k_{ij}/k_{ji}$ |
| kMC disagrees with MD at short times | event catalog incomplete or rate theory invalid | short-time comparison |
| MLIP-kMC rates drift | MLIP extrapolation or barrier error | uncertainty; DFT spot checks |

## 9. Checklist

- [ ] state space and lattice/off-lattice choice justified
- [ ] event catalog documented, including excluded events
- [ ] rate model, prefactor, and reference state
- [ ] detailed balance checked
- [ ] barrier and prefactor sensitivity tested
- [ ] superbasin/flicker diagnostics
- [ ] finite-size and boundary-condition tests
- [ ] short-time comparison with MD where possible
- [ ] MLIP error propagation stated
- [ ] trajectory, time span, and statistics reported

---

## Relation

- **[free_energy_overview.md](free_energy_overview.md)** — equilibrium free
  energy versus kinetic simulation.
- **[sampling_algorithms.md](sampling_algorithms.md)** — enhanced sampling for
  equilibrium averages and rare paths.
- **[aimd.md](aimd.md)** — the short-time dynamics used to validate events and
  rates.
- **[mlip_family.md](../04_MLIP/mlip_family.md)** — the potentials that can
  supply kMC barriers.
- **[dft_model_validation.md](../05_Validation/dft_model_validation.md)** —
  reference-error budget for barriers and prefactors.

## References

- A. B. Bortz, M. H. Kalos, and J. L. Lebowitz, *A new algorithm for Monte Carlo
  simulation of Ising spin systems*, J. Comput. Phys. **17**, 10 (1975).
  [doi:10.1016/0021-9991(75)90060-1](https://doi.org/10.1016/0021-9991(75)90060-1)
- D. T. Gillespie, *A general method for numerically simulating the stochastic
  time evolution of coupled chemical reactions*, J. Comput. Phys. **22**, 403
  (1976).
  [doi:10.1016/0021-9991(76)90041-3](https://doi.org/10.1016/0021-9991(76)90041-3)
- K. Reuter and M. Scheffler, *First-principles kinetic Monte Carlo simulations
  for heterogeneous catalysis: Concepts, implementation, and application to the
  CO oxidation at RuO$_2$(110)*, Phys. Rev. B **73**, 045433 (2006).
  [doi:10.1103/PhysRevB.73.045433](https://doi.org/10.1103/PhysRevB.73.045433)
- J. Margraf and K. Reuter, *A practical guide to surface kinetic Monte Carlo
  simulations*, Front. Chem. **7**, 202 (2019).
  [doi:10.3389/fchem.2019.00202](https://doi.org/10.3389/fchem.2019.00202)
- A. F. Voter, *Introduction to the kinetic Monte Carlo method*, in *Radiation
  Effects in Solids*, Springer (2007), pp. 1–23.
  [doi:10.1007/978-1-4020-5295-8_1](https://doi.org/10.1007/978-1-4020-5295-8_1)
- G. Henkelman and H. Jónsson, *A dimer method for finding saddle points on high
  dimensional potential surfaces using only first derivatives*, J. Chem. Phys.
  **115**, 9657 (2001).
  [doi:10.1063/1.1415433](https://doi.org/10.1063/1.1415433)
- G. H. Vineyard, *Frequency factors and isotope effects in solid state rate
  processes*, J. Phys. Chem. Solids **3**, 121 (1957).
  [doi:10.1016/0022-3697(57)90059-8](https://doi.org/10.1016/0022-3697(57)90059-8)
