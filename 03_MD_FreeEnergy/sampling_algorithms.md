# Sampling Algorithms in Molecular Simulation

## 0. Read This First

A simulation samples configurations from a probability distribution. For a
classical system at temperature $T$,

$$
\boxed{\;
\langle A\rangle
=\frac{\int A(\mathbf x)\,e^{-\beta U(\mathbf x)}\,d\mathbf x}
{\int e^{-\beta U(\mathbf x)}\,d\mathbf x},
\qquad \beta=\frac{1}{k_BT},
\;}
$$

where $\mathbf x$ collects all coordinates. The goal of a sampling algorithm is
to generate configurations with the correct Boltzmann weight and enough
statistically independent samples to estimate the average.

There are two distinct failure modes:

1. **Not enough sampling.** The run is too short, or the system is trapped in a
   basin and never visits the relevant states.
2. **Wrong distribution.** The algorithm has a bias, the thermostat is
   inconsistent, the barostat is wrong, or the reweighting is invalid.

Enhanced sampling addresses the first failure by adding a bias, changing the
temperature, or splitting the path into windows. It does not fix the second.

This note is a map of common algorithms. It complements the dedicated notes on
umbrella sampling, replica exchange, slow growth, and blue-moon integration;
the metadynamics and OPES material is included here because those methods are
the usual missing branch in a first free-energy workflow.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf x$ | configuration-space point (positions, maybe cell) |
| $U(\mathbf x)$ | potential energy |
| $\beta=1/k_BT$ | inverse temperature |
| $Z$ | partition function |
| $A(\mathbf x)$ | observable |
| $s(\mathbf x)$ | collective variable (CV) or reaction coordinate |
| $V(s)$ | bias potential |
| $F(s)$ | free energy along $s$ |
| $k$ | umbrella spring constant |
| $h$ | metadynamics hill height |
| $\sigma$ | metadynamics hill width |
| $\gamma$ | bias factor |
| $\Delta T$ | tempering parameter |
| $N_{\rm eff}$ | effective number of independent samples |
| $\tau$ | autocorrelation time |
| $w_i$ | statistical weight of sample $i$ |

## 2. The sampling problem

### 2.1 MD and MC

Molecular dynamics integrates Newton's equations (or a stochastic variant),

$$
m_i\ddot{\mathbf R}_i=-\nabla_{\mathbf R_i}U,
$$

and produces a trajectory. Microcanonical (NVE) MD samples the microcanonical
ensemble; thermostats and barostats extend it to NVT and NPT. Monte Carlo
instead proposes moves and accepts them with a probability that enforces detailed
balance, for example

$$
P_{\rm acc}=\min\left(1,e^{-\beta\Delta U}\right)
$$

for a symmetric proposal.

The two routes are complementary:

| Route | Strength | Weakness |
|---|---|---|
| MD | natural dynamics, transport, time correlation | stiff modes limit timestep; thermostat artifacts |
| MC | can make unphysical but efficient moves | no real time; collective moves must be designed |
| GCMC | open system, adsorption | acceptance and insertion/deletion efficiency |

### 2.2 Ergodicity and correlation

A correct algorithm must be ergodic: every relevant state must be reachable.
Even then, successive samples are correlated. The effective sample size is
roughly

$$
N_{\rm eff}\approx \frac{N}{2\tau+1},
$$

where $\tau$ is the integrated autocorrelation time. A run with $10^7$ steps
and $\tau=10^4$ steps has about $10^3$ effective samples, not $10^7$.

Always report:

- equilibration window and how it was chosen;
- autocorrelation time or block-averaged error;
- number of independent seeds or replicas;
- the observable and its statistical uncertainty.

## 3. Free-energy estimators

### 3.1 Free-energy perturbation

For two states 0 and 1,

$$
\Delta F_{0\to1}
=-\frac{1}{\beta}\ln\left\langle e^{-\beta(U_1-U_0)}\right\rangle_0 .
$$

The reverse direction gives the opposite estimate. If the two ensembles barely
overlap, the exponential average is dominated by rare events and converges
poorly.

### 3.2 BAR and MBAR

The Bennett acceptance ratio uses both directions,

$$
\Delta F
=\frac{1}{\beta}\ln
\frac{\sum_{i\in0} f(U_1-U_0+C)}
{\sum_{j\in1} f(U_0-U_1-C)}
+C,
$$

with $f$ the Fermi function and $C$ chosen self-consistently. MBAR generalizes
this to many states and is the preferred estimator when samples from several
thermodynamic states are available. WHAM is the histogram-based analogue for
umbrella windows.

### 3.3 Thermodynamic integration

$$
\Delta F=\int_0^1
\left\langle \frac{\partial U(\lambda)}{\partial\lambda}
\right\rangle_\lambda d\lambda .
$$

TI is robust when the integrand is smooth and the $\lambda$ windows overlap.
It is sensitive to endpoint singularities, especially for insertion of atoms or
charges.

### 3.4 Nonequilibrium work

Jarzynski's equality,

$$
e^{-\beta\Delta F}=\left\langle e^{-\beta W}\right\rangle,
$$

and the Crooks relation use irreversible work distributions. They are useful
when equilibrium sampling is impossible, but require many work trajectories and
good overlap between forward and reverse distributions.

## 4. Enhanced sampling methods

### 4.1 Umbrella sampling

Add a harmonic bias to a CV,

$$
U_b(\mathbf x)=U(\mathbf x)+\frac{k}{2}\left[s(\mathbf x)-s_0\right]^2,
$$

and run windows at different $s_0$. The biased distributions are recombined with
WHAM or MBAR to recover $F(s)$. The method is simple and robust when:

- a good CV is known;
- the barrier is not too high;
- adjacent windows overlap in $s$;
- the spring constant is stiff enough to keep the CV in the window but soft
  enough to allow fluctuations.

The main diagnostics are window overlap, hysteresis between forward and reverse
sweeps, and sensitivity to $k$.

### 4.2 Metadynamics

Metadynamics adds a history-dependent bias that discourages revisiting the same
region of CV space. In its standard form,

$$
V(s,t)=\sum_{t'<t} h\,
\exp\left[-\frac{(s-s(t'))^2}{2\sigma^2}\right].
$$

The bias fills the free-energy basin and eventually becomes approximately
$-F(s)$, so the free energy can be read from the negative of the bias. Standard
metadynamics can overfill and oscillate; well-tempered metadynamics (WTMetaD)
reduces the hill height as the bias grows,

$$
h(t)=h_0\exp\left[-\frac{V(s,t)}{k_B\Delta T}\right],
\qquad
\gamma=\frac{T+\Delta T}{T},
$$

so the bias converges to a fraction of the free energy rather than filling it
completely. The bias factor $\gamma$ controls the smoothing; larger $\gamma$
means more aggressive exploration.

Key choices:

- **CV.** The method is only as good as the CV. A poor CV hides slow modes and
  produces hysteresis or a bias that never converges.
- **Hill height and width.** Too large: rough free energy and overfilling. Too
  small: slow convergence. Width should be comparable to the thermal
  fluctuation of the CV.
- **Deposition rate.** Fast deposition explores quickly but can be unstable;
  slow deposition is expensive.
- **Convergence.** Check block-wise free-energy profiles, not only the final
  bias.
- **Reweighting.** Use the final bias to reweight unbiased observables; check
  that the weights are not dominated by a few samples.

### 4.3 OPES

On-the-fly probability enhanced sampling (OPES) replaces the fixed hill
deposition with a kernel density estimate of the biased distribution. The bias
is constructed to flatten the probability density in CV space, with a barrier
parameter that controls how much of the free-energy landscape is filled. OPES
typically converges faster than WTMetaD for the same CV and is less sensitive to
the hill height, but it still depends on the CV and on the kernel bandwidth.

### 4.4 Replica exchange

Replica exchange (parallel tempering) runs several replicas at different
temperatures or Hamiltonians and attempts swaps,

$$
P_{\rm swap}
=\min\left(1,
e^{(\beta_i-\beta_j)(U_i-U_j)}\right)
$$

for temperature exchange. The acceptance depends on the overlap of energy
distributions; a well-spaced temperature ladder is essential.

Variants:

| Variant | Replicas differ in | Use |
|---|---|---|
| T-REMD | temperature | general trapping, phase transitions |
| H-REMD | Hamiltonian (e.g., scaled interactions) | alchemical or solute tempering |
| C-REMD | collective-variable bias | localized exploration |
| REST | solute temperature | large solvated biomolecules |

REMD does not require a CV, which is its main advantage. It is expensive because
many replicas are needed, and it can fail if the ladder has poor acceptance.

### 4.5 Transition path sampling and milestoning

Transition path sampling (TPS) samples dynamical pathways between stable states
without assuming a reaction coordinate. It uses a shooting move: perturb a
point on a trajectory and integrate forward and backward to see whether the
path still connects the endpoints. TPS gives mechanistic insight and committor
statistics, but it is not a cheap equilibrium free-energy estimator.

Milestoning and Markov state models divide the path into stages or states and
estimate rates from many short trajectories. They are useful when the relevant
time scale is much longer than the accessible trajectory.

### 4.6 Adaptive biasing force

Adaptive biasing force (ABF) estimates the mean force along a CV and applies its
negative as a bias, so the CV diffuses freely. It converges when the mean force
is well sampled; it is closely related to thermodynamic integration and is
sensitive to the same overlap and endpoint issues.

## 5. Choosing a method

| Situation | First choice | Why |
|---|---|---|
| Equilibrium average, no rare barrier | MD or MC | cheapest correct sampler |
| Known CV, moderate barrier | umbrella or WTMetaD | direct free-energy profile |
| Known CV, expensive barrier | OPES or WTMetaD | adaptive bias |
| No good CV, temperature trapping | T-REMD | no CV required |
| Mechanism unknown | TPS, milestoning, MSM | path-based |
| Free-energy difference between two states | FEP/BAR/MBAR/TI | no bias needed |
| Adsorption/insertion | GCMC | open system |
| Long-time kinetics | kMC or TPS | rare-event dynamics |

A useful decision rule:

1. Can the system explore the relevant states in a plain MD/MC run? If yes, do
   that and spend the effort on statistics.
2. If not, is there a trustworthy CV? If yes, use umbrella or metadynamics/OPES.
3. If not, use replica exchange or a path-based method.
4. If the question is a rate rather than an equilibrium free energy, do not use
   an equilibrium bias method as a substitute for kMC or TPS.

## 6. Practical protocol

1. **Define the observable and the ensemble.** Free energy, rate, or
   equilibrium average?
2. **Choose a CV and test it.** Run short unbiased simulations and check whether
   the CV distinguishes the states.
3. **Pilot the barrier.** Estimate the barrier height and the relevant CV range.
4. **Choose window/bias parameters.** Overlap is more important than a fine
   grid.
5. **Equilibrate each window or replica.** Discard the transient.
6. **Check convergence.** Block-wise profiles, forward/reverse hysteresis,
   multiple seeds.
7. **Reweight and estimate errors.** Use MBAR/WHAM or bias reweighting; report
   statistical uncertainty.
8. **Test sensitivity.** Change the CV, the bias parameters, or the window
   spacing. A result that moves is not converged.

## 7. Model structure

| Item | Content |
|---|---|
| State space | Configurations, CV space, or path space |
| Observable | Free-energy profile, rate, committor, or equilibrium average |
| Control parameters | Temperature, bias, window centers, spring constants, exchange ladder, CV definition |
| Approximation chain | Force field/MLIP; finite sampling; CV projection; bias shape; reweighting; estimator |
| Error terms | Statistical error; bias not converged; hidden slow modes; poor overlap; thermostat/barostat artifact; model error |
| Failure criterion | Hysteresis; non-overlapping windows; exchange acceptance near zero; weights dominated by a few samples; result changes with seed |

## 8. Failure modes

| Symptom | Likely cause | Check |
|---|---|---|
| Free-energy profile depends on window | insufficient overlap or equilibration | overlap histogram; longer runs |
| Metadynamics bias never converges | poor CV or hidden slow mode | test another CV; inspect CV time series |
| Bias fills but free energy is wrong | overfilling or non-equilibrium deposition | reduce deposition rate; use WTMetaD/OPES |
| REMD swaps rarely accepted | temperature ladder too sparse | energy overlap; add replicas |
| Reweighted average has huge error | poor overlap between biased and target | effective sample size; weights |
| Result changes with thermostat | thermostat artifact | compare Langevin, Nosé–Hoover, and NVE |
| TPS paths look inconsistent | shooting moves not equilibrated | longer paths; committor test |
| Error bar shrinks with more steps but result drifts | correlated samples or non-stationarity | block averaging; multiple seeds |

## 9. Checklist

- [ ] ensemble and observable defined
- [ ] CV justified and tested
- [ ] equilibration and production windows separated
- [ ] window/replica overlap reported
- [ ] convergence checked block-wise and with multiple seeds
- [ ] bias parameters and deposition rate reported
- [ ] reweighting and effective sample size checked
- [ ] statistical error estimated by block averaging or MBAR
- [ ] model/force-field error distinguished from sampling error
- [ ] method choice justified against the decision map

---

## Relation

- **[free_energy_overview.md](free_energy_overview.md)** — the decision entry
  point for free-energy methods.
- **[reaction_coordinate_umbrella_wham.md](reaction_coordinate_umbrella_wham.md)**
  — the umbrella/WHAM workflow in detail.
- **[remd_and_free_energy.md](remd_and_free_energy.md)** — replica exchange and
  its free-energy estimators.
- **[slow_growth.md](slow_growth.md)** and **[blue_moon.md](blue_moon.md)** —
  two alternative free-energy routes.
- **[kinetic_monte_carlo.md](kinetic_monte_carlo.md)** — rare-event dynamics when
  the question is a rate, not an equilibrium average.

## References

- N. Metropolis, A. W. Rosenbluth, M. N. Rosenbluth, A. H. Teller, and E.
  Teller, *Equation of state calculations by fast computing machines*, J. Chem.
  Phys. **21**, 1087 (1953).
  [doi:10.1063/1.1699114](https://doi.org/10.1063/1.1699114)
- G. M. Torrie and J. P. Valleau, *Nonphysical sampling distributions in Monte
  Carlo free-energy estimation: Umbrella sampling*, J. Comput. Phys. **23**, 187
  (1977).
  [doi:10.1016/0021-9991(77)90121-8](https://doi.org/10.1016/0021-9991(77)90121-8)
- S. Kumar, J. M. Rosenberg, D. Bouzida, R. H. Swendsen, and P. A. Kollman,
  *The weighted histogram analysis method for free-energy calculations on
  biomolecules*, J. Comput. Chem. **13**, 1011 (1992).
  [doi:10.1002/jcc.540130812](https://doi.org/10.1002/jcc.540130812)
- A. Laio and M. Parrinello, *Escaping free-energy minima*, Proc. Natl. Acad.
  Sci. USA **99**, 12562 (2002).
  [doi:10.1073/pnas.202427399](https://doi.org/10.1073/pnas.202427399)
- A. Barducci, G. Bussi, and M. Parrinello, *Well-tempered metadynamics: A
  smoothly converging and tunable free-energy method*, Phys. Rev. Lett. **100**,
  020603 (2008).
  [doi:10.1103/PhysRevLett.100.020603](https://doi.org/10.1103/PhysRevLett.100.020603)
- M. Invernizzi and M. Parrinello, *Rethinking metadynamics: From bias
  potentials to probability distributions*, J. Phys. Chem. Lett. **11**, 2731
  (2020).
  [doi:10.1021/acs.jpclett.0c00497](https://doi.org/10.1021/acs.jpclett.0c00497)
- K. Hukushima and K. Nemoto, *Exchange Monte Carlo method and application to
  spin glass simulations*, J. Phys. Soc. Jpn. **65**, 1604 (1996).
  [doi:10.1143/JPSJ.65.1604](https://doi.org/10.1143/JPSJ.65.1604)
- P. G. Bolhuis, D. Chandler, C. Dellago, and P. L. Geissler, *Transition path
  sampling: Throwing ropes over rough mountain passes, in the dark*, Annu. Rev.
  Phys. Chem. **53**, 291 (2002).
  [doi:10.1146/annurev.physchem.53.082301.113146](https://doi.org/10.1146/annurev.physchem.53.082301.113146)
- M. R. Shirts and J. D. Chodera, *Statistically optimal analysis of samples
  from multiple equilibrium states*, J. Chem. Phys. **129**, 124105 (2008).
  [doi:10.1063/1.2978177](https://doi.org/10.1063/1.2978177)
- D. Frenkel and B. Smit, *Understanding Molecular Simulation: From Algorithms
  to Applications*, 2nd ed., Academic Press (2002).
- M. P. Allen and D. J. Tildesley, *Computer Simulation of Liquids*, 2nd ed.,
  Oxford University Press (2017).
