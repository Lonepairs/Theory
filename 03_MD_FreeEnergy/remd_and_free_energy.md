# Replica Exchange and Free-Energy Estimation

## 0. Read This First

Temperature replica exchange molecular dynamics (T-REMD) improves movement between basins by running replicas at several temperatures and exchanging configurations. Its direct output is a collection of samples from the equilibrium distribution at each temperature. It does **not** directly report a free-energy difference. For the temperature-exchange mechanics, see [`t_remd.md`](t_remd.md); constrained CV exchange is a separate workflow covered by [`c_remd.md`](c_remd.md).

**Identity.** Let $U(\mathbf R)$ be the common potential energy and $A(\mathbf R)$ an observable. At temperature $T$, define $\beta=(k_BT)^{-1}$, where $k_B$ is Boltzmann's constant:

$$
\langle A\rangle_T=
\frac{\int A(\mathbf R)e^{-\beta U(\mathbf R)}d\mathbf R}
{\int e^{-\beta U(\mathbf R)}d\mathbf R}.
$$

Free energies require these temperature-dependent normalization constants or their ratios. A raw sum of histograms from different temperatures is not proportional to any single canonical distribution because each temperature weights energy differently.

There are two standard routes to a PMF or free-energy difference from T-REMD:

1. **T-WHAM:** estimate a binned density of states in energy and the coordinate of interest, then reweight it to a target temperature.
2. **MBAR:** evaluate each configuration under every replica temperature's reduced potential and solve for relative normalizers, then use the resulting weights for the desired observable.

At target temperature $T$, let $g_{ab}$ be the configurational density-of-states weight integrated over energy bin $a$ and coordinate bin $b$, with representative energy $E_a$ and coordinate $\xi_b$. Set $\beta=(k_BT)^{-1}$ and let $C$ be an arbitrary PMF normalization constant. With equal-width coordinate bins, reweighting gives

$$
\boxed{P_T(\xi_b)\propto\sum_a g_{ab}e^{-\beta E_a},\qquad F_T(\xi_b)=-k_BT\ln P_T(\xi_b)+C.}
$$

REMD is often more effective than a single-temperature umbrella when several basins are separated by high barriers and replica round trips occur. Umbrella sampling is more direct for a specified PMF coordinate when windows equilibrate locally. Metadynamics modifies a bias along selected coordinates; REMD changes which temperatures sample the original potential. They address different bottlenecks and can be combined.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $K$ | Number of temperature states/slots |
| $T_k$, $\beta_k=(k_BT_k)^{-1}$ | Temperature and inverse temperature of slot $k$ |
| $\mathbf R_n$, $E_n=U(\mathbf R_n)$ | Configuration and potential energy of saved sample $n$ |
| $s_n$ | Temperature slot occupied by the sample when it was generated |
| $N_k$, $H_{k,ab}$ | Statistically weighted sample count and matching histogram in bins $a,b$ from temperature $k$ |
| $g_{ab}$ | Configurational density-of-states weight integrated over energy bin $a$ and coordinate bin $b$ |
| $E_a$, $\xi_b$ | Representative energy and coordinate in bins $a$ and $b$ |
| $f_k=-\ln Z_k$ | Dimensionless configurational free energy of temperature state $k$, defined up to a common constant |
| $u_k(\mathbf R)=\beta_k U(\mathbf R)$ | Reduced configurational potential for temperature state $k$ |
| $\xi(\mathbf R)$ | Coordinate whose profile or state populations are sought |
| $P_T(\xi)$, $F_T(\xi)$ | Probability density and PMF at target temperature $T$ |
| $a$, $b$, $n$ | Energy-bin index, coordinate-bin index, and pooled-sample index |
| $\mathbf 1[\cdot]$ | Indicator equal to one when a sample falls in the stated bin |
| $w_{nt}$ | Unnormalized MBAR weight of sample $n$ in target state $t$ |
| $\Delta\xi_b$ | Width of coordinate bin $b$ |
| $C$ | Arbitrary additive constant in a PMF |

The state label $s_n$ is the slot temperature at the time of sampling, not a replica's initial temperature or walker identity. With unchanged masses and constraints, configurational reweighting by $e^{-\beta U}$ is sufficient for a PMF; kinetic partition factors are coordinate-independent and cancel. Absolute phase-space free energies need the kinetic terms.

## 2. Model structure

| Item | Content |
|---|---|
| State space | Configurations sampled by a Markov process whose slots have fixed inverse temperatures $\beta_k$; the joint target is the product of the slot canonical distributions. |
| Observable | Reweighted state population, free-energy difference, or PMF $F_T(\xi)$ at a chosen target temperature. |
| Control parameters | Temperature ladder, exchange schedule, thermostat, saved-frame interval, energy/CV bins for T-WHAM, and the target temperatures for WHAM/MBAR. |
| Approximation chain | A finite temperature ladder and trajectory may leave target energy tails or basins unsampled; histogram bins discard within-bin variation; reweighting is justified only over sampled support. The simple energy form also assumes the same potential and compatible constraints across slots. |
| Error terms | Incomplete round trips and basin mixing; finite correlated samples; binning/energy resolution; poor energy overlap across temperatures; incorrect slot labels; Hamiltonian or ensemble mismatch. |
| Failure criterion | T-WHAM and MBAR disagree beyond uncertainty, weights collapse onto a few frames, independent runs disagree, or target-temperature basin populations depend on starting state. |

## 3. Why replica exchange is not a free-energy estimator

At temperature $T_k$, the configurational density is

$$
p_k(\mathbf R)=Z_k^{-1}e^{-\beta_k U(\mathbf R)}.
$$

An average over slot $k$ estimates expectations under $p_k$. A histogram $H_k(\xi)$ at one temperature can yield relative PMF values only if the coordinate distribution is sampled and normalized at that temperature. Combining temperatures without correction mixes densities with distinct Boltzmann factors:

$$
\sum_k H_k(\xi)\ \propto\ \sum_k N_k P_{T_k}(\xi),
$$

which is a mixture of ensembles, not $P_T(\xi)$ at a chosen $T$. The mixture can be intentionally analyzed as a mixture model, but it is not itself the target canonical distribution. Free-energy differences also contain partition-function normalization, not just energy averages.

## 4. T-WHAM across temperatures

### 4.1 Density-of-states reconstruction

Let $g_{ab}$ denote the configurational density-of-states weight integrated over energy bin $a$ and coordinate bin $b$. At temperature slot $k$, the expected count is proportional to $g_{ab}e^{-\beta_kE_a}/Z_k$ when the Boltzmann factor is nearly constant across energy bin $a$. **T-WHAM estimator (histogram approximation):** for equilibrium samples from the same potential, sufficiently narrow equal-width bins, and target energy support covered by the sampled ladder, estimate

$$
\hat g_{ab}=
\frac{\sum_{k=1}^K H_{k,ab}}
{\sum_{k=1}^K N_k\exp(\hat f_k-\beta_k E_a)}.
$$

The dimensionless normalizers satisfy the self-consistency equations

$$
e^{-\hat f_k}=\sum_{a,b}\hat g_{ab}e^{-\beta_kE_a}.
$$

These equations are defined up to one common multiplicative factor in $g$, equivalently an additive constant in all $f_k$. That constant cancels from normalized probabilities and free-energy differences. The energy-center approximation discards within-bin Boltzmann variation; refine energy bins until the resulting PMF is stable, or integrate the Boltzmann factor over each energy bin. For unequal coordinate-bin widths, divide each bin probability by its $\Delta\xi_b$ before taking the logarithm to obtain a density-based PMF. For correlated trajectories, either use raw $H_{k,ab}$ and $N_k$ with correlation-corrected uncertainty, or downweight both histogram and count by the same statistical inefficiency; never combine raw histogram counts with an effective sample count.

### 4.2 Reweight to a target temperature

Once $\hat g_{ab}$ is estimated, the target-temperature coordinate-bin probability is

$$
P_T(\xi_b)=\frac{\sum_a \hat g_{ab}e^{-\beta E_a}}
{\sum_{a,b}\hat g_{ab}e^{-\beta E_a}},\qquad \beta=(k_BT)^{-1}.
$$

The PMF is then

$$
F_T(\xi_b)=-k_BT\ln P_T(\xi_b)+C.
$$

This reconstruction assumes the sampled temperatures cover the relevant target-temperature energy support. Extrapolating far beyond that support is not justified by the WHAM equations. Repeat the analysis with finer bins and block-resampled trajectories to assess binning and sampling uncertainty.

### 4.3 What "T-WHAM" assumes

T-WHAM is appropriate when all replicas use the same potential energy function and differ only in temperature. If the Hamiltonian also changes (Hamiltonian REMD), include the actual state-dependent reduced potential $u_k(\mathbf R)$; the simple energy-only denominator above no longer applies as written. If biased windows are combined too, their bias energy must also appear in each state's reduced potential.

## 5. MBAR across temperature states

MBAR works directly with sample reduced potentials rather than requiring a two-dimensional histogram. **MBAR estimator:** for equilibrium samples, adequate overlap, and correctly evaluated state potentials, use the following reduced potential for configuration $\mathbf R_n$ and state $k$:

$$
u_k(\mathbf R_n)=\beta_k U(\mathbf R_n)
$$

for configurational reweighting with a common Hamiltonian. Given $N_k$ effectively independent samples from each state, the dimensionless free energies solve

$$
\hat f_i=-\ln\sum_n\frac{e^{-u_i(\mathbf R_n)}}
{\sum_k N_k e^{\hat f_k-u_k(\mathbf R_n)}}.
$$

For target state $t$ at inverse temperature $\beta_t$, a normalized sample weight is proportional to

$$
w_{nt}=\frac{e^{-u_t(\mathbf R_n)}}
{\sum_k N_k e^{\hat f_k-u_k(\mathbf R_n)}}.
$$

Then estimate a coordinate density by a weighted histogram,

$$
\hat P_t(\xi_b)\propto\sum_n w_{nt}\,\mathbf 1[\xi(\mathbf R_n)\in b],
$$

with bin-width normalization when a density rather than bin probability is required. MBAR avoids choosing energy bins but still requires overlap and enough effective samples at the target state. It is not an extrapolation engine.

## 6. Why REMD can help with multiple basins

At a high-temperature slot, basin-crossing rates can rise because energetic barriers are easier to cross. Exchanges can then carry configurations to lower-temperature slots, where they contribute to the desired equilibrium distribution after proper state assignment and reweighting. This makes REMD useful when the bottleneck is a barrier that becomes traversable within a feasible temperature range.

A single-temperature umbrella instead adds a coordinate-dependent bias to encourage sampling of selected regions. It can be highly efficient for a known, low-dimensional reaction coordinate and can yield a direct PMF, but each window must equilibrate its orthogonal degrees of freedom. T-REMD may explore several basins without a predetermined path, but can be expensive in replicas and does not guarantee that the target coordinate is well sampled.

Use REMD for a high-barrier problem only when configurations make repeated round trips and the high-temperature dynamics preserve the relevant chemistry and phase. If a dissociation changes charge state, protonation, surface reconstruction, or water phase in an unphysical way at the top temperature, tempering that system may not answer the intended question.

## 7. REMD and metadynamics are complementary

REMD changes the sampling temperature while preserving the underlying potential energy surface. Metadynamics adds a history-dependent bias along chosen CVs and changes the effective landscape. Therefore:

- REMD is attractive when thermally activated basin crossing is the bottleneck and suitable replica exchange is affordable.
- Metadynamics is attractive when the slow modes can be described by a manageable set of CVs and adaptive exploration is useful.
- Combining replica exchange with metadynamics can address both temperature trapping and CV barriers, but the bias history and replica-specific reduced potentials must be included in reweighting.

Neither method guarantees convergence from apparent mobility alone. Check reweighted target distributions, transitions, and independent runs.

## 8. Common misuse and diagnostics

| Misuse | Why it fails | Required check |
|---|---|---|
| Add temperature histograms and call the result a PMF | Each histogram has a different $e^{-\beta E}$ weighting | Use T-WHAM or MBAR at the desired target $T$. |
| Assign each frame to a replica's initial temperature | Replica identities move through temperature slots | Store and use the instantaneous slot label. |
| Ignore empty energy overlap | The target state's weights depend on unsampled tails | Plot energy distributions and MBAR overlap; report effective sample size. |
| Treat every saved frame as independent | Autocorrelation inflates nominal sample count | Estimate statistical inefficiency or block trajectories. |
| Infer convergence from swap acceptance alone | High exchange does not prove state-space round trips or basin mixing | Report per-replica round trips and basin transitions. |
| Reweight to a temperature beyond sampled support | Normalizer is extrapolated from absent configurations | Extend the ladder or report the target estimate as unsupported. |
| Pool data from different Hamiltonians with $u=\beta U$ only | State-dependent biases/parameters are omitted | Evaluate the full reduced potential for every sample and state. |

## 9. Failure modes

| Failure | Observable consequence |
|---|---|
| No round trips or no basin transitions | Replica samples remain stratified by initial conditions; uncertainties do not shrink as expected. |
| Temperature ceiling distorts interface chemistry | Reweighted low-temperature statistics may be formally weighted but poorly sampled or physically irrelevant to the desired path. |
| State labels are lost | Histogram counts are assigned to the wrong $\beta_k$ and WHAM/MBAR estimates are invalid. |
| Weak energy overlap | MBAR weights concentrate on a few configurations; T-WHAM has unsupported energy bins. |
| Coarse bins | PMF features shift with energy or coordinate bin size. |
| Changing ensemble across replicas | A common canonical model is broken, for example by inconsistent constraints or Hamiltonians. |
| Slow coordinate not temperature-accelerated | Exchange occurs but the relevant coordinate remains trapped; use CV biasing or a different coordinate. |

## 10. Checklist

- [ ] Temperature ladder, potential, constraints, thermostat, and exchange interval documented
- [ ] Frames carry instantaneous temperature-slot labels and consistent energies/CVs
- [ ] Equilibration excluded; effective sample sizes account for autocorrelation
- [ ] Round trips and transitions between relevant basins reported
- [ ] T-WHAM bin measures or MBAR reduced potentials are defined consistently
- [ ] Target temperature lies within sampled support; energy overlap and reweighting weights inspected
- [ ] PMF normalized at the target temperature, with coordinate measure stated
- [ ] Histogram and trajectory block-size refinements leave the result within uncertainty
- [ ] Independent REMD runs or an umbrella/metadynamics comparison used where feasible

---

## Relation

- **[remd.md](remd.md)** / **[t_remd.md](t_remd.md)** —— 样本从哪来。
- **[reaction_coordinate_umbrella_wham.md](reaction_coordinate_umbrella_wham.md)** ——
  共用 WHAM/MBAR 估计器。
- **[free_energy_overview.md](free_energy_overview.md)** —— 定位。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
