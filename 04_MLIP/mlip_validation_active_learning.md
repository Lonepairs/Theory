# MLIP Validation and Active Learning for Interfaces

## 0. Read This First

An MLIP can have a small global MAE and still give the wrong water/metal mechanism. The reason is simple: the reported MAE averages over the configurations supplied to the metric, while the scientific observable depends on a smaller set of configurations such as compressed interface water, rare adsorption motifs, high-energy force directions, and the saddle region of a reaction path.

Let $x$ denote a nuclear configuration, $E(x)$ the reference DFT energy, and $\widehat E(x)$ the MLIP energy. A validation distribution $p_{\mathrm{val}}(x)$ gives a metric, but the downstream observable has its own distribution $p_{\mathrm{target}}(x)$. **Definition.** The relevant target-weighted force error is therefore

$$
\boxed{\mathcal E_{\mathrm{target}}=\mathbb E_{x\sim p_{\mathrm{target}}}\left[\|\widehat{\mathbf F}(x)-\mathbf F(x)\|\right],\qquad
\mathbf F(x)=-\nabla_x E(x)}
$$

The target distribution may be an AIMD ensemble from `aimd.md`, a NEB band from `neb.md`, an interface subset, or a high-energy tail. A random frame split can place nearly identical adjacent frames in both training and validation, making the metric look excellent through leakage. A useful active-learning loop is sampling, uncertainty or diversity selection, DFT labeling, retraining, and validation on held-out trajectories and configuration classes. Stop only when the target observables and diagnostics are stable under new selected configurations.

The architecture and locality choices described in `mlip_family.md` remain important, but validation determines whether that model is safe for the intended interface and barrier calculation. DFT labels must use a documented and converged physical model as described in `vasp_scf_paw.md` and `dft_model_validation.md`.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $x$ | Complete nuclear configuration, including cell if stress is fitted |
| $E(x),\mathbf F(x)$ | Reference DFT energy and force vector |
| $\widehat E(x),\widehat{\mathbf F}(x)$ | MLIP energy and force prediction |
| $p_{\mathrm{train}},p_{\mathrm{val}},p_{\mathrm{target}}$ | Training, validation, and downstream target distributions |
| $\mathcal C$ | Configuration class, such as bulk, interface, high-energy, or saddle-near |
| $\mathcal D$ | Descriptor vector used for distance or coverage analysis |
| $\sigma_E,\sigma_F$ | Ensemble standard deviations for energy and force predictions |
| $d_{\mathcal D}$ | Distance in a stated descriptor space |
| $N_{\mathrm{cfg}}$ | Number of labeled configurations |
| $\mathrm{MAE}_F$ | Mean absolute force error under a stated sampling measure |
| $E_a$ | Activation energy, $E_{\mathrm{saddle}}-E_{\mathrm{initial}}$ |
| $\delta E,\delta\mathbf F$ | Prediction errors $\widehat E-E$ and $\widehat{\mathbf F}-\mathbf F$ |
| $\Delta t$ | MD timestep |
| $H$ | Nuclear Hamiltonian $K+E$ for an NVE test |
| $\kappa$ | Calibration scale or reliability parameter for uncertainty estimates |

## 2. What a validation metric estimates

**Definition.** For a finite validation set $V=\{x_j\}_{j=1}^{N_V}$, the force MAE is

$$
\mathrm{MAE}_F(V)=\frac{1}{N_V}\sum_{j=1}^{N_V}\frac{1}{3N_j}\sum_{i=1}^{N_j}\sum_{\alpha\in\{x,y,z\}}
\left|\widehat F_{i\alpha}(x_j)-F_{i\alpha}(x_j)\right|.
$$

This is an empirical average under the sampling measure induced by $V$. It is not an identity for every configuration and it is not a bound on a barrier. If validation frames are correlated, the number of independent samples is smaller than $N_V$; the metric can have low variance while still failing on a withheld trajectory.

For configuration classes $\mathcal C_k$, report class-conditional errors:

$$
\mathrm{MAE}_F(\mathcal C_k)=\mathbb E\left[\|\widehat{\mathbf F}-\mathbf F\|_1/(3N)\mid x\in\mathcal C_k\right].
$$

**Approximation.** A weighted estimate

$$
\widehat{\mathcal E}_{\mathrm{target}}=\sum_k w_k\,\mathrm{MAE}_F(\mathcal C_k),\qquad \sum_k w_k=1,
$$

is useful only when the weights $w_k$ represent the intended downstream frequency or risk. Equal weighting of bulk and rare saddle configurations is a choice, not a theorem. State the weighting and the class definitions.

## 3. Why random frame splits leak information

Consider a trajectory $x(t)$ sampled every $\delta t$. **Approximation (smooth trajectory):**

$$
x(t+\delta t)=x(t)+\dot x(t)\delta t+O(\delta t^2).
$$

Therefore adjacent frames differ by $O(\delta t)$ and share the same local environment, chemical state, and often the same slow collective variables. A random frame split places correlated points in both train and validation. The model can interpolate this local path without learning the unseen trajectory or configuration class.

**Definition.** A grouped split assigns all frames from one trajectory, replica, geometry family, or configuration class to one partition. A valid interface test should hold out at least one trajectory or class that is absent from training, such as a temperature, surface defect, water coverage, compression range, or reaction branch.

The leakage mechanism can be expressed through conditional dependence. Let $Z$ identify a trajectory and let $X_t$ be a frame. Random splitting samples $X_t$ and $X_{t+1}$ with the same $Z$ in both partitions, so validation is conditionally close to training given $Z$. Grouped splitting tests performance for a new $Z$ or a new class. This is why a lower random-split MAE does not imply better transferability.

Use a fixed split manifest containing trajectory identifiers, configuration-class labels, and the date/model version. Never reconstruct the split after looking at validation errors.

## 4. OOD detection and uncertainty calibration

### 4.1 Ensemble variance

Train $M$ independently initialized or bootstrapped models. For an energy prediction, define

$$
\bar E(x)=\frac1M\sum_{m=1}^{M}\widehat E_m(x),\qquad
\sigma_E^2(x)=\frac1{M-1}\sum_{m=1}^{M}\left(\widehat E_m(x)-\bar E(x)\right)^2.
$$

For forces, compute the componentwise or norm-based analogue. **Approximation.** Large ensemble spread is evidence of epistemic disagreement under the chosen ensemble construction. It is not a proof of large true error; all models can share a blind spot or a biased DFT label.

### 4.2 Descriptor distance

Let $\mathcal D(x)$ be a fixed descriptor, such as a local environment embedding. A nearest-neighbor distance is

$$
d_{\mathcal D}(x)=\min_{y\in\mathcal T}\left\|\mathcal D(x)-\mathcal D(y)\right\|_2,
$$

where $\mathcal T$ is the training set or a representative coreset. Distances require feature scaling and a stated descriptor; changing either changes the threshold. A large distance means that the configuration is poorly covered in that descriptor, not that its energy must be wrong.

### 4.3 Calibration

Collect a calibration set with known DFT errors $e_j$ and predicted uncertainty $s_j$. A simple scale calibration chooses $\kappa$ so that the empirical coverage of intervals $|e_j|\leq\kappa s_j$ matches a stated level. For example, a 90 percent target requires roughly 90 percent coverage on a held-out calibration set. Check reliability by uncertainty bins: within each bin, compare mean predicted uncertainty with the observed RMS error.

Calibration is conditional on the data distribution and model family. It can fail under distribution shift, so combine uncertainty with descriptor distance and configuration-class labels. An uncertainty score is a trigger for DFT inspection, not permission to run uninspected long trajectories.

## 5. Designing DFT spot checks

DFT checks should be stratified by risk and diversity. Include ordinary interface frames, high-energy tail frames, compressed or close-contact frames, rare coordination or proton-transfer motifs, and configurations near the NEB saddle. Include several adjacent frames only when testing force smoothness; otherwise select separated frames so the check is not dominated by one trajectory segment.

The required count depends on the number of classes and the acceptable failure probability. As a practical design, reserve at least 5--10 configurations per important class for an initial audit, then add more until class-conditional error and uncertainty estimates stabilize. For a sparse saddle region, select by path arc length and local uncertainty rather than taking only the highest-energy frame. The count is a design parameter to justify, not a universal statistical constant.

For a candidate set $S$, a diversity selection can maximize the minimum descriptor distance:

$$
x_{\mathrm{next}}=\arg\max_{x\in S\setminus A}\min_{y\in A}d_{\mathcal D}(x,y),
$$

where $A$ is the already selected set. Add high-uncertainty points and chemically important points even when they are close in descriptor space. A pure uncertainty ranking can repeatedly select nearly identical outliers.

Interface and saddle labels are expensive for two reasons. Their configurations are rare in equilibrium sampling, and stretched or close-contact geometries can make SCF convergence slow. Use the same functional, PAW, spin, dispersion, and dipole settings across the label set. If a DFT label fails to converge, record the failure and its cause; silently dropping difficult points biases the training distribution toward easy configurations.

## 6. Active-learning loop and stopping rule

The active-learning loop is a sequence of explicit datasets and model versions:

1. **Sample:** run short MD, enhanced sampling, interface perturbations, and NEB-like path explorations with the current model.
2. **Score:** compute ensemble spread, descriptor distance, energy/force outlier scores, and configuration-class coverage.
3. **Select:** choose diverse high-risk points, including interface and saddle candidates.
4. **Label:** obtain converged DFT energies and forces using the validated physical model.
5. **Retrain:** append labels, preserve the grouped validation split, and record the model version and hyperparameters.
6. **Revalidate:** evaluate held-out trajectories, class-conditional force errors, OOD calibration, NVE stability, and downstream observables.

Let $r$ index active-learning rounds. A reasonable stopping condition is reached only when all stated target classes satisfy their force and energy tolerances, uncertainty coverage is calibrated on held-out data, NVE drift is below a stated limit, and the downstream observable changes by less than its uncertainty after adding a new selected batch. Symbolically, for a target observable $Q$,

$$
|Q_{r+1}-Q_r|<\delta Q_{\mathrm{target}}
$$

must hold together with the validation and stability criteria. A low global MAE alone is not a stopping rule. Continue sampling if new trajectories produce high uncertainty, new descriptor regions, class-specific force failures, or a changed barrier.

## 7. How errors propagate to barriers and dynamics

### 7.1 Energy differences

For a barrier $E_a=E_s-E_i$, the predicted error is the identity

$$
\delta E_a=\widehat E_a-E_a=\delta E_s-\delta E_i.
$$

The triangle inequality gives $|\delta E_a|\leq|\delta E_s|+|\delta E_i|$. Correlated endpoint and saddle errors may cancel, but this cancellation is not guaranteed. A low global energy MAE can therefore coexist with a bad barrier if the saddle error is concentrated in a rare region.

### 7.2 Force errors and the path

Along a differentiable reaction coordinate $s$ with path $\mathbf R(s)$, the energy error changes by

$$
\frac{d}{ds}\delta E(\mathbf R(s))=\nabla_{\mathbf R}\delta E\cdot\frac{d\mathbf R}{ds}=-\delta\mathbf F\cdot\frac{d\mathbf R}{ds}.
$$

If the path is parameterized by arc length, $\|d\mathbf R/ds\|=1$, and integration gives

$$
|\delta E(s_2)-\delta E(s_1)|\leq\int_{s_1}^{s_2}\|\delta\mathbf F(s)\|\,ds.
$$

This bound explains why force accuracy matters for NEB geometry and barriers: force error changes slopes, moves the saddle, and accumulates along the path. The `neb.md` workflow should therefore validate force errors near the saddle, not only endpoint energies.

### 7.3 NVE energy conservation

**Identity (exact conservative dynamics).** For $H=K+E$ and forces that satisfy $\mathbf F_i=-\nabla_i E$,

$$
\frac{dH}{dt}=\sum_i\left(\nabla_i E\cdot\dot{\mathbf R}_i+\frac{\mathbf P_i}{M_i}\cdot\dot{\mathbf P}_i\right)=0
$$

when $\dot{\mathbf P}_i=-\nabla_i E$. An energy-conserving MLIP must provide forces that are derivatives of the same reported energy and must be integrated with a sufficiently small $\Delta t$. NVE drift is therefore a consistency check for energy-force differentiability, timestep, cutoff smoothness, and numerical precision. It is not a substitute for DFT spot checks: a biased but smooth potential can conserve its own wrong energy.

Run short NVE tests from interface, bulk-water, and high-energy initial states. Compare drift against a timestep-refined run and inspect whether drift correlates with descriptor distance or uncertainty.

## 8. Reporting the validation evidence

Report the model name and exact version or commit, architecture, cutoff, species, training loss weights, and whether energy, forces, and stress share one differentiable function. Describe training-set composition by trajectory and configuration class, including interface coverage, high-energy tails, and saddle-near points.

Report validation splits by trajectory or class, the number of independent trajectories, and class-conditional energy and force MAE. Include maximum or high-quantile force errors for rare classes, not only a mean. State the OOD detector, calibration protocol, thresholds, and the number and composition of DFT spot checks.

For downstream work, report model uncertainty and sensitivity for adsorption energies, density profiles, and NEB barriers. Include NVE drift, timestep, system size, and the `aimd.md` ensemble and sampling details. A model version is part of the scientific result: retraining changes the potential and can change the reported mechanism.

## 9. Model structure

| Item | Content |
|---|---|
| State space | Nuclear configurations, species, cells, and local environments represented by the MLIP; validation also includes trajectories, NEB paths, and configuration classes. |
| Observable | Energy, forces, stress, NVE drift, OOD scores, class-conditional errors, adsorption quantities, and barriers on the target configurations. |
| Control parameters | Architecture and cutoff, training data and grouped split, loss weights, ensemble size, descriptor, uncertainty thresholds, DFT spot-check budget, timestep, and active-learning stopping tolerances. |
| Approximation chain | Local/finite representation (discards interactions outside the cutoff); finite training distribution (discards unobserved configurations); fitted energy surface (discards exact DFT physics and any representation not expressible by the model); approximate uncertainty model (discards failure modes not represented by the ensemble or descriptor); finite DFT spot checks (discards untested target configurations); finite MD/NEB sampling and integration (discards unsampled paths and the continuous-time limit). |
| Error terms | Representation and cutoff error, DFT label/model error, statistical fit error, extrapolation error, force-energy inconsistency, timestep error, and finite-sampling error. |
| Failure criterion | Held-out class errors exceed tolerance, OOD calibration fails, saddle/interface checks fail, NVE drift is excessive, or the target observable changes after a new active-learning batch. |

## 10. Failure modes

| Failure | Symptom | Diagnosis |
|---|---|---|
| Random frame leakage | very low validation MAE and poor new-trajectory results | rebuild splits by trajectory and configuration class |
| Missing saddle data | NEB path is smooth but barrier is wrong | DFT-check high-energy and saddle-near images |
| Missing interface motifs | bulk MAE is good, adsorption or layering is wrong | report interface-class force errors and add labels |
| Uncalibrated uncertainty | ensemble agrees on a large error | compare predicted spread with held-out residuals |
| Descriptor blind spot | low distance despite wrong chemistry | change descriptor and add chemically selected checks |
| Energy-only validation | barrier or dynamics fail | prioritize force MAE and NVE tests |
| DFT label inconsistency | apparent irreducible noise | audit functional, PAW, spin, dispersion, and dipole settings |
| Timestep/cutoff artifact | NVE drift depends on step or cutoff crossing | refine timestep and test smooth cutoff derivatives |
| Premature stopping | new batch changes target observable | continue active learning until the stopping rule is met |

## 11. Checklist

- [ ] Model version, architecture, cutoff, species, loss weights, and differentiability recorded
- [ ] Training data listed by trajectory and configuration class
- [ ] Validation split made by trajectory, replica, or held-out class; no random-frame leakage
- [ ] Force MAE and high-quantile errors reported for each important class
- [ ] Ensemble variance, descriptor distance, and uncertainty calibration evaluated
- [ ] DFT spot checks include ordinary interface, high-energy tail, rare motifs, and saddle-near configurations
- [ ] Spot-check count, selection rule, DFT convergence status, and failed labels recorded
- [ ] Active-learning rounds preserve a fixed grouped validation manifest
- [ ] Stopping rule checks target-observable stability, class errors, calibration, and NVE drift
- [ ] Barrier error assessed as a difference of endpoint and saddle errors; force errors emphasized
- [ ] NVE energy conservation tested at interface, bulk, and high-energy states with timestep refinement
- [ ] AIMD settings cross-checked against `aimd.md`; path settings cross-checked against `neb.md`
- [ ] DFT label model cross-checked against `vasp_scf_paw.md` and `dft_model_validation.md`
- [ ] Architecture and cutoff assumptions cross-checked against `mlip_family.md`

Verified: $$ pairs balanced, no nested $, all carets have a base.

---

## Relation

- **[mlip_family.md](mlip_family.md)** —— 先有家族再谈验证。
- **[kernel_potentials_soap_gap.md](kernel_potentials_soap_gap.md)** —— GP 方差作为主动学习的相对查询信号，以及它的校准陷阱。
- **[training_targets_and_loss.md](training_targets_and_loss.md)** —— 验证误差取决于目标定义、归一化和损失权重。
- **[message_passing_neural_network.md](message_passing_neural_network.md)** —— 图模型的过平滑、感受野和重建邻居表检查。
- **[cross_method_validation.md](../05_Validation/cross_method_validation.md)** —— 主动学习选出的样本如何
  构成交叉验证的基准。
- **[dft_model_validation.md](../05_Validation/dft_model_validation.md)** —— 参考数据的误差会原样传下去。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
