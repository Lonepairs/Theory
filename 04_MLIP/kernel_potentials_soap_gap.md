# Kernel Potentials: SOAP, GAP, and Gaussian Process Regression

## 0. Read This First

A kernel potential is a **non-parametric** fit. It does not learn a fixed network;
it stores a set of representative atomic environments and predicts a new
environment by its similarity to them.

GAP (Gaussian approximation potential) is the combination of three choices:

1. **SOAP descriptor** — a rotation- and permutation-invariant representation of
   the neighbour density around each atom.
2. **Gaussian process regression** — the local energy is a Gaussian process whose
   covariance is the SOAP kernel.
3. **Sparse representation** — a small, representative subset of environments is
   retained, so the fit remains tractable.

$$
\boxed{\;
E=\sum_i \epsilon_i,\qquad
\epsilon_i\sim\mathcal{GP}\bigl(0,k(\mathcal X_i,\mathcal X_{i'})\bigr),
\qquad
\hat\epsilon_*=\mathbf k_*^{\mathsf T}(K+\sigma_n^2 I)^{-1}\mathbf y
\;}
$$

The main attraction is data efficiency and an explicit posterior variance. The
main cost is cubic linear algebra in the number of representative environments,
and the main risk is mistaking a similarity-based variance for a calibrated
error bar.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathcal X_i$ | local environment of atom $i$ |
| $\rho_i(\mathbf r)$ | smoothed neighbour density around atom $i$ |
| $f_c(r)$ | smooth cutoff function |
| $g(\mathbf r)$ | smoothing kernel (usually a Gaussian) |
| $R_n(r)$ | radial basis function |
| $Y_{lm}(\hat{\mathbf r})$ | spherical harmonic |
| $c_{nlm}^{Z}$ | SOAP expansion coefficient for species $Z$ |
| $p_{nn'l}^{ZZ'}$ | SOAP power-spectrum component |
| $k(\mathcal X,\mathcal X')$ | kernel (similarity) between two environments |
| $\zeta$ | kernel exponent controlling body order |
| $\sigma_n^2$ | observation noise variance |
| $K$ | kernel matrix between training environments |
| $\mathbf k_*$ | kernel vector between a test environment and the training set |
| $\boldsymbol\alpha$ | fitted kernel coefficients |
| $M$ | number of sparse representative environments |
| $N$ | number of training configurations |
| $\epsilon_i$ | local (atomic) energy |
| $E$ | total energy |
| $\mathbf F_i$ | force on atom $i$ |
| $\boldsymbol\sigma$ | stress |

## 2. The SOAP descriptor

The starting point is a smooth density of neighbours around atom $i$,

$$
\rho_i(\mathbf r)=\sum_{j\ne i} f_c(r_{ij})\,g(\mathbf r-\mathbf r_{ij}),
$$

where the sum runs over neighbours within the cutoff and $g$ is normally a
Gaussian. The density is expanded in a radial basis and spherical harmonics,

$$
\rho_i(\mathbf r)=\sum_{nlm} c_{nlm}^{Z}\,R_n(r)\,Y_{lm}(\hat{\mathbf r}),
$$

with species channels $Z$ kept separate. The **power spectrum** is the
rotation-invariant contraction

$$
p_{nn'l}^{ZZ'}=\sum_{m} c_{nlm}^{Z*}\,c_{n'lm}^{Z'} .
$$

It is invariant under rotations because the magnetic index is contracted, and
under permutations because the neighbour sum is unordered. It is not a complete
description at finite $n,l$, but it becomes complete as the radial and angular
bases are enlarged.

The SOAP kernel compares two environments through their normalized power
spectra,

$$
k(\mathcal X,\mathcal X')
=\sigma^2
\left(
\frac{\mathbf p\cdot\mathbf p'}
{\sqrt{(\mathbf p\cdot\mathbf p)(\mathbf p'\cdot\mathbf p')}}
\right)^{\zeta},
$$

where $\mathbf p$ collects the $p_{nn'l}^{ZZ'}$ components. The exponent $\zeta$
controls how strongly angular correlations are weighted; $\zeta=1$ is the
standard power-spectrum kernel, and larger values sharpen the similarity.

**Body order.** The power spectrum is quadratic in the density, so it contains
pairwise angular correlations of neighbours — body order three once the centre
is counted. Raising the kernel to $\zeta$ multiplies such factors and increases
the effective body order. This is the same hierarchy that appears in ACE and
bispectrum constructions, expressed as a kernel rather than an explicit basis.

## 3. Gaussian process regression

For a local-energy model,

$$
E(\{\mathbf R\})=\sum_i \epsilon(\mathcal X_i),
$$

place a Gaussian process prior on the local energy function,

$$
\epsilon(\mathcal X)\sim\mathcal{GP}\bigl(0,k(\mathcal X,\mathcal X')\bigr).
$$

Given training local energies $\mathbf y$ (or total energies and their
derivatives), the posterior mean at a test environment is

$$
\hat\epsilon_*=\mathbf k_*^{\mathsf T}\boldsymbol\alpha,
\qquad
\boldsymbol\alpha=(K+\sigma_n^2 I)^{-1}\mathbf y,
$$

and the posterior variance is

$$
\mathrm{Var}[\epsilon_*]
=k(\mathcal X_*,\mathcal X_*)
-\mathbf k_*^{\mathsf T}(K+\sigma_n^2 I)^{-1}\mathbf k_* .
$$

Forces and stresses are derivatives of the energy with respect to positions and
strain. Because differentiation is linear, the same Gaussian process yields
predictive means and variances for forces and stress; this is why GAP can be
trained on energies, forces, and stresses within one probabilistic model.

**Sparsification.** Solving the dense system costs $O(N^3)$ and storing the full
kernel costs $O(N^2)$. GAP therefore selects a sparse set of $M\ll N$
representative environments — by farthest-point sampling, CUR, or a related
selection rule — and fits coefficients on that subset. Prediction then costs
$O(M)$ per environment and training $O(NM^2+M^3)$.

**Hyperparameters.** The kernel amplitude $\sigma^2$, length scales, radial and
angular cutoffs, the exponent $\zeta$, and the noise variance are usually chosen
by maximizing the marginal likelihood, with separate noise models for energies,
forces, and stresses. These hyperparameters are part of the model and must be
reported.

## 4. What GAP adds beyond SOAP

SOAP is a descriptor; GAP is a regression framework. The distinction matters:

| Component | Role |
|---|---|
| SOAP | maps a local environment to an invariant vector |
| kernel | defines similarity between environments |
| GP prior | defines the space of smooth energy functions |
| sparse set | makes the fit tractable |
| derivative likelihood | uses forces and stress as observations |

A SOAP descriptor can also be used with a neural network or a linear model. GAP
specifically means the Gaussian-process route. Its practical advantages are:

- **Small-data regime.** A few thousand representative environments can already
  give a useful potential when the chemistry is not too diverse.
- **Uncertainty.** The posterior variance provides a cheap extrapolation signal.
- **Interpretability.** The fit is linear in the kernel coefficients, and the
  sparse set shows which environments control the prediction.
- **Derivative consistency.** Forces and stresses come from differentiating the
  same energy model.

Its practical disadvantages are:

- cubic scaling in the sparse-set size;
- kernel and hyperparameter engineering;
- memory and linear-algebra cost for large and diverse datasets;
- a posterior variance that measures similarity to the sparse set, not truth.

## 5. Uncertainty: what the variance means

The GP variance is small near representative environments and grows away from
them. That is useful for active learning, but it is not a calibrated error bar:

- it can be small in a region that is represented by a chemically irrelevant
  environment;
- it depends on the kernel length scales and the noise model;
- it does not include reference-method error or missing physics;
- it can be overconfident when the sparse set is clustered.

Use it as a **relative** query signal, then validate with an independent set and
with physics-based checks (bond stretching, coordination changes, phase
stability). If absolute uncertainty is required, calibrate against a held-out
set or combine the GP with an ensemble.

## 6. Model structure

| Item | Content |
|---|---|
| State space | Atomic configurations; each atom is represented by a SOAP environment |
| Observable | Total energy as a sum of local energies; forces and stress by differentiation |
| Control parameters | Radial/angular cutoff, basis size, kernel exponent, sparse-set size, noise variances, hyperparameters |
| Approximation chain | Finite radial/angular basis; finite sparse set; GP prior; finite training data; kernel choice |
| Error terms | Descriptor truncation; sparse-set coverage; kernel mismatch; noise model; extrapolation; reference error |
| Failure criterion | Posterior variance collapses while validation error grows; forces inconsistent with energy; error concentrated in a chemistry class absent from the sparse set |

## 7. Failure modes

| Symptom | Likely cause | Check |
|---|---|---|
| Good training fit, poor test forces | sparse set covers energies but not force-relevant environments | force-residual analysis by environment class |
| Posterior variance small but error large | kernel similarity is misleading; sparse set clustered | plot error versus variance; held-out calibration |
| Prediction collapses for a new phase | descriptor/kernel hyperparameters tuned to one phase | test a deliberately different phase or coordination |
| Memory blows up | sparse set too large or kernel matrix dense | reduce $M$; use a subset-selection scheme; profile |
| Energy good, stress wrong | stress not in the likelihood or wrong sign convention | finite-difference strain test |
| Long-range electrostatics missing | SOAP is a local descriptor | test charged/ionic systems; add explicit long-range terms |
| Uncertainty never grows | noise variance too large or kernel too long | inspect length scales; cross-validate noise |

## 8. Checklist

- [ ] SOAP cutoff, radial basis, angular basis, and species channels recorded
- [ ] kernel form and exponent $\zeta$
- [ ] sparse-set size $M$ and selection method
- [ ] noise variances for energy, force, and stress
- [ ] hyperparameter optimization protocol
- [ ] energy, force, and stress errors on a held-out trajectory
- [ ] calibration plot: error versus posterior variance
- [ ] bond-stretch and phase-change tests
- [ ] long-range/charged-system check

---

## Relation

- **[mlip_family.md](mlip_family.md)** — the atom-centred and equivariant landscape
  in which GAP sits.
- **[embedded_atom_neural_network.md](embedded_atom_neural_network.md)** — a
  density-descriptor potential with a neural readout rather than a GP.
- **[equivariant_descriptors_spherical_harmonics.md](equivariant_descriptors_spherical_harmonics.md)**
  — the spherical-harmonic and ACE language behind SOAP.
- **[mlip_validation_active_learning.md](mlip_validation_active_learning.md)** —
  how to turn GP variance into a defensible query strategy.
- **[message_passing_neural_network.md](message_passing_neural_network.md)** —
  the learned-descriptor alternative to a fixed SOAP kernel.

## References

- A. P. Bartók, M. C. Payne, R. Kondor, and G. Csányi, *Gaussian approximation
  potentials: The accuracy of quantum mechanics, without the electrons*, Phys.
  Rev. Lett. **104**, 136403 (2010).
  [doi:10.1103/PhysRevLett.104.136403](https://doi.org/10.1103/PhysRevLett.104.136403)
- A. P. Bartók, R. Kondor, and G. Csányi, *On representing chemical
  environments*, Phys. Rev. B **87**, 184115 (2013).
  [doi:10.1103/PhysRevB.87.184115](https://doi.org/10.1103/PhysRevB.87.184115)
- V. L. Deringer, A. P. Bartók, N. Bernstein, D. M. Wilkins, M. Ceriotti, and
  G. Csányi, *Gaussian process regression for materials and molecules*, Chem.
  Rev. **121**, 10073 (2021).
  [doi:10.1021/acs.chemrev.1c00022](https://doi.org/10.1021/acs.chemrev.1c00022)
- A. P. Bartók and G. Csányi, *Gaussian approximation potentials: A brief
  tutorial introduction*, Int. J. Quantum Chem. **115**, 1051 (2015).
  [doi:10.1002/qua.24927](https://doi.org/10.1002/qua.24927)
