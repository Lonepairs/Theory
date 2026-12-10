# Physically Informed Neural Network (PINN) Potentials

## 0. Read This First

A PINN potential does not map a local environment directly to an energy. It maps
the environment to the **parameters of a physics-based interatomic potential**,
and that potential computes the energy:

$$
\boxed{\;
\mathbf G_i
\;\xrightarrow{\ \mathrm{NN}\ }\;
\mathbf p_i
\;\xrightarrow{\ \text{bond-order potential}\ }\;
E_i,
\qquad
E=\sum_i E_i
\;}
$$

Here $\mathbf G_i$ is a rotationally invariant fingerprint of the neighbourhood
of atom $i$, and $\mathbf p_i$ is the parameter set of an analytical bond-order
potential (BOP) adapted to that environment. The BOP supplies the physics —
pair repulsion, bond order, angular dependence, screening — while the network
supplies the environment dependence. The motivation is transferability:
extrapolation is guided by a physically meaningful functional form instead of a
purely numerical fit.

The name is also used for *physics-informed neural networks* that solve PDEs.
That is a different method; this note is only about atomistic potentials.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf R_i$ | position of atom $i$ |
| $r_{ij}$ | distance between atoms $i$ and $j$ |
| $\theta_{ijk}$ | angle at atom $i$ between neighbours $j$ and $k$ |
| $\mathcal N(i)$ | neighbours of atom $i$ within the cutoff |
| $\mathbf G_i$ | local fingerprint vector of atom $i$ |
| $\mathbf p_i$ | BOP parameter vector predicted for atom $i$ |
| $\mathbf p^0$ | global BOP parameters fitted to the whole database |
| $\delta\mathbf p_i$ | local correction predicted by the network |
| $P_l$ | Legendre polynomial of order $l$ |
| $r_0,\sigma$ | centre and width of the Gaussian radial function |
| $l_{\max},n_{\max}$ | angular orders and radial centres retained |
| $K$ | fingerprint length, $K=l_{\max}n_{\max}$ in the original construction |
| $E_i$ | atomic energy |
| $N$ | number of configurations in the training set |
| $N_s$ | number of atoms in configuration $s$ |
| $N_a$ | total number of atoms across all configurations |
| $N_p$ | number of network weights |
| $m$ | number of local BOP parameters |
| $V_{\rm rep},V_{\rm bond}$ | schematic repulsive and bond-order attractive terms |
| $b_{ij}$ | bond order of the $i$–$j$ bond |

## 2. The problem PINN is built to solve

A purely mathematical ML potential fits a finite database well and then
interpolates or extrapolates with no physical constraint. Far from the training
set, its prediction can be arbitrary: a bond can dissociate to the wrong limit,
or a compressed configuration can produce an unphysically low energy.

A traditional potential has the opposite problem: it extrapolates sensibly
because its functional form encodes bonding physics, but it is not flexible
enough to reproduce a large DFT database at meV accuracy.

PINN combines the two. The key observation is that a physics-based potential can
be fitted to **one** configuration to high accuracy; what is missing is a rule
for choosing the parameters as the environment changes. The network learns that
rule:

$$
\mathbf G_i\ \longmapsto\ \mathbf p_i
\quad\text{such that}\quad
E_i\bigl(\{\mathbf R_j\},\mathbf p_i\bigr)\approx E_i^{\rm DFT}.
$$

In the improved formulation, the physics-based potential is fitted globally
first, giving $\mathbf p^0$, and the network only predicts local corrections:

$$
\mathbf p_i=\mathbf p^0+\delta\mathbf p_i(\mathbf G_i).
$$

Keeping $\delta\mathbf p_i$ small is a regularisation target, not an accident: it
keeps the model close to the physically sensible global potential.

## 3. The fingerprints

The original PINN construction uses rotationally invariant structural
parameters built from Legendre polynomials and Gaussian radial functions:

$$
g_i^{(l)}(r_0,\sigma)
=\sum_{\substack{j\ne i\\k\ne i}}
P_l\!\left(\cos\theta_{ijk}\right)
f(r_{ij};r_0,\sigma)\,f(r_{ik};r_0,\sigma),
$$

$$
f(r;r_0,\sigma)
=\frac{1}{r_0}\exp\!\left[-\frac{(r-r_0)^2}{\sigma^2}\right]f_c(r;1.5r_c,d).
$$

The fingerprint components are

$$
G_i^{k}=\sinh^{-1}\!\left[g_i^{(l)}(r_0^{(n)},\sigma^{(n)})\right],
$$

with $l\in\{0,\ldots,l_{\max}\}$ and a grid of radial centres $r_0^{(n)}$,
$n=1,\ldots,n_{\max}$. The $\sinh^{-1}$ compresses the wide dynamic range of the
raw sums.

The cutoff of the radial function extends to $1.5r_c$ so that neighbours just
outside the potential cutoff still contribute to the screening of bonds.

For the aluminium example in the original work: five Legendre orders and eight
radial centres give $K=40$ inputs, and the network was $40\times16\times16\times8$.

## 4. The bond-order potential

The BOP is the physics engine. Schematically, its atomic energy separates a
repulsive pair term from an attractive bond-order term:

$$
E_i=\underbrace{\sum_{j\ne i}V_{\rm rep}(r_{ij})}_{\text{core repulsion}}
-\underbrace{\sum_{j\ne i}V_{\rm bond}(r_{ij})\,b_{ij}^{1/2}}_{\text{bond-order attraction}} .
$$

The bond order $b_{ij}$ is not a constant: it decreases as the coordination of
the bond increases (more neighbours weaken each bond) and depends on the local
angular arrangement and on screening by intervening atoms. The full functional
form also contains a promotion-energy term. In the metallic limit it reduces to
an embedded-atom-like form; for covalent systems the angular and bond-order
terms remain active. That is why one functional family can cover metals,
covalent materials, and interfaces.

The parameters split into:

- **local parameters** (eight in the Al/Ta realisations): amplitudes, decay
  exponents, bond-order exponents, angular and screening parameters, adjusted
  per environment by the network;
- **global parameters**: cutoff radius $r_c$ and cutoff width $d$, fixed for the
  whole potential.

## 5. Training

The loss is an energy loss plus regularisation:

$$
\mathcal E
=\frac{1}{N}\sum_{s=1}^{N}
\left(\frac{E^{(s)}-E^{(s)}_{\rm DFT}}{N_s}\right)^2
+\tau_1\frac{1}{N_p}\sum_{\alpha}\left|W_\alpha\right|^2
+\tau_2\frac{1}{N_a m}\sum_{s,i}\sum_{n}\left|p_{i,n}-\overline p_n\right|^2
+\tau_3\frac{1}{N_a m}\sum_{s,i}\sum_{n}\left|p_{i,n}\right|^2 .
$$

The terms mean:

- the first term is the mean-square energy error per atom;
- $\tau_1$ keeps the network weights small;
- $\tau_2$ keeps the predicted parameters near their database averages;
- $\tau_3$ prevents the parameters from drifting outside physically reasonable
  ranges.

Because the energy is a composite function of the network output, the original
implementation optimises the network with a quasi-Newton method
(Davidon–Fletcher–Powell) and analytic chain-rule gradients, rather than plain
backpropagation. Training is restarted from several random initialisations
because the landscape has many local minima.

Reported results for Al: training RMSE about 2.6 meV/atom and validation errors of
a few meV/atom, with a database spanning a wide energy range. The potential was
then tested on lattice dynamics, thermal expansion, defect energies, melting,
liquid structure, surface tension, and crack nucleation — properties that were
not individually fitted.

## 6. Why the intermediate step helps

A feed-forward network can represent any function, so inserting a BOP between
the network and the energy does not reduce the achievable accuracy on the
training set. What changes is behaviour **off** the training set:

| Model | Interpolation | Extrapolation |
|---|---|---|
| Direct NN ($\mathbf G_i\to E_i$) | accurate | unconstrained |
| PINN ($\mathbf G_i\to\mathbf p_i\to E_i$) | accurate | guided by the BOP functional form |

If the predicted $\mathbf p_i$ is imperfect for an unseen environment, the BOP
still produces a physically meaningful energy curve. The network corrections
$\delta\mathbf p_i$ are deliberately kept small, so the global BOP dominates the
qualitative shape.

The cost is modest: the BOP evaluation adds a small overhead compared with the
network itself.

## 7. Model structure

| Item | Content |
|---|---|
| State space | Atomic configurations; local BOP parameters predicted per atom from a cutoff neighbourhood |
| Observable | Total energy and forces; forces by differentiating the composite energy |
| Control parameters | Fingerprint orders $l_{\max}$, radial grid, network width, regularisation weights $\tau_1,\tau_2,\tau_3$, BOP cutoffs |
| Approximation chain | Local fingerprint truncation; finite network; BOP functional form; finite training data; quasi-Newton optimisation to a local minimum |
| Error terms | Fingerprint truncation; network approximation; BOP model error; parameter non-identifiability; statistical error; extrapolation error |
| Failure criterion | Predicted BOP parameters leave their physical range; energies improve while forces or high-temperature behaviour worsen; transferability tests fail outside the fitted chemistry |

## 8. Failure modes

| Symptom | Likely cause | Check |
|---|---|---|
| Excellent fit, unphysical dissociation | network corrections dominate the BOP | inspect $\delta\mathbf p_i/\mathbf p^0$ magnitude; scan bond stretching |
| Training stalls | local minimum of the composite loss | multiple restarts; check regularisation weights |
| Fit improves but forces degrade | energy-only weighting; inconsistent derivatives | force MAE by configuration class |
| Poor transfer to another chemistry | BOP parameterisation tied to one bonding class | test a deliberately different phase or composition |
| Parameter drift over long MD | no bound on predicted parameters; extrapolation | monitor parameter ranges during the run |
| Slow training | quasi-Newton with analytic gradients over a composite model | expected; budget for restarts |

## 9. Checklist

- [ ] fingerprint definition, $l_{\max}$, radial grid, and $\sinh^{-1}$ scaling recorded
- [ ] BOP functional form and which parameters are local vs global
- [ ] $\mathbf p^0$ fitting protocol and magnitude of $\delta\mathbf p_i$
- [ ] loss weights $\tau_1,\tau_2,\tau_3$ and validation split
- [ ] training and validation RMSE per atom
- [ ] force errors, not only energy errors
- [ ] bond-stretch and dissociation scans
- [ ] at least one property test that was **not** in the training loss
- [ ] out-of-distribution chemistry or phase test

---

## Relation

- **[mlip_family.md](mlip_family.md)** — the direct atom-centred and equivariant
  architectures that PINN modifies.
- **[embedded_atom_neural_network.md](embedded_atom_neural_network.md)** — another
  physics-inspired design, but the physics enters through the descriptor rather
  than through the energy functional.
- **[permutation_invariant_polynomials.md](permutation_invariant_polynomials.md)**
  and **[fundamental_invariant_neural_network.md](fundamental_invariant_neural_network.md)**
  — global PES fits with exact permutation symmetry.
- **[cross_method_validation.md](../05_Validation/cross_method_validation.md)** —
  a PINN's physics-guided extrapolation still needs independent validation.

## References

- G. P. Purja Pun, R. Batra, R. Ramprasad, and Y. Mishin, *Physically informed
  artificial neural networks for atomistic modeling of materials*, Nat. Commun.
  **10**, 2339 (2019).
  [doi:10.1038/s41467-019-10343-5](https://doi.org/10.1038/s41467-019-10343-5)
- G. P. Purja Pun, V. Yamakov, J. Hickman, E. H. Glaessgen, and Y. Mishin,
  *Development of a general-purpose machine-learning interatomic potential for
  aluminum by the physically-informed neural network method*, Phys. Rev.
  Materials **4**, 113807 (2020).
  [doi:10.1103/PhysRevMaterials.4.113807](https://doi.org/10.1103/PhysRevMaterials.4.113807)
- M. Raissi, P. Perdikaris, and G. E. Karniadakis, *Physics-informed neural
  networks: A deep learning framework for solving forward and inverse problems
  involving nonlinear partial differential equations*, J. Comput. Phys. **378**,
  686 (2019).
  [doi:10.1016/j.jcp.2018.10.045](https://doi.org/10.1016/j.jcp.2018.10.045) —
  the unrelated method that shares the abbreviation.
