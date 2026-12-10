# Embedded Atom Neural Network (EANN)

## 0. Read This First

EANN is an atom-centred potential whose descriptor is a **density vector**, not
a hand-built list of symmetry functions. It borrows the central idea of the
embedded-atom method (EAM) — an atom's energy depends on the electron density
around it — and replaces the scalar density by a vector of Gaussian-type-orbital
(GTO) density components. A small atomic network maps that vector to an atomic
energy:

$$
\boxed{\;
E=\sum_i E_i,\qquad
E_i=\mathrm{NN}\bigl(\rho_i^{(L,\alpha,r_s)}\bigr),\qquad
\rho_i^{(L,\alpha,r_s)}
=\sum_{j\in\mathcal N(i)}c_j\,
\varphi^{\alpha,r_s}_{l_xl_yl_z}(\mathbf r_i-\mathbf r_j)
\;}
$$

where the descriptor actually fed to the network is the squared modulus
$|\rho_i^{(L,\alpha,r_s)}|^2$ for each orbital type.

The practical claim is efficiency: the descriptor is a **single sum over
neighbours**, yet it implicitly contains three-body angular information through
the $L>0$ orbitals. There is no explicit double loop over neighbour pairs as in
Behler–Parrinello angular symmetry functions.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf R_i$ | position of atom $i$ |
| $r_{ij}$ | distance between atoms $i$ and $j$ |
| $\mathcal N(i)$ | neighbours within cutoff $r_c$ |
| $\rho_i$ | embedded density at atom $i$ (scalar in EAM, vector in EANN) |
| $\rho_i^{(L,\alpha,r_s)}$ | one GTO density component of angular momentum $L$ |
| $\varphi$ | Gaussian-type orbital |
| $l_x,l_y,l_z$ | Cartesian angular-momentum components, $L=l_x+l_y+l_z$ |
| $\alpha$ | Gaussian width parameter |
| $r_s$ | radial centre of the GTO |
| $c_j$ | element-dependent orbital coefficient, learned |
| $f_c(r)$ | smooth cutoff function |
| $d_i$ | descriptor vector $|\rho_i|^2$ |
| $E_i$ | atomic energy |
| $F_i$ | EAM embedding function |
| $\phi(r_{ij})$ | EAM pair potential |

## 2. The EAM baseline and its limits

The embedded-atom method writes the total energy as

$$
E=\sum_i F_i(\rho_i)+\frac12\sum_i\sum_{j\ne i}\phi(r_{ij}),
\qquad
\rho_i=\sum_{j\ne i}\rho_j^{\rm atom}(r_{ij}),
$$

where $F_i$ is the embedding function and $\rho_i$ is the host electron density
at the site of atom $i$. EAM is fast and physically transparent, and it works
well for close-packed metals, but it has three structural limitations:

1. the density is a **scalar**, so all angular information is lost;
2. the embedding function is a fixed analytical form;
3. the pair term is pairwise additive.

EANN removes all three: the density becomes a vector of orbital-projected
components, the embedding function becomes a neural network, and the pair
repulsion is absorbed into the learned atomic energy.

## 3. The GTO density descriptor

The primitive is a Gaussian-type orbital centred at a neighbour,

$$
\varphi^{\alpha,r_s}_{l_xl_yl_z}(\mathbf r)
=x^{l_x}y^{l_y}z^{l_z}
\exp\!\left(-\alpha\left|\mathbf r-\mathbf r_s\right|^2\right),
\qquad
L=l_x+l_y+l_z,
$$

where $\mathbf r$ is the position of the embedded atom relative to the neighbour.
For each orbital type $(L,\alpha,r_s)$, the density component is the weighted sum
over neighbours,

$$
\rho_i^{(L,\alpha,r_s)}
=\sum_{j\in\mathcal N(i)}
c_j\,\varphi^{\alpha,r_s}_{l_xl_yl_z}(\mathbf r_i-\mathbf r_j)
\,f_c(r_{ij}),
$$

and the descriptor is its squared modulus, summed over the degenerate Cartesian
components of the same $L$:

$$
d_i^{(L,\alpha,r_s)}
=\left|\rho_i^{(L,\alpha,r_s)}\right|^2 .
$$

The vector $\mathbf d_i=\{d_i^{(L,\alpha,r_s)}\}$ is the input to the atomic
network.

**Typical size.** With $\alpha=0.2\ \text{Å}^{-2}$, radial centres on a 1 Å grid,
and $L=0,1,2$, the descriptor has 33 components. That is small compared with a
few hundred ACSF components for a comparable accuracy.

## 4. Why it is invariant, and where the angles hide

The descriptor is a squared modulus of a vector, so it is invariant under
rotations: a rotation mixes the Cartesian components of the GTO, but the sum of
squares is unchanged. It is invariant under translation because only relative
vectors appear. It is invariant under permutation of identical neighbours because
the neighbour sum is unordered.

Angular information is implicit. Expanding the square gives

$$
\left|\sum_j c_j\varphi_j\right|^2
=\sum_j c_j^2\left|\varphi_j\right|^2
+\sum_{j\ne k}c_jc_k\,\varphi_j\varphi_k .
$$

For $L>0$, the cross term contains a factor

$$
\left(\hat{\mathbf r}_{ij}\cdot\hat{\mathbf r}_{ik}\right)^{L}
=\cos^{L}\theta_{jik},
$$

so three-body (and higher) correlations appear without an explicit angular
descriptor. In the limit of all $L$, the expansion is complete; in practice the
series is truncated at $L=2$.

This places EANN in the same family as density-expansion descriptors (SOAP,
ACE): it is a one-particle basis of the neighbour density, squared to form
invariants. The distinguishing feature is the use of Cartesian GTOs and a single
neighbour sum.

## 5. Network and training

The atomic energy is a small feed-forward network applied to $\mathbf d_i$,

$$
E_i=\mathrm{NN}_\theta(\mathbf d_i),
\qquad
E=\sum_i E_i,
\qquad
\mathbf F_i=-\frac{\partial E}{\partial\mathbf R_i},
$$

with element-dependent coefficients $c_j$ and network weights trained jointly on
DFT energies and forces. Because the total energy is a sum of local terms, the
model is size-extensive and can be evaluated for systems much larger than the
training cells.

The reported architecture is deliberately small: two hidden layers (for example
40 and 60 neurons) and tens of descriptors. Training uses standard backpropagation
with automatic differentiation for forces.

Two hyperparameters control the descriptor:

- **maximum angular momentum** $L_{\max}$: $L=2$ is usually enough; increasing it
  adds components and cost.
- **radial grid**: the Gaussian centres $r_s$ must overlap enough to resolve the
  radial density. The spacing is tied to the width $\alpha$, and the original
  work found the recommended overlap range to be fairly forgiving.

## 6. Cost, data efficiency, and truncation

Published comparisons report that EANN reaches accuracy comparable to
Behler–Parrinello networks, DeepPot-SE, and SchNet on molecular and periodic
benchmarks, while using:

- fewer network parameters;
- far fewer training configurations in the reported tests;
- substantially faster descriptor evaluation than ACSF-based networks (about an
  order of magnitude in the original benchmarks).

The efficiency comes from avoiding the explicit pair loop in angular symmetry
functions. The cost per atom still scales with the number of neighbours and with
the number of orbital components.

The main approximation is the truncation in $L$ and in the radial grid. A
truncated density expansion is not complete: two environments that differ only in
high-order angular correlations can map to the same descriptor. The error shows
up as an irreducible fit residual, not as an obvious bug.

## 7. Model structure

| Item | Content |
|---|---|
| State space | Atomic configurations; each atom carries a GTO density vector from its cutoff neighbourhood |
| Observable | Total energy; forces by differentiation; size-extensive |
| Control parameters | $L_{\max}$, radial centres $r_s$, width $\alpha$, cutoff $r_c$, hidden widths, learned coefficients $c_j$ |
| Approximation chain | Finite $L$; finite radial grid; local cutoff; finite network; finite data; optimisation |
| Error terms | Descriptor truncation; cutoff/truncation error; network approximation; statistical error; extrapolation error |
| Failure criterion | Residual insensitive to $L$ or grid refinement; error grows with system size; forces inconsistent with energy; performance collapses outside the fitted chemistry |

## 8. Failure modes

| Symptom | Likely cause | Check |
|---|---|---|
| Large irreducible fit error | $L$ or radial grid too small | refine $L$, densify $r_s$; compare descriptor values on hard pairs |
| Poor radial resolution near a specific distance | Gaussian centres mis-spaced | inspect overlap of adjacent radial functions |
| Error grows with cell size | missing long-range physics; cutoff too small | test larger cutoff; check charged/ionic systems |
| Excellent fit, unstable MD | extrapolation or force inconsistency | NVE test; finite-difference force check |
| Different elements interfere | shared coefficients or insufficient species coverage | use element-resolved orbitals; add configurations |
| Slow evaluation | too many $L$ components or neighbours | profile descriptor cost; truncate $L$ |

## 9. Checklist

- [ ] $L_{\max}$, $\alpha$, $r_s$ grid, and cutoff recorded
- [ ] descriptor dimension and network widths
- [ ] coefficients $c_j$ and whether they are element-resolved
- [ ] energy and force MAE, split by element and configuration class
- [ ] descriptor convergence test with respect to $L$ and radial spacing
- [ ] force consistency (automatic differentiation vs finite differences)
- [ ] NVE energy-conservation test
- [ ] out-of-distribution chemistry or phase test
- [ ] system-size scaling test

---

## Relation

- **[mlip_family.md](mlip_family.md)** — atom-centred and equivariant architectures;
  EANN is the density-descriptor branch.
- **[physically_informed_neural_network.md](physically_informed_neural_network.md)**
  — physics enters through a bond-order functional instead of the descriptor.
- **[equivariant_descriptors_spherical_harmonics.md](equivariant_descriptors_spherical_harmonics.md)**
  — the same density-expansion logic with spherical harmonics and tensor
  coupling.
- **[mlip_validation_active_learning.md](mlip_validation_active_learning.md)** —
  how to test whether the descriptor is actually covering the deployed domain.

## References

- Y. Zhang, C. Hu, and B. Jiang, *Embedded atom neural network potentials:
  Efficient and accurate machine learning with a physically inspired
  representation*, J. Phys. Chem. Lett. **10**, 4962 (2019).
  [doi:10.1021/acs.jpclett.9b02037](https://doi.org/10.1021/acs.jpclett.9b02037)
- Y. Zhang and B. Jiang, *Physically motivated recursively embedded atom neural
  networks: Incorporating local completeness and nonlocality*, Phys. Rev. Lett.
  **127**, 156002 (2021).
  [doi:10.1103/PhysRevLett.127.156002](https://doi.org/10.1103/PhysRevLett.127.156002)
- M. S. Daw and M. I. Baskes, *Embedded-atom method: Derivation and application
  to impurities, surfaces, and other defects in metals*, Phys. Rev. B **29**,
  6443 (1984).
  [doi:10.1103/PhysRevB.29.6443](https://doi.org/10.1103/PhysRevB.29.6443)
- J. Behler and M. Parrinello, *Generalized neural-network representation of
  high-dimensional potential-energy surfaces*, Phys. Rev. Lett. **98**, 146401
  (2007).
  [doi:10.1103/PhysRevLett.98.146401](https://doi.org/10.1103/PhysRevLett.98.146401)
