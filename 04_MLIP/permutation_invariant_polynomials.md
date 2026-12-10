# Permutationally Invariant Polynomials (PIPs)

## 0. Read This First

A PIP fit is a **global** potential-energy surface: one polynomial in the
interatomic distances of a whole molecule or cluster, with coefficients obtained
by linear least squares from ab initio energies (and optionally gradients).

The symmetry bookkeeping is the whole point:

- **Translation and rotation** are removed by using only internuclear distances
  $r_{ij}$.
- **Permutation** of identical nuclei is the hard part. The energy must satisfy
  $V(\ldots,r_{ij},\ldots)=V(\ldots,r_{\pi(i)\pi(j)},\ldots)$ for every
  permutation $\pi$ of like atoms.

A PIP basis solves the second problem exactly: every basis function is a
polynomial that is invariant under the product of symmetric groups of the
identical species. Fitting is then an ordinary linear problem,

$$
\boxed{\;
V(y)=\sum_{\alpha=1}^{n_p} c_\alpha\,p_\alpha(y),
\qquad
y_{ij}=\exp\!\left(-\frac{r_{ij}}{\lambda}\right),
\qquad
p_\alpha(g\cdot y)=p_\alpha(y)\ \ \forall g\in G
\;}
$$

The same invariant polynomials can also be used as the input layer of a neural
network (PIP-NN), which trades linear interpretability for a smaller residual
error.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $N$ | number of nuclei |
| $r_{ij}$ | internuclear distance |
| $y_{ij}$ | transformed distance (usually a Morse variable $e^{-r_{ij}/\lambda}$) |
| $\lambda$ | Morse range parameter (length) |
| $m=N(N-1)/2$ | number of distance variables |
| $G$ | permutation group $S_{n_1}\times\cdots\times S_{n_K}$ of identical species |
| $\mathbb R[y]$ | polynomial ring in the $m$ distance variables |
| $\mathbb R[y]^G$ | subring of $G$-invariant polynomials |
| $p_i$ | primary invariants (algebraically independent) |
| $q_\alpha$ | secondary invariants (finite module generators) |
| $p_\alpha$ | generic PIP basis function |
| $c_\alpha$ | linear fitting coefficients |
| $M$ | maximum total polynomial degree |
| $n_p$ | number of basis functions retained |
| $V$ | potential energy |
| $E^{(s)}$ | reference energy of configuration $s$ |
| $\mathbf F_i$ | force on atom $i$ |
| $r_c$ | cutoff radius when PIPs are used in a body-order expansion |

## 2. Why permutation invariance is the hard symmetry

Removing translations and rotations is standard: place the centre of mass at the
origin, or work directly with the $m$ distances. Distances are invariant under
the Euclidean group by construction, so no fitting constraint is needed for
those symmetries.

What remains is the relabelling of identical nuclei. For $K$ species with
counts $n_1,\ldots,n_K$,

$$
G=S_{n_1}\times S_{n_2}\times\cdots\times S_{n_K},
\qquad
|G|=\prod_{\alpha=1}^{K} n_\alpha! .
$$

A potential fitted without this constraint can assign different energies to two
geometries that differ only by exchanging two hydrogens. Symmetrising after the
fact is not enough: the model must be invariant **by construction**, otherwise
the error reappears wherever the training set is thin.

Two standard strategies exist:

| Strategy | How symmetry enters | Cost |
|---|---|---|
| Symmetrised basis (PIP) | every basis function is invariant | basis grows combinatorially with $N$ and degree |
| Symmetry functions / atom-centred descriptors | invariant scalars per atom | local, size-extensive, but a different model class |

PIPs belong to the first row: they describe the **whole molecule at once**.

## 3. The invariant ring

Let $R=\mathbb R[y_1,\ldots,y_m]$ be the polynomial ring in the distance
variables. The invariant polynomials form the subring

$$
R^G=\{f\in R:\ g\cdot f=f\ \text{for all }g\in G\}.
$$

A classical theorem of invariant theory (Noether) says $R^G$ is finitely
generated: there exist finitely many homogeneous polynomials
$\theta_1,\ldots,\theta_s$ such that every invariant is a polynomial in them.

One convenient presentation is the **Hironaka decomposition**

$$
R^G=\bigoplus_{\alpha=1}^{s} q_\alpha(y)\,\mathbb R[p_1,\ldots,p_m],
$$

where

- $p_1,\ldots,p_m$ are **primary invariants**: algebraically independent, and
  there are exactly $m$ of them;
- $q_1=1,q_2,\ldots,q_s$ are **secondary invariants**: a finite set of module
  generators over $\mathbb R[p]$.

The degrees are counted by the Hilbert series

$$
H(t)=\sum_{d\ge 0}\dim (R^G)_d\,t^d
=\frac{\sum_{\alpha=1}^{s} t^{\deg q_\alpha}}
       {\prod_{i=1}^{m}\left(1-t^{\deg p_i}\right)} .
$$

This is not decoration: $H(t)$ tells you how many independent invariants exist
at each degree, hence how large a complete basis is before you truncate.

**Smallest example.** For a triatomic $A_2B$ with distances
$y_{12}$ (A–A), $y_{13}$ and $y_{23}$ (A–B), swapping the two A atoms sends
$y_{13}\leftrightarrow y_{23}$ and leaves $y_{12}$ fixed. The ring is generated
by

$$
p_1=y_{12},\qquad p_2=y_{13}+y_{23},\qquad p_3=y_{13}y_{23},
$$

and these three are algebraically independent: the invariant ring is a free
polynomial ring in them. Larger molecules are where relations and secondary
invariants first appear.

## 4. Monomial symmetrization

The pedestrian construction of a PIP basis starts from monomials. Write

$$
m_{\mathbf a}(y)=\prod_{i<j} y_{ij}^{a_{ij}},
\qquad
\mathbf a=(a_{ij})\in\mathbb N^{m},
\qquad
|\mathbf a|=\sum_{i<j}a_{ij}.
$$

Apply the group average (symmetriser)

$$
\mathcal S[m_{\mathbf a}](y)
=\frac{1}{|G|}\sum_{g\in G}(g\cdot m_{\mathbf a})(y)
=\frac{1}{|G|}\sum_{g\in G}\prod_{i<j} y_{\pi_g(i)\pi_g(j)}^{a_{ij}} .
$$

Each $\mathcal S[m_{\mathbf a}]$ is invariant by construction. Collecting all
monomials up to total degree $M$ gives a spanning set of the degree-$\le M$
invariants.

Two practical points:

1. **Redundancy.** Different monomials can symmetrise to the same invariant, and
   invariants of different monomials can be linearly dependent. A raw
   monomial-symmetrisation basis is therefore overcomplete. Prune it by
   linear algebra (QR with column pivoting or SVD on the evaluation matrix) at
   each degree. The Hironaka construction avoids most of this by design.
2. **Variable choice.** Morse variables
   $y_{ij}=\exp(-r_{ij}/\lambda)$ are bounded, $0<y_{ij}\le 1$, and vanish as
   $r_{ij}\to\infty$. This gives the correct dissociation limit for a polynomial
   and keeps the fit numerically well behaved. Raw distances $r_{ij}$ diverge
   and produce polynomials that grow without bound; inverse distances
   $1/r_{ij}$ are an alternative but have a singularity at $r_{ij}=0$.

A small illustration for $A_2B$: the monomial $y_{13}^{a}y_{23}^{b}$ is invariant
only when $a=b$; symmetrising gives $y_{13}^{a}y_{23}^{b}+y_{23}^{a}y_{13}^{b}$,
which reduces to $y_{13}^{a}y_{23}^{a}$ when $a=b$. The independent invariants
are exactly the ones counted in Section 3.

## 5. Linear fitting, forces, and body order

With a pruned basis $\{p_\alpha\}_{\alpha=1}^{n_p}$, fitting energies is

$$
\min_{\mathbf c}\ \sum_{s=1}^{N_{\rm data}}
\left(\sum_{\alpha=1}^{n_p}c_\alpha p_\alpha(y^{(s)})-E^{(s)}\right)^2
+\lambda_{\rm reg}\sum_\alpha w_\alpha c_\alpha^2 .
$$

Forces add rows obtained from the chain rule,

$$
\mathbf F_i^{(s)}
=-\frac{\partial V}{\partial \mathbf R_i}
=-\sum_\alpha c_\alpha\frac{\partial p_\alpha}{\partial \mathbf R_i},
$$

and are usually essential: a fit to energies alone can be accurate in energy but
poor in the regions visited by dynamics.

Practical issues:

- **Conditioning.** The design matrix can be severely ill-conditioned. Center
  and scale invariants, monitor the condition number, and regularise.
- **Extrapolation.** High-degree polynomials can oscillate outside the training
  range. Morse variables bound the inputs, but they do not bound the polynomial.
- **Body-order decomposition (aPIPs).** For condensed-phase or larger systems,
  the energy is split into 2-body, 3-body, … terms, each with its own cutoff and
  its own (smaller) PIP basis. This is the atomic-PIP construction; it restores
  size extensibility and locality at the cost of reintroducing a truncation
  error in body order.

## 6. PIP-NN: polynomials as network inputs

Instead of fitting a linear combination, use a set of low-order PIPs as the input
vector of a feed-forward neural network:

$$
V(y)=\mathrm{NN}\bigl(p_1(y),\ldots,p_{n_p}(y)\bigr).
$$

The permutation symmetry is still exact, because the input vector is invariant;
the network supplies the nonlinear flexibility. Two consequences:

- the fit can reach much smaller errors at the same polynomial order;
- the input dimension is the new bottleneck, and completeness matters: for
  systems with more than three atoms the input set must contain both primary and
  secondary invariants, not just a few low-order combinations.

PIP-NN was demonstrated on reactive systems with up to about eight atoms; beyond
that the number of required invariants grows quickly.

## 7. Model structure

| Item | Content |
|---|---|
| State space | A single molecular stoichiometry; configurations modulo translation, rotation, and permutation of identical nuclei |
| Observable | Total energy of the molecule/cluster; forces by differentiation |
| Control parameters | Maximum degree $M$, Morse range $\lambda$, cutoff (for aPIPs), regularisation weights, basis pruning threshold |
| Approximation chain | Finite polynomial degree; truncated invariant basis; linear (or NN) fit to finite ab initio data; gradients fitted or derived |
| Error terms | Basis truncation; incompleteness of the invariant set; ill-conditioning; extrapolation outside the sampled geometries; reference electronic-structure error |
| Failure criterion | Two distinct geometries map to the same descriptor; fit residual stays large after adding degree; forces disagree with finite differences; energy blows up at stretched bonds |

## 8. Failure modes

| Symptom | Likely cause | Check |
|---|---|---|
| Large residual that refuses to decrease with degree | incomplete invariant basis; missing secondary invariants | compare descriptor values for a pair of geometrically distinct configurations |
| Perfect training fit, unstable MD | high-degree polynomial extrapolation; unregularised coefficients | scan a bond stretch and plot $V$; inspect coefficient magnitudes |
| Rank-deficient normal equations | redundant monomial-symmetrised basis | SVD of the design matrix; count singular values above tolerance |
| Energies good, forces bad | energy-only fit; insufficient force rows | force MAE by configuration class |
| Model does not transfer to a larger cluster | global descriptor, one stoichiometry per fit | this is expected; use an atom-centred or body-order model |

## 9. Checklist

- [ ] stoichiometry and permutation group recorded
- [ ] variable type ($e^{-r/\lambda}$, $1/r$, …) and $\lambda$ recorded
- [ ] maximum degree $M$ and number of retained invariants $n_p$
- [ ] basis completeness checked at each degree (Hilbert-series count or rank test)
- [ ] design-matrix condition number and regularisation weights
- [ ] energy and force MAE, split by geometry class
- [ ] bond-stretch / dissociation scan: does $V$ stay bounded?
- [ ] out-of-sample test on a withheld configuration class

---

## Relation

- **[mlip_family.md](mlip_family.md)** — atom-centred and equivariant MLIPs; PIPs
  are the global-descriptor alternative.
- **[fundamental_invariant_neural_network.md](fundamental_invariant_neural_network.md)**
  — the minimal-generator version of the same idea.
- **[equivariant_descriptors_spherical_harmonics.md](equivariant_descriptors_spherical_harmonics.md)**
  — a different route to permutation-invariant many-body descriptors.

## References

- B. J. Braams and J. M. Bowman, *Permutationally invariant potential energy
  surfaces in high dimensionality*, Int. Rev. Phys. Chem. **28**, 577 (2009).
  [doi:10.1080/01442350903234923](https://doi.org/10.1080/01442350903234923)
- B. Jiang and H. Guo, *Permutation invariant polynomial neural network approach
  to fitting potential energy surfaces*, J. Chem. Phys. **139**, 054112 (2013).
  [doi:10.1063/1.4817187](https://doi.org/10.1063/1.4817187)
- J. Li, B. Jiang, and H. Guo, *… II. Four-atom systems*, J. Chem. Phys.
  **139**, 204103 (2013).
  [doi:10.1063/1.4832697](https://doi.org/10.1063/1.4832697)
- C. van der Oord, G. Dusson, G. Csányi, and C. Ortner, *Regularised atomic
  body-ordered permutation-invariant polynomials for the construction of
  interatomic potentials*, Mach. Learn.: Sci. Technol. **1**, 015004 (2020).
  [doi:10.1088/2632-2153/ab527c](https://doi.org/10.1088/2632-2153/ab527c)
