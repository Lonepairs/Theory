# Machine-Learned Interatomic Potentials: DPA and MACE

## 0. Read This First

An MLIP replaces the DFT energy functional $V(\{\mathbf R\})$ with a fitted function that is fast to evaluate.

Every serious architecture solves the same three problems:

1. **Locality** — make the energy a sum of atomic contributions, each depending only on a neighbourhood within a cutoff. This gives $O(N)$ scaling and transferability.
2. **Symmetry** — enforce rotation, translation, and permutation invariance by construction, not by data augmentation.
3. **Many-body richness** — allow the neighbourhood description to encode angles, dihedrals, and higher correlations, not just pair distances.

MACE and DPA differ mainly in **how they build the many-body description**, not in the overall three-layer logic.

$$
\boxed{\;
E=\sum_i E_i\bigl(\{\mathbf R_j\}_{j\in\mathcal N(i)}\bigr),
\qquad
\mathbf F_i=-\frac{\partial E}{\partial \mathbf R_i}
\;}
$$

Forces come from differentiating the summed energy, so energy and force consistency is automatic — provided the implementation differentiates the same function it reports.

---

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf R_i$ | position of atom $i$ |
| $\mathcal N(i)$ | neighbours within cutoff $r_c$ |
| $r_{ij}$, $\hat{\mathbf r}_{ij}$ | distance and unit vector between $i,j$ |
| $Z_i$ | atomic species of atom $i$ |
| $\mathbf h_i$ | learned feature (embedding) of atom $i$ |
| $\ell$ | angular momentum channel in equivariant models |
| $E_i$ | atomic energy contribution |
| $\boldsymbol\sigma$ | stress, from the virial |
| $r_c$ | Neighbour cutoff radius |
| $R_n(r)$, $f_{\rm cut}(r)$ | Radial basis function $n$ and smooth cutoff envelope |
| $Y_{\ell m}$ | Spherical harmonic edge basis function |
| $c,c_1,n,t$ | Feature-channel, radial-basis, and layer indices |
| $m,M$ | Magnetic quantum numbers for input and coupled angular channels |
| $W$, $C^{LM}_{\ell_1m_1,\ell_2m_2}$ | Learned radial/species weight and Clebsch-Gordan coefficient |
| $\nu$ | Correlation order, the number of tensor-product factors in the schematic expansion |
| $\phi_2,\phi_3,\epsilon_1,\theta_{jik}$ | Pair, three-body, one-body energy terms and neighbor angle used in the cluster expansion |

---

## 2. Model structure

| Item | Content |
|---|---|
| State space | Atomic configurations $\{\mathbf R_i,Z_i\}$ modulo translation, rotation and permutation of identical species; each atom carries a learned feature vector $\mathbf h_i$ of dimension $F$ with angular channels $\ell$. |
| Observable | Total energy $E$-summed atomic terms; forces from $\mathbf F_i=-\partial E/\partial\mathbf R_i$; stress from the virial; all three share one fitted function. |
| Control parameters | Cutoff $r_c$ and its taper, number of layers, body order reached, feature width, number of angular channels $\ell_{\max}$, loss weights $w_E,w_F,w_S$, training set composition. |
| Approximation chain | Locality (finite $r_c$); smooth cutoff (artificial decay of interactions at $r_c$); finite body order; finite feature width; finite training data drawn from a finite set of configuration classes; forces obtained by automatic differentiation of the fitted energy. |
| Error terms | Cutoff/truncation error; representation error (body order too low); statistical error from limited data; extrapolation error outside the sampled distribution; optimisation error of the fit. |
| Failure criterion | NVE energy drifts; forces disagree with finite differences of the energy; error on a deliberately withheld configuration class blows up; error grows without bound in long MD; the model reports confidence where it has none. |

## 3. Layer 1: locality and the cutoff

The energy is written as a sum over atoms. Each term sees only the neighbourhood:

$$
E_i=E_i\bigl(\{r_{ij},\hat{\mathbf r}_{ij},Z_j\}_{j\in\mathcal N(i)}\bigr)
$$

Consequences, and their costs:

| Property | Benefit | Cost |
|---|---|---|
| Sum over atoms | $O(N)$ scaling | long-range electrostatics not representable |
| Finite cutoff | transferable, parallel | discontinuity at $r_c$ unless a smooth cutoff is used |
| Local environment | generalises to larger systems | charge transfer beyond $r_c$ is invisible |

**This is the first thing to check in any MLIP paper:** what is $r_c$, and how is the cutoff function tapered?

Typical values: 4–6 Å for organic systems, larger for metals with long-range interactions.

---

## 4. Layer 2: symmetry

The energy must be invariant under

$$
E(\{\mathbf R\})=E(\{Q\mathbf R+\mathbf t\})=E(\{\pi\mathbf R\})
$$

for any rotation $Q\in SO(3)$, translation $\mathbf t$, and permutation $\pi$ of identical atoms.

Two ways to achieve this:

**Invariant descriptors** — build scalars (distances, angles, or their smooth expansions) and feed them to a network. Simple, and the descriptor is invariant by construction. DPA-style models belong here in spirit.

**Equivariant message passing** — keep features as irreducible representations of $SO(3)$, labelled by $\ell$, and combine them with Clebsch–Gordan tensor products. Rotations act on the features in a known way, so equivariance holds exactly. MACE belongs here.

| | Invariant | Equivariant |
|---|---|---|
| feature type | scalars | $(\ell,m)$ tensors |
| data efficiency | good | usually better |
| cost per layer | lower | higher |
| implementation complexity | low | high |

---

## 5. Layer 3: many-body order (where MACE and DPA part ways)

### The problem

A two-body description (pair distances only) cannot distinguish

$$
\text{cis}\quad\text{vs}\quad\text{trans}
$$

because both have the same set of distances. You need **three-body** (angles) and beyond.

### MACE: higher body order per layer

MACE builds messages as sums of tensor products of neighbour features, so that a **single** message-passing layer already contains four-body information:

$$
\mathbf m_i=\sum_{j\in\mathcal N(i)}\sum_{\text{products}}\ \bigl(\mathbf h_j\otimes\hat{\mathbf r}_{ij}\bigr)^{(\ell)}
$$

Two layers give a receptive field with body order growing much faster than the naive "one layer = one more neighbour" picture. The design point is: **reach high body order with few layers**, which keeps the computational graph shallow and the model accurate per parameter.

### DPA: attention over neighbours

DPA (Deep Potential with attention) replaces fixed symmetry-function weights with **learned attention** over the neighbour environment. The descriptor becomes environment-dependent rather than a fixed functional form:

$$
\mathbf h_i=\sum_{j\in\mathcal N(i)}a_{ij}\,\phi\bigl(\mathbf r_{ij},Z_i,Z_j\bigr)
$$

with attention coefficients $a_{ij}$ computed from the local environment. The point is **expressiveness in the descriptor** rather than in the number of message-passing layers.

DPA-2 extends this to a multi-task "large atomic model" setting, where one model is trained across many datasets and subsystems.

### How to compare them fairly

Do not compare published MAE numbers from different training sets. Compare:

1. MAE on **your** system, with the **same** training data
2. cost per energy+force evaluation at your system size
3. behaviour out of distribution (this is where architectures differ most)

---

## 6. Training targets and why forces dominate

The loss is usually

$$
\mathcal L=w_E\frac{1}{N_{\text{cfg}}}\sum\bigl(E^{\text{pred}}-E^{\text{ref}}\bigr)^2
+w_F\frac{1}{N_{\text{atoms}}}\sum\bigl\lVert\mathbf F^{\text{pred}}-\mathbf F^{\text{ref}}\bigr\rVert^2
+w_S\,\lVert\boldsymbol\sigma^{\text{pred}}-\boldsymbol\sigma^{\text{ref}}\rVert^2
$$

Forces are far more numerous than energies (three per atom per frame), and they constrain the **shape** of the surface, not just its value. Hence the usual weighting $w_F\gg w_E$.

Two consequences that matter in practice:

**① A model can have a low energy MAE and a poor PES.** Energy errors average out; force errors do not.

**② Barrier calculations amplify force error.** See `neb.md`, section 8: a barrier is a difference of two large numbers.

---

## 7. Failure modes

| Failure | Cause | Symptom |
|---|---|---|
| Good on training distribution, fails on one geometry | missing configuration class in the data | large error on a specific motif (e.g. a saddle) |
| Energy drifts in long MD | tiny systematic bias accumulating | total energy drifts linearly |
| Forces inconsistent with energies | separate heads, or finite-difference hacks | force ≠ −∇E under a test displacement |
| Extrapolation without warning | model has no uncertainty estimate | confident nonsense |
| Cutoff artefacts | sharp truncation | small discontinuities in $E$ at $r_c$ |
| Silent double counting | periodic images mishandled | energy depends on cell choice |

The single most useful diagnostic: **run a short MD and check energy conservation in the NVE ensemble.** A well-fitted, consistent potential conserves energy; an inconsistent one does not.

---

## 8. Practical selection guide

| Situation | Reasonable default |
|---|---|
| small molecule, few elements, need speed | DPA-class invariant model |
| need high accuracy per data point | equivariant (MACE-class) |
| many datasets, one model | multi-task / foundation-model style (DPA-2 class) |
| long MD, need stability | whichever conserves energy best in your NVE test |
| barrier work | whichever has the **lowest force error**, not lowest energy error |

---

## 9. Further derivations

### 8.1 Schematic MACE tensor-product message passing

Let $h_{j,c_1}^{(t-1),\ell_1m_1}$ be a node feature at atom $j$, layer $t-1$, channel $c_1$, and angular momentum $\ell_1$. Let

$$
e_{ij,n\ell_2m_2}
=R_n(r_{ij})f_{\rm cut}(r_{ij})Y_{\ell_2m_2}(\hat{\mathbf r}_{ij})
$$

be a radial-angular edge feature. A schematic equivariant message at center $i$ is

$$
m_{i,c}^{(t),LM}
=\sum_{j\in\mathcal N(i)}\sum_{c_1,n,\ell_1,\ell_2}\sum_{m_1,m_2}
W_{c,c_1,n,\ell_1,\ell_2,L}(r_{ij},Z_i,Z_j)
C^{LM}_{\ell_1m_1,\ell_2m_2}
h_{j,c_1}^{(t-1),\ell_1m_1}e_{ij,n\ell_2m_2},
\qquad M=m_1+m_2.
$$

Here $C^{LM}_{\ell_1m_1,\ell_2m_2}$ is a Clebsch-Gordan coefficient, nonzero only when $|\ell_1-\ell_2|\le L\le\ell_1+\ell_2$ and $M=m_1+m_2$. The radial/species-dependent weights mix channels but do not change the prescribed rotation transformation law. Summing over neighbors is permutation invariant; coupling irreducible representations makes the message equivariant under rotations.

MACE-style higher correlation order forms tensor products of several such neighbor-aggregated features and couples them back to allowed irreducible channels. Schematically,

$$
A_{i}^{(t,\nu),LM}
=\left[\underbrace{m_i^{(t)}\otimes m_i^{(t)}\otimes\cdots\otimes m_i^{(t)}}_{\nu\ \mathrm{factors}}\right]_{LM}^{\rm CG},
$$

where the superscript means that magnetic indices are contracted through Clebsch-Gordan coefficients and learned channel weights. Expanding each neighbor sum produces products over neighbor tuples $(j_1,\ldots,j_\nu)$. With species-only initial features, a single such correlation contains the center plus up to $\nu$ neighbor atoms, hence up to $(\nu+1)$-body terms; repeated indices contribute lower-body pieces. After the first layer, node features already encode environments, so the effective body order and receptive field depend on the full stack, residual paths, and chosen correlation orders.

This expression is intentionally **schematic**, not an exact listing of every tensor, normalization, gating, and channel convention in a particular MACE implementation. The exact implementation must be read from its model configuration/source. The mathematical point is that tensor products couple angular information and generate explicit many-neighbor correlations while preserving equivariance.

### 8.2 Comparison with explicit two- and three-body expansions

An invariant cluster expansion can be written schematically as

$$
E=\sum_i\epsilon_1(Z_i)
+\frac12\sum_i\sum_{j\ne i}\phi_2(Z_i,Z_j,r_{ij})
+\sum_i\sum_{\substack{j<k\\j,k\in\mathcal N(i)}}
\phi_3(Z_i,Z_j,Z_k,r_{ij},r_{ik},\cos\theta_{jik})
+\cdots.
$$

The pair term depends only on a radial pair descriptor. If two local arrangements have the same species and the same multiset of center-neighbor distances but different angles, a pure two-body expansion assigns them the same energy. The three-body term can distinguish them through

$$
\cos\theta_{jik}=\hat{\mathbf r}_{ij}\cdot\hat{\mathbf r}_{ik}.
$$

This is a representational statement, not a claim that every physical potential truncates accurately at three bodies. A finite 2-body/3-body model is an approximation that discards explicit higher-order clusters; its error is controlled by how much the omitted correlations matter in the target domain.

MACE's finite correlation order is related to a body-order expansion but is not identical to hand-fitting separate $\phi_2$ and $\phi_3$ functions. It shares learned radial/angular channels across terms, composes features across layers, and can represent mixed effective orders. A DPA-style invariant descriptor can also encode many-body information through environment-dependent learned features, but it does not expose a single explicit body-order truncation in the same way. Compare models at equal data, cutoff, and validation protocols rather than inferring accuracy from the label "equivariant" or a nominal body order.

## 10. Checklist

- [ ] cutoff $r_c$ and cutoff function recorded
- [ ] number of layers, body order reached, parameter count
- [ ] training set: composition, configuration classes, whether saddle/high-energy regions included
- [ ] loss weights $w_E,w_F,w_S$, and the number of force labels per frame
- [ ] validation split by **trajectory or composition**, never randomly by frame (see the leakage discussion)
- [ ] NVE energy-conservation test result
- [ ] force MAE broken down by configuration class, not just global
- [ ] out-of-distribution test: one geometry class deliberately withheld

---

## Relation

- **[equivariant_descriptors_spherical_harmonics.md](equivariant_descriptors_spherical_harmonics.md)** —— harmonic features, Wigner rotations, CG coupling, and parity.
- **[kernel_potentials_soap_gap.md](kernel_potentials_soap_gap.md)** —— SOAP/GAP: the fixed-descriptor, Gaussian-process alternative to a learned network.
- **[message_passing_neural_network.md](message_passing_neural_network.md)** —— graph message passing as a learned local descriptor.
- **[spin_aware_mlip.md](spin_aware_mlip.md)** —— adding magnetic moments and torques to the geometry-only family.
- **[training_targets_and_loss.md](training_targets_and_loss.md)** —— what the family is actually trained on, and how the loss is balanced.
- **[permutation_invariant_polynomials.md](permutation_invariant_polynomials.md)** —— 全局 PES 的排列不变多项式基与 PIP-NN。
- **[fundamental_invariant_neural_network.md](fundamental_invariant_neural_network.md)** —— 最小不变生成元版本，FI-NN。
- **[physically_informed_neural_network.md](physically_informed_neural_network.md)** —— 网络预测键级势参数，用物理势约束外推。
- **[embedded_atom_neural_network.md](embedded_atom_neural_network.md)** —— 用 GTO 密度向量替代显式角度对称函数。
- **[mlip_validation_active_learning.md](mlip_validation_active_learning.md)** —— 家族介绍
  之后必须问"怎么验"。
- **[dft_model_validation.md](../05_Validation/dft_model_validation.md)** —— MLIP 的误差建立在 DFT 误差之上，
  两者不能混谈。
- **[aimd.md](../03_MD_FreeEnergy/aimd.md)** —— 用 MLIP 加速的 MD 最终要和 AIMD 对拍。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
