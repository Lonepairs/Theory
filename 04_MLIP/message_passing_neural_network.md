# Message Passing Neural Networks for Interatomic Potentials

## 0. Read This First

A message passing neural network (MPNN) is a graph neural network. Atoms are
nodes, neighbours within a cutoff are edges, and each layer lets an atom
exchange information with its neighbours. The final node features are read out
as atomic energies and summed.

$$
\boxed{\;
\mathbf m_i^{(t+1)}
=\bigoplus_{j\in\mathcal N(i)}
M_t\left(\mathbf h_i^{(t)},\mathbf h_j^{(t)},\mathbf e_{ij}\right),
\qquad
\mathbf h_i^{(t+1)}
=U_t\left(\mathbf h_i^{(t)},\mathbf m_i^{(t+1)}\right),
\qquad
E=\sum_i R\left(\mathbf h_i^{(T)}\right)
\;}
$$

Here $\bigoplus$ is a permutation-invariant aggregation (usually a sum),
$M_t$ is the message function, $U_t$ is the update function, and $R$ is the
readout. Forces and stresses are obtained by differentiating the summed energy
with respect to positions and strain.

The MPNN is the learned-descriptor counterpart of SOAP/GAP, ACE, PIP, and EANN.
Instead of fixing the descriptor, it learns features that are optimized for the
target. The price is more data, more hyperparameters, and new failure modes:
over-smoothing, oversquashing, cutoff artifacts, and graph-construction errors.

## 1. Notation

| Symbol | Meaning |
|---|---|
| $G=(V,E)$ | graph of atoms and neighbours |
| $i,j$ | atom (node) indices |
| $\mathcal N(i)$ | neighbours of atom $i$ within the cutoff |
| $\mathbf h_i^{(t)}$ | node feature of atom $i$ at layer $t$ |
| $\mathbf e_{ij}$ | edge feature for pair $(i,j)$ |
| $M_t$ | message function |
| $U_t$ | update function |
| $R$ | readout function |
| $\bigoplus$ | permutation-invariant aggregation |
| $r_{ij}$ | distance between atoms $i$ and $j$ |
| $\hat{\mathbf r}_{ij}$ | unit vector from $i$ to $j$ |
| $r_c$ | cutoff radius |
| $T$ | number of message-passing layers |
| $Z_i$ | atomic species |
| $\mathbf F_i$ | force on atom $i$ |
| $\boldsymbol\sigma$ | stress tensor |

## 2. Graph construction

An atomistic configuration is converted into a graph:

- **nodes:** atoms, with a species embedding and optional charge, spin, or
  magnetic-moment features;
- **edges:** pairs within $r_c$, including periodic images;
- **edge features:** distance $r_{ij}$, direction $\hat{\mathbf r}_{ij}$,
  species pair $(Z_i,Z_j)$, and a smooth cutoff function.

A common choice is

$$
e_{ij}=\left\{r_{ij},\ \hat{\mathbf r}_{ij},\ Z_i,\ Z_j,\ f_c(r_{ij})\right\},
$$

with $f_c$ going smoothly to zero at $r_c$. A discontinuous cutoff creates a
force discontinuity when an atom crosses the boundary; use a smooth cutoff or a
switching function.

Periodic boundary conditions require care. The neighbour list must include the
minimum-image or multiple-image neighbours, and the graph must be rebuilt as
atoms move. A graph built once for a trajectory is wrong after a few MD steps.

## 3. Message passing

### 3.1 Invariant messages

The simplest MPNN uses only invariant scalars:

$$
\mathbf m_i^{(t+1)}
=\sum_{j\in\mathcal N(i)}
\phi\left(\mathbf h_i^{(t)},\mathbf h_j^{(t)},r_{ij},Z_i,Z_j\right),
$$

where $\phi$ is an MLP. Because the input is distances and species, the output
is invariant under rotations and translations. Permutation invariance follows
from the sum.

### 3.2 Equivariant messages

Equivariant models carry vectors, tensors, or spherical-harmonic features and
combine them with Clebsch–Gordan tensor products. A schematic message is

$$
\mathbf m_i^{(t+1)}
=\sum_{j\in\mathcal N(i)}
\mathbf W(r_{ij})\,
\left(\mathbf h_i^{(t)}\otimes \mathbf h_j^{(t)}\right),
$$

where $\otimes$ denotes an equivariant tensor product and $\mathbf W$ is a
learned radial function. The representation rotates with the input, so the
energy remains invariant.

Equivariance is not a cosmetic choice. It reduces the data needed to learn
angular dependence and prevents the model from fitting orientation-dependent
noise. The cost is a more complex implementation and often more memory.

### 3.3 Aggregation and update

The aggregation must be permutation invariant. Sum, mean, and max are common;
sum is the natural choice for an extensive energy because it preserves the
correct scaling with the number of neighbours. Mean and max lose information
about coordination number unless they are combined with other features.

The update is often a residual MLP,

$$
\mathbf h_i^{(t+1)}
=\mathbf h_i^{(t)}
+\mathrm{MLP}\left(\mathbf h_i^{(t)},\mathbf m_i^{(t+1)}\right),
$$

sometimes with layer normalization or a gated update.

## 4. Architecture families

| Model | Message type | Key idea | Strength | Limitation |
|---|---|---|---|---|
| SchNet | continuous-filter convolution | radial filters on neighbour features | simple, fast, strong baseline | limited angular resolution |
| DimeNet | directional message | uses angles $i$–$j$–$k$ | better angular dependence | more expensive |
| NequIP | E(3)-equivariant | tensor products of spherical harmonics | data efficient, accurate | implementation and memory |
| MACE | higher-order equivariant | many-body messages with ACE-like features | high accuracy and transferability | complex; more hyperparameters |
| Allegro | local equivariant | avoids deep global message passing | linear scaling; large systems | locality assumptions |

### 4.1 SchNet

SchNet uses a continuous-filter convolution,

$$
\mathbf h_i'=\sum_{j\in\mathcal N(i)}
\mathbf h_j\circ \mathbf W(r_{ij}),
$$

where $\circ$ is an element-wise product and $\mathbf W$ is a radial filter.
Several interaction blocks build up angular information implicitly through
successive neighbour interactions. It is a strong, relatively cheap baseline.

### 4.2 DimeNet

DimeNet passes messages that depend on the angle between two edges,

$$
\mathbf m_{j\to i}
=f\left(\mathbf h_j,\ r_{ij},\ \angle_{kji}\right),
$$

so three-body angular information enters directly. It is more expressive than a
purely radial model but costs more per layer.

### 4.3 NequIP and MACE

NequIP uses E(3)-equivariant features and tensor products, with learned radial
functions and gated nonlinearities. MACE extends the idea to higher-order
messages and many-body features, building on the atomic cluster expansion. Both
are designed to reach high accuracy with fewer training configurations than
invariant models, at the cost of implementation complexity.

### 4.4 Allegro

Allegro uses local equivariant representations and avoids a deep sequence of
global message-passing layers. This gives linear scaling and good parallel
efficiency for large-scale MD, while retaining equivariance. The trade-off is
that the model is deliberately local; long-range physics must be added
separately.

## 5. Symmetry and physics

An MPNN for an interatomic potential must respect:

| Symmetry | How it is enforced | Common mistake |
|---|---|---|
| permutation of identical atoms | sum/mean aggregation | ordered concatenation of neighbours |
| translation | relative positions only | absolute coordinates as input |
| rotation | invariant features or equivariant messages | Cartesian components without equivariance |
| periodic images | correct neighbour list | missing images or double counting |
| parity | even/odd tensor features | mixing parity channels |
| extensivity | sum of atomic readouts | global readout without size scaling |

Forces are derivatives of the energy. If the model has a separate force head,
the forces are not guaranteed to be conservative; use autodiff of the energy
unless you have a specific reason not to.

## 6. Receptive field and depth

After $T$ message-passing layers, an atom can see roughly $T r_c$ in the
absence of global edges. This has three consequences:

- **Too small a receptive field:** the model cannot capture long-wavelength
  collective effects or a large defect environment.
- **Too large a receptive field:** the model becomes expensive and may
  over-smooth, washing out local chemistry.
- **Cutoff discontinuity:** a hard cutoff makes the receptive field abrupt and
  the forces noisy.

Increasing depth is not always better. Deep message passing can suffer from:

- **over-smoothing:** node features become similar, losing local distinction;
- **oversquashing:** many distant messages are compressed through a small
  bottleneck;
- **vanishing gradients:** deep stacks are harder to train.

Residual connections, normalization, and architecture-specific designs
(equivariant tensor products, local updates) mitigate these problems, but do not
eliminate them.

## 7. Training

The standard targets are energy, forces, and stress:

$$
\mathcal L
=w_E\mathcal L_E
+w_F\mathcal L_F
+w_S\mathcal L_S .
$$

Practical points:

- **Batching:** graphs have different sizes. Use a disjoint-union batch and
  mask the readout; do not pad with fake atoms that contribute to the energy.
- **Neighbour lists:** rebuild frequently; a stale graph silently changes the
  model.
- **Normalization:** normalize per-atom features and targets; otherwise the
  loss is dominated by large cells or large forces.
- **Cutoff:** use a smooth cutoff and include the cutoff function in the edge
  features.
- **Data:** cover coordination, strain, surfaces, defects, and the relevant
  temperature range. Equivariance reduces data needs but does not replace
  coverage.
- **Validation:** test on a withheld trajectory, not random frames; check NVE
  energy conservation and force finite differences.

## 8. Model structure

| Item | Content |
|---|---|
| State space | Atomic configurations represented as graphs |
| Observable | Energy (sum of atomic readouts); forces and stress by differentiation |
| Control parameters | Cutoff, number of layers, width, radial basis, message/update functions, equivariance order, loss weights |
| Approximation chain | Finite cutoff; finite layers; finite feature width; finite training data; graph construction; readout |
| Error terms | Cutoff truncation; over-smoothing; oversquashing; missing long-range physics; graph errors; data coverage; optimization |
| Failure criterion | Features collapse across chemically distinct sites; forces depend on graph rebuild; error grows with system size; NVE drift |

## 9. Failure modes

| Symptom | Likely cause | Check |
|---|---|---|
| All atoms get similar features | over-smoothing | reduce depth; add residuals; inspect feature variance |
| Distant defects are invisible | receptive field too small | increase layers or cutoff; test a larger cell |
| Force jumps when an atom crosses $r_c$ | discontinuous cutoff | smooth cutoff; force discontinuity test |
| Energy depends on neighbour order | aggregation not permutation invariant | permute neighbours; compare |
| Rotated configuration gives different energy | missing equivariance | rotate the whole system; compare |
| Model fails on a larger cell | readout not extensive or graph batching error | size-scaling test |
| Training loss falls, MD unstable | force inconsistency or stale graph | finite-difference forces; rebuild graph |
| Memory blows up | dense graph or large cutoff | neighbour-list pruning; smaller batch |
| Long-range electrostatics missing | purely local model | add explicit long-range term or global features |

## 10. Checklist

- [ ] graph definition: cutoff, periodic images, edge features
- [ ] smooth cutoff and force continuity checked
- [ ] permutation, translation, rotation, and parity symmetries tested
- [ ] number of layers and receptive field reported
- [ ] over-smoothing/oversquashing diagnosed
- [ ] readout is extensive and masked correctly in batches
- [ ] forces from energy autodiff (or consistency checked)
- [ ] training targets and loss weights documented
- [ ] held-out trajectory and NVE tests
- [ ] long-range physics stated as included or excluded

---

## Relation

- **[mlip_family.md](mlip_family.md)** — the broader family of MLIP
  architectures.
- **[equivariant_descriptors_spherical_harmonics.md](equivariant_descriptors_spherical_harmonics.md)**
  — the spherical-harmonic and tensor-product machinery used by equivariant
  MPNNs.
- **[kernel_potentials_soap_gap.md](kernel_potentials_soap_gap.md)** — the
  fixed-descriptor, GP-based alternative.
- **[spin_aware_mlip.md](spin_aware_mlip.md)** — vector moments and torques in a
  message-passing backbone.
- **[training_targets_and_loss.md](training_targets_and_loss.md)** — energy,
  force, and stress supervision for graph models.

## References

- J. Gilmer, S. S. Schoenholz, P. F. Riley, O. Vinyals, and G. E. Dahl, *Neural
  message passing for quantum chemistry*, ICML 2017.
  [arXiv:1704.01212](https://arxiv.org/abs/1704.01212)
- K. T. Schütt, P.-J. Kindermans, H. E. Sauceda, S. Chmiela, A. Tkatchenko, and
  K.-R. Müller, *SchNet: A continuous-filter convolutional neural network for
  modeling quantum interactions*, NeurIPS 2017.
  [arXiv:1706.08566](https://arxiv.org/abs/1706.08566)
- J. Klicpera, J. Groß, and S. Günnemann, *Directional message passing for
  molecular graphs*, ICLR 2020.
  [arXiv:2003.03123](https://arxiv.org/abs/2003.03123)
- S. Batzner, A. Musaelian, L. Sun, M. Geiger, J. P. Mailoa, M. Kornbluth, N.
  Molinari, T. E. Smidt, and B. Kozinsky, *E(3)-equivariant graph neural
  networks for data-efficient and accurate interatomic potentials*, Nat.
  Commun. **13**, 2453 (2022).
  [doi:10.1038/s41467-022-29939-5](https://doi.org/10.1038/s41467-022-29939-5)
- I. Batatia, D. P. Kovacs, G. N. C. Simm, C. Ortner, and G. Csányi, *MACE:
  Higher order equivariant message passing neural networks for fast and
  accurate force fields*, NeurIPS 2022.
  [arXiv:2206.07697](https://arxiv.org/abs/2206.07697)
- A. Musaelian, S. Batzner, A. Johansson, L. Sun, C. J. Owen, M. Kornbluth, and
  B. Kozinsky, *Learning local equivariant representations for large-scale
  atomistic dynamics*, Nat. Commun. **14**, 579 (2023).
  [doi:10.1038/s41467-023-36329-y](https://doi.org/10.1038/s41467-023-36329-y)
