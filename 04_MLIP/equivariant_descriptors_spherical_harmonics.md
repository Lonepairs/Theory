# Equivariant Descriptors from Spherical Harmonics and Clebsch–Gordan Products

## 0. Read This First

An atom-centred environment can be expanded in radial functions and spherical harmonics. The coefficients with angular order $\ell$ form a $(2\ell+1)$-component irreducible representation: rotating the environment rotates those coefficients by a Wigner $D^\ell$ matrix. Clebsch–Gordan (CG) coefficients then couple two or more irreducible features into another allowed angular order $L$. Euler angles are one coordinate system for specifying the rotation used in $D^\ell$; they are not required to construct the descriptor.

The distinction that matters is:

- **Equivariance:** rotate the input and the feature changes according to a known representation, $F(gx)=D(g)F(x)$.
- **Invariance:** rotate the input and the feature does not change, $q(gx)=q(x)$.

Energy is a rotationally invariant scalar. Position derivatives of an invariant energy are forces, which transform as vectors. A useful model therefore keeps non-scalar features equivariant until it forms an invariant energy readout.

![Pipeline from local neighbor density through spherical-harmonic coefficients and CG coupling, with a rotation test and parity examples](../figures/equivariant_descriptor_pipeline.png)

The pipeline uses relative coordinates to remove translations and a neighbor sum to remove dependence on neighbor ordering. Rotation acts on the magnetic components $m$ within each fixed-$\ell$ block. Tensor products change the angular order while preserving a known transformation law.

## 1. Notation and Model Structure

| Symbol | Meaning |
|---|---|
| $\mathbf R_i$ | Cartesian position of atom $i$ |
| $\mathbf r_{ij}=\mathbf R_j-\mathbf R_i$ | Relative vector from centre $i$ to neighbor $j$ |
| $r_{ij}$, $\hat{\mathbf r}_{ij}$ | Distance and unit direction of $\mathbf r_{ij}$ |
| $Z_i$, $Z_j$ | Chemical species labels |
| $w_j$ | Neighbor weight, possibly a species-channel weight and radial cutoff factor |
| $\rho_i(\mathbf r)$ | Neighbor density around centre $i$ |
| $R_n(r)$ | Radial basis function with index $n$ |
| $Y_{\ell m}(\hat{\mathbf r})$ | Complex or real spherical harmonic of degree $\ell$ and order $m$ |
| $c_{i,n\ell m}$ | Coefficient of radial channel $n$ and angular irrep $\ell$ |
| $g$, $Q$ | Rotation as a group element or its Cartesian $3\times3$ matrix |
| $\alpha,\beta,\gamma$ | Euler angles under a stated rotation convention |
| $D^\ell_{m'm}(g)$ | Wigner matrix for the degree-$\ell$ irreducible representation of rotation $g$ |
| $\ell,m$ | Angular degree and magnetic index, with $m=-\ell,\ldots,\ell$ |
| $L,M$ | Coupled angular degree and magnetic index |
| $C^{LM}_{\ell_1m_1,\ell_2m_2}$ | Clebsch–Gordan coefficient |
| $p\in\{+1,-1\}$ | Parity under spatial inversion |
| $r_c$, $f_{cut}$ | Neighbor cutoff and smooth cutoff envelope |

| Item | Content |
|---|---|
| State space | Finite atom-centered neighborhoods with species, relative positions, and optional periodic images. |
| Representation | A collection of radial channels and angular irreducible representations $(\ell,p)$, each with multiplicity or feature channels. |
| Desired outputs | Even scalar energy; polar-vector force; optionally dipole or other tensor-valued observables. |
| Symmetries | Translation invariance from relative coordinates; identical-neighbor permutation invariance from summation; rotation equivariance from irreducible representations; inversion parity where the model enforces $O(3)$. |
| Approximation chain | Finite cutoff; finite radial and angular bases; finite density resolution; finite CG paths and correlation order; learned finite-width channels. |

## 2. From Neighbor Density to Harmonic Coefficients

### 2.1 Local density

For a center atom $i$, describe the local environment as a species-weighted density in relative coordinates:

$$
\rho_i(\mathbf r)=\sum_{j\ne i}w_j\,\delta(\mathbf r-\mathbf r_{ij}).
$$

The relative vector makes the representation invariant to translating the entire structure. The sum makes it invariant to any reordering of identical neighbors. For periodic systems, the neighbor list includes the intended periodic images and is truncated with a smooth cutoff, for example $w_j=a_{Z_j}f_{cut}(r_{ij})$.

The delta density is an idealization. A smoothed density replaces $\delta$ by a localized kernel such as a normalized Gaussian $g_\sigma(\mathbf r-\mathbf r_{ij})$. Smoothing reduces sensitivity to tiny coordinate changes and is common in SOAP-like descriptors. If the density is Gaussian-smoothed, compute its projection by integration; the simple point-sampling expression below is exact for the delta density and is also a common narrow-kernel approximation when bases are defined accordingly.

### 2.2 Radial-angular expansion

Expand the density in a radial basis and spherical harmonics:

$$
\rho_i(\mathbf r)=\sum_{n\ell m}c_{i,n\ell m}R_n(r)Y_{\ell m}(\hat{\mathbf r}).
$$

With orthonormal spherical harmonics, projection gives

$$
c_{i,n\ell m}
=\int d^3\mathbf r\;R_n^*(r)Y_{\ell m}^*(\hat{\mathbf r})\rho_i(\mathbf r)
=\sum_{j\ne i}w_jR_n^*(r_{ij})Y_{\ell m}^*(\hat{\mathbf r}_{ij}).
$$

For real radial bases, $R_n^*=R_n$. Some implementations put complex conjugates on the harmonics or use real harmonics, so coefficient and rotation formulas must be read with one convention consistently. Species-specific densities can be formed by restricting the neighbor sum to each species or using multiple learned species channels.

Each fixed $\ell$ block contains $2\ell+1$ components. Those components are not $2\ell+1$ unrelated scalar features: they are tied together by a prescribed rotation law.

### 2.3 Power spectrum, bispectrum, and the invariant hierarchy

The map from the density to the coefficients, $\rho_i\mapsto\{c_{i,n\ell m}\}$, is linear and, with a complete radial-angular basis, invertible: the expansion loses nothing. The invariant map is different. Contracting the magnetic indices produces quantities that do not change under rotation, and the contraction is many-to-one: distinct densities can share the same invariants. Two kinds of information loss must be kept apart: truncation of the basis (finite $n$, finite $\ell_{max}$), which is a resolution limit, and the contraction itself, which discards orientation by design.

The lowest non-trivial contraction is the power spectrum,

$$
p^{ZZ'}_{nn'\ell}=\sum_m c^{*}_{n\ell m}(Z)\,c_{n'\ell m}(Z'),
$$

with species channels $Z,Z'$ kept separate. It is quadratic in the density, so it involves pairs of neighbors: a two-point correlation of $\rho_i$, of body order three once the center is counted. The SOAP kernel is a normalized scalar product of two such spectra,

$$
k(\rho,\rho')=\left(\frac{\mathbf p\cdot\mathbf p'}{\sqrt{\mathbf p\cdot\mathbf p}\sqrt{\mathbf p'\cdot\mathbf p'}}\right)^{\zeta},
$$

and the exponent $\zeta$ multiplies $\zeta$ power-spectrum factors, giving body order $2\zeta+1$ in this counting. SOAP with $\zeta=1$ is therefore a three-body descriptor, not a pair descriptor.

The next contraction is the bispectrum, the invariant triple product

$$
b_{n_1\ell_1,n_2\ell_2,n_3\ell_3}
=\sum_{m_1m_2m_3}
\begin{pmatrix}\ell_1&\ell_2&\ell_3\\m_1&m_2&m_3\end{pmatrix}
c_{n_1\ell_1m_1}c_{n_2\ell_2m_2}c_{n_3\ell_3m_3},
$$

where the Wigner $3j$ symbol is the invariant coupling of three irreps and vanishes unless $m_1+m_2+m_3=0$ and the triangle condition holds. It is cubic and resolves correlations among three neighbor directions (body order four). ACE organizes the same construction systematically: an $A$-basis element of order $\nu$ is a product of $\nu$ one-particle basis functions contracted to an invariant, and the expansion becomes complete as $\nu$, $n$, and $\ell_{max}$ grow. The hierarchy is:

| Descriptor | Order in $\rho_i$ | Body order (incl. center) | Resolves |
|---|---:|---:|---|
| radial only | 1 | 2 | pair distances |
| power spectrum $p_{nn'\ell}$ | 2 | 3 | angles, quadrupolar anisotropy |
| bispectrum ($\nu=3$ in ACE counting) | 3 | 4 | triples of directions |
| $\nu$-order ACE | $\nu$ | $\nu+1$ | higher angular correlations |

Two consequences matter. First, higher order is not free: the number of invariant components grows combinatorially with $\ell_{max}$, $n$, $\nu$, and the number of species, which is why implementations truncate aggressively and why "more descriptors" is not automatically better. Second, invariance is not completeness. The power spectrum is an $O(3)$ invariant, so it cannot distinguish a chiral environment from its mirror image; resolving chirality needs a parity-odd (pseudoscalar) invariant, not a higher even contraction. Nor can it distinguish two densities that differ only in a higher-order correlation. A model that stops at the power spectrum carries a representation error that no amount of training removes. This is the precise sense in which "the descriptor is not injective on the space of environments".

For a multi-species system such as Cu–Pd–O–H, the species channels multiply the invariant count. A common shortcut is a learned species embedding before the contraction; it keeps the descriptor invariant but moves species discrimination into the fit.

## 3. Why the Coefficients Are Equivariant

Choose an **active rotation convention**: rotate coordinates by $Q$, and rotate the density as $\rho_i^Q(\mathbf r)=\rho_i(Q^{-1}\mathbf r)$. In a consistent complex spherical-harmonic convention, the harmonics obey

$$
Y_{\ell m}(Q^{-1}\hat{\mathbf r})
=\sum_{m'}D^\ell_{m'm}(Q)Y_{\ell m'}(\hat{\mathbf r}).
$$

Substitution into the density expansion shows that the coefficient vector at fixed $(i,n,\ell)$ transforms as

$$
\boxed{c^Q_{i,n\ell m'}=\sum_{m=-\ell}^{\ell}D^\ell_{m'm}(Q)c_{i,n\ell m}.}
$$

Thus $\mathbf c_{i,n\ell}$ is an equivariant feature of angular order $\ell$. It is a scalar for $\ell=0$, a vector representation for $\ell=1$, and a quadrupolar symmetric-traceless representation for $\ell=2$. Higher $\ell$ are higher irreducible representations; they should not be confused with arbitrary Cartesian tensors that also contain lower-order traces.

| $\ell$ | Representation | Number of components | Typical interpretation |
|---:|---|---:|---|
| 0 | scalar | 1 | isotropic local density |
| 1 | vector | 3 | directional or dipolar pattern |
| 2 | symmetric traceless rank-2 tensor | 5 | quadrupolar or axis-like pattern |
| $\ell\ge3$ | higher irreducible spherical tensor | $2\ell+1$ | finer angular structure |

With the Condon–Shortley convention,

$$
Y_{10}=\sqrt{\frac{3}{4\pi}}\frac{z}{r},\qquad
Y_{1,+1}=-\sqrt{\frac{3}{8\pi}}\frac{x+iy}{r},\qquad
Y_{1,-1}=\sqrt{\frac{3}{8\pi}}\frac{x-iy}{r}.
$$

The complex spherical components are simply another basis for a three-dimensional vector. A real-harmonic implementation instead uses real $3\times3$ orthogonal representation matrices for $\ell=1$.

### 3.1 Equivariance is not invariance

For the coefficient block,

$$
\mathbf c_{n\ell}(Q\mathcal X)=D^\ell(Q)\mathbf c_{n\ell}(\mathcal X),
$$

where $\mathcal X$ is the local environment. For $\ell>0$, its components generally change under rotation. An invariant descriptor is obtained only after combining the components in a way that removes the representation action, such as a norm or a complete contraction of indices.

For example, the SOAP power-spectrum component

$$
p_{nn'\ell}=\sum_m c^*_{n\ell m}c_{n'\ell m}
=\mathbf c_{n\ell}^{\dagger}\mathbf c_{n'\ell}
$$

is rotation invariant because $D^\ell$ is unitary. It is a quadratic invariant and captures angular correlations between neighbor pairs around the center. Higher-order contractions, often expressed as bispectrum or ACE terms, can encode richer correlations.

## 4. Clebsch–Gordan Products Build Higher-Order Features

The tensor product of two irreducible representations decomposes into irreducible pieces:

$$
\ell_1\otimes\ell_2
=\bigoplus_{L=|\ell_1-\ell_2|}^{\ell_1+\ell_2}L.
$$

For feature channels $a,b$, the coupled feature is

$$
\boxed{
(\mathbf f^{\ell_1,a}\otimes\mathbf h^{\ell_2,b})_{LM}
=\sum_{m_1,m_2}
C^{LM}_{\ell_1m_1,\ell_2m_2}
f^{\ell_1,a}_{m_1}h^{\ell_2,b}_{m_2}.
}
$$

The Clebsch–Gordan coefficients are nonzero only when

$$
|\ell_1-\ell_2|\le L\le\ell_1+\ell_2,
\qquad M=m_1+m_2.
$$

Because CG coupling is an intertwining map between representations, the result transforms as the $L$ representation:

$$
(\mathbf f^{\ell_1}\otimes\mathbf h^{\ell_2})_L^Q
=D^L(Q)(\mathbf f^{\ell_1}\otimes\mathbf h^{\ell_2})_L.
$$

Selecting $L=0$ yields a scalar contraction; $L=1$ yields vector-like features; $L=2$ yields quadrupolar features. Repeated products can represent higher-order angular correlations. Multiplicity indices matter: several independent CG paths can produce the same $(L,p)$ and are kept as separate channels before learned linear mixing.

### 4.1 Concrete example: vector times vector

For $\ell_1=\ell_2=1$,

$$
1\otimes1=0\oplus1\oplus2.
$$

In Cartesian language these are the trace/dot product, antisymmetric/cross-product part, and symmetric-traceless part. If both inputs are the **same vector**, the antisymmetric $L=1$ part vanishes. The $L=0$ channel measures its norm squared; $L=2$ encodes its axis and anisotropy.

For two independent polar vectors $\mathbf a,\mathbf b$, the cross product $\mathbf a\times\mathbf b$ is an **axial** vector, not a polar vector. This distinction is the Cartesian form of parity bookkeeping in the next section.

## 5. Euler Angles, Wigner D Matrices, and Rotation Tests

### 5.1 Euler angles parameterize a rotation

One common convention represents an active rotation in ZYZ order as

$$
Q=R_z(\alpha)R_y(\beta)R_z(\gamma).
$$

In a corresponding complex basis, its Wigner matrix can be written

$$
D^\ell_{m'm}(\alpha,\beta,\gamma)
=e^{-im'\alpha}d^\ell_{m'm}(\beta)e^{-im\gamma},
$$

where $d^\ell(\beta)$ is the small Wigner matrix. Angle order, signs, and whether a library uses active or passive rotations vary. Always verify its convention against the Cartesian rotation matrix. Euler angles also have coordinate singularities and non-unique representations; the physical rotation remains well-defined when $\beta=0$ or $\pi$.

### 5.2 Euler angles are not part of descriptor construction

The radial basis, spherical harmonics, and CG coefficients define the feature construction without choosing an Euler angle for each environment. Euler angles enter when a particular rotation is parameterized, for example to derive $D^\ell(Q)$ or test a model. Numerically, it is often safer to sample a rotation matrix or unit quaternion and ask the library for the matching representation matrix than to compare raw Euler triples.

The defining test is

$$
\boxed{F(Q\mathcal X)=D(Q)F(\mathcal X).}
$$

The left side rotates coordinates first and recomputes the feature. The right side computes the original feature and rotates its representation components. For invariant energy, the corresponding test is $E(Q\mathcal X)=E(\mathcal X)$.

### 5.3 Numerical test

For random environments and random rotations:

1. Compute $F(\mathcal X)$ and $F(Q\mathcal X)$ independently.
2. Obtain the expected $D^\ell(Q)F^\ell(\mathcal X)$ using the same basis convention as the model.
3. Measure a normalized residual, for example

$$
\epsilon_{eq}
=\frac{\|F(Q\mathcal X)-D(Q)F(\mathcal X)\|_2}
{\max(1,\|F(Q\mathcal X)\|_2,\|D(Q)F(\mathcal X)\|_2)}.
$$

4. Repeat for rotations near Euler coordinate singularities, different neighbor orderings, and small translations.

Also test the representation law $D^\ell(Q_1Q_2)=D^\ell(Q_1)D^\ell(Q_2)$ and unitarity $D^\ell(Q)^\dagger D^\ell(Q)=I$. These isolate convention or indexing bugs before they are blamed on the network.

### 5.4 Local frames: Euler angles as a gauge choice

Sections 3–4 remove rotation by contracting indices. An alternative removes it by *choosing coordinates*. Pick two neighbors $j,k$ of center $i$ and build an orthonormal frame

$$
\mathbf e_1=\hat{\mathbf r}_{ij},\qquad
\mathbf e_2=\frac{\hat{\mathbf r}_{ik}-(\hat{\mathbf r}_{ik}\cdot\mathbf e_1)\mathbf e_1}{\|\hat{\mathbf r}_{ik}-(\hat{\mathbf r}_{ik}\cdot\mathbf e_1)\mathbf e_1\|},\qquad
\mathbf e_3=\mathbf e_1\times\mathbf e_2,
$$

and write every neighbor vector in that frame, $\mathbf q_{il}=Q_i\mathbf r_{il}$ with $Q_i=[\mathbf e_1,\mathbf e_2,\mathbf e_3]^{\mathsf T}$. If the whole environment is rotated by $R$, the frame rotates with it, $Q_i\mapsto Q_iR^{\mathsf T}$, so $\mathbf q_{il}$ is unchanged. Frame components are invariant by construction. This is what a local-frame descriptor does.

The Euler angles of $Q_i$ are a parameterization of the frame, not a descriptor. Two environments related by a rotation have frames related by the same rotation; their Euler angles differ, but their invariants agree. Conversely, the frame is a *gauge*: its definition depends on which neighbors are chosen and in what order, and different gauges give different feature vectors for the same physics. A model is invariant only if the readout is gauge-independent.

The price is smoothness. When $j$ and $k$ become collinear, $\mathbf e_2$ is undefined; when the reference neighbor changes, $\mathbf e_1$ jumps. A descriptor built this way is discontinuous at those configurations, and a fitted potential inherits the discontinuity. Practical fixes are switching functions between several reference pairs, or avoiding the frame altogether and using the CG invariants of Sections 3–4, which are smooth functions of the coordinates everywhere except at $r=0$.

The two routes are equivalent in expressive power at fixed basis: any frame-component invariant can be rewritten as a function of the CG invariants, and vice versa. They differ in smoothness, in how easily they reach high angular order, and in cost. Euler angles never need to enter a model; they are useful for deriving $D^\ell$ and for tests, which is the point of Section 5.2.

## 6. Parity: From SO(3) to O(3)

The rotation group $SO(3)$ contains proper rotations. Physical spatial transformations also include inversion $\mathbf r\mapsto-\mathbf r$ and reflections. A spherical harmonic satisfies

$$
Y_{\ell m}(-\hat{\mathbf r})=(-1)^\ell Y_{\ell m}(\hat{\mathbf r}).
$$

Thus a polar neighbor-density coefficient has parity $p=(-1)^\ell$. For a full $O(3)$ irrep, record both angular order and parity as $(\ell,p)$. Common e3nn notation writes even and odd parity as `e` and `o`: `0e` is an ordinary scalar, `1o` a polar vector, `1e` an axial vector, and `0o` a pseudoscalar.

Parity multiplies under tensor products:

$$
(\ell_1,p_1)\otimes(\ell_2,p_2)
\longrightarrow (L,p_1p_2),
\qquad |\ell_1-\ell_2|\le L\le\ell_1+\ell_2.
$$

This corrects a common parity mistake: two polar vectors are both `1o`, so their product has **even** parity. Its channels are `0e`, `1e`, and `2e`; in particular, the dot product is an ordinary scalar and the cross product is an axial vector. A pseudoscalar is `0o`, for example $\mathbf a\cdot(\mathbf b\times\mathbf c)$ for three polar vectors. The parity label is essential when a model should treat mirror-related structures consistently.

Whether to enforce full $O(3)$ or only $SO(3)$ is a physical modeling choice. Ordinary nonrelativistic potential energy surfaces are normally invariant under inversion/reflection as well as proper rotations; chiral observables or external axial fields may require more careful transformation rules.

## 7. Equivariant Message Passing and Model Families

An equivariant graph model uses the same representation algebra repeatedly:

1. **Node features:** each atom stores channels labelled $(\ell,p)$ and magnetic components $m$.
2. **Edge features:** neighbor direction supplies $Y_{\ell m}(\hat{\mathbf r}_{ij})$; distance supplies radial basis values and a smooth cutoff.
3. **Messages:** tensor products of node and edge irreps are CG-coupled to allowed $(L,p)$ channels, weighted by learned radial/species functions.
4. **Aggregation:** sum messages over neighbors; this keeps neighbor-order invariance and preserves equivariance.
5. **Update:** mix multiplicity channels with linear maps that do not mix incompatible irreps. Nonlinearities act on invariant scalars, on invariant norms, or through scalar gates that multiply tensor channels.
6. **Readout:** an even scalar channel (`0e`) predicts atomic energy; sum atomic energies to obtain total energy. Differentiate the energy to obtain forces, which transform as polar vectors.

An unrestricted componentwise activation such as applying ReLU independently to the three Cartesian components of a vector does not commute with arbitrary rotations. For non-scalar features, use a representation-aware nonlinearity such as norm-based gating or a validated equivariant activation.

ACE, SOAP, MACE, NequIP, and Allegro share representation-theoretic ingredients but are not interchangeable architectures:

| Family | Role of angular features |
|---|---|
| SOAP | Expands a smoothed neighbor density and contracts harmonic components into rotational invariants such as a power spectrum. |
| ACE | Builds systematically organized products of neighbor basis functions and couples them into invariant or equivariant basis functions. |
| NequIP | Maintains equivariant tensor features during message passing and predicts invariant energy. |
| MACE | Uses higher-order equivariant message/correlation products to encode many-body information efficiently. |
| Allegro | Uses local equivariant tensor products and environment-dependent interactions in an architecture designed for efficient parallel scaling. |

The shared mathematical building blocks are radial functions, spherical harmonics, irreducible representations, CG coupling, and symmetry-respecting readouts. Their computational graphs, body-order interpretation, and scaling differ.

### 7.1 DeePMD `se_e2_a` in the same language

The DeePMD descriptor `se_e2_a` is an invariant descriptor in the sense of Section 4, not an equivariant one. For center $i$ it uses radial channels in $1/r_{ij}$ and $r_{ij}$ together with angular channels in $\cos\theta_{jik}=\hat{\mathbf r}_{ij}\cdot\hat{\mathbf r}_{ik}$, weighted by a smooth cutoff. In representation language:

- Each neighbor vector is an $\ell=1$ object (a polar vector).
- $\cos\theta_{jik}$ is exactly the $L=0$ contraction of two $\ell=1$ objects, $\hat{\mathbf r}_{ij}\otimes\hat{\mathbf r}_{ik}\to 0$.
- There is no $\ell\ge2$ channel, no multiplicity of CG paths, and no equivariant feature carried between layers.

So `se_e2_a` spans a small corner of the invariant space of Sections 2–4: $\ell=1$ edges, $L=0$ outputs, pair products. It can represent quadrupolar anisotropy only indirectly, by combining many $\cos\theta$ terms and letting the fitting network interpolate. For a Pd–O environment where square-planar and tetrahedral coordination must be distinguished, this is a representational limit, not merely a training issue.

The other DeepMD descriptors move along the same axis: `se_e2_r` drops the angular term, `se_e3` adds explicit three-body terms, `loc_frame` builds a local frame as in Section 5.4, and DPA-1 (`se_atten`) replaces fixed weights with learned attention over neighbors. DPA-2 extends the same invariant-descriptor logic to multi-task training. None of these is CG-equivariant; they stay on the invariant side of the table above.

| | `se_e2_a` | SOAP / ACE | NequIP / MACE |
|---|---|---|---|
| rotation handling | invariants | invariants | equivariant features |
| angular order | $\ell\le1$ (cosines) | $\ell\le\ell_{max}$, all orders | $\ell\le\ell_{max}$ per layer |
| many-body | 2- and 3-body | 3-body and up, systematic | 4-body per layer and up |
| smoothness | smooth cutoff, no frame | smooth | smooth |
| cost | low | medium | high |

The practical reading for this project: a DeePMD model fitted on CuPd configurations can reproduce the potential energy surface to the accuracy the data support, but its descriptor cannot by itself separate the angular channels that the hand analysis of Pd–O is trying to resolve. If angular resolution becomes the bottleneck, the options are a higher-order descriptor (`se_e3`, DPA) or an equivariant model, not more training frames of the same kind.

## 8. Invariants, Forces, and Physical Outputs

The total energy must be invariant to translating, rotating, and permuting the atomic configuration:

$$
E(\{Q\mathbf R_i+\mathbf t\},\{Z_{\pi(i)}\})=E(\{\mathbf R_i\},\{Z_i\})
$$

for rotations $Q$, translations $\mathbf t$, and allowed permutations $\pi$ among identical species. If $E$ is differentiable and invariant, its gradient obeys

$$
\mathbf F_i(Q\mathcal X)=Q\mathbf F_i(\mathcal X),
\qquad \mathbf F_i=-\nabla_{\mathbf R_i}E.
$$

For inversion, a force is odd (`1o`) because it is a polar vector. A dipole is also a polar vector; a magnetic moment is axial (`1e`). A symmetric stress tensor decomposes into an even scalar trace (`0e`) and an even traceless rank-2 part (`2e`). The target type determines the output irrep; a generic scalar head is not appropriate for every observable.

### 8.1 From invariants to a descriptor screen: the Pd–O case

The Pd–O analysis screened 107 candidate descriptors (15 local geometric quantities, 81 PDOS test columns, 5 force components, 6 solvent-field components) against the Pd–O ICOHP in 18 frames. In the language of this note the candidates fall into two classes.

**Geometric descriptors** (distances, angles, coordination numbers, and their combinations) are invariants of the same local density $\rho_i$ used above. But they are a small, hand-picked subset: mostly $\ell=0$ (distances, counts) and $\ell=1$ (cosines), with a few products. They are not a basis of the invariant space; they are a handful of projections chosen for chemical interpretability. A null result for such a set says that *these projections* do not track the target, not that the target is independent of geometry.

**Electronic descriptors** (d-band center, ICOHP, charge transfer) are not local geometric functionals at all. They are outputs of the electronic structure. In the Born–Oppenheimer picture the electronic structure is a functional of the atomic configuration, so in principle a complete geometric descriptor could predict them; in practice the map is high-dimensional and non-local, and no local scalar such as a distance or a cosine is expected to capture it.

That distinction explains the screening result without overclaiming. All 107 candidates failed the preset criteria ($|r|>0.6$ in both systems, same sign, leave-one-out stable), and a PCA on the descriptor matrix found no component above the noise edge. The defensible statement is that the hand-built set does not resolve the Pd–O trend; it is not a proof that the trend is geometry-independent. The quantitative finding — distance alone explains about 91% of the ICOHP variance ($R^2=0.913$ and $0.921$), with a system offset that becomes significant only away from $E_F$ ($-0.172$ eV at $E_F-0.5$), and a near-Fermi antibonding weight 2.4 times larger in pure Pd that cancels about half of that deep-energy difference, leaving $-0.088$ eV at $E_F$ — describes the electronic quantity, not the geometric ones.

The systematic version of the screen would use a complete invariant basis (SOAP/ACE at $\ell\le4$, with species channels) or an equivariant model, and would have to fit a map from geometry to an electronic observable. That is a different experiment from testing a list of hand-built descriptors, and it is the one an MLIP makes possible.

## 9. Model Structure, Assumptions, and Failure Modes

| Item | Content |
|---|---|
| State space | Local atom-centered environments represented by radial channels and $O(3)$ irreps $(\ell,p)$. |
| Observable | Equivariant feature blocks; invariant energy; polar-vector forces; optionally other tensor observables with matching irreps. |
| Control parameters | Cutoff $r_c$, radial basis size, $\ell_{max}$, number of multiplicity channels, CG paths/correlation order, smoothing width, species embedding, and nonlinearity/gating choice. |
| Approximation chain | Finite cutoff neglects long-range contributions; finite radial/angular basis truncates resolution; finite channels limit capacity; finite correlation order omits higher correlations; numerical rotations and finite precision leave small residuals. |
| Error terms | Truncation/representation error; finite-data and optimization error; cutoff artifacts; parity or convention bugs; force error from insufficient smoothness or inconsistent readout. |
| Failure criterion | Invariant energies or equivariant outputs violate random-rotation tests beyond tolerance; permutation or translation tests fail; forces disagree with energy finite differences; outputs change discontinuously at the cutoff. |

| Failure | Likely cause | Diagnostic |
|---|---|---|
| Feature blocks rotate with the wrong sign or transpose | Active/passive convention mismatch, conjugation, or index order | Compare a single $\ell=1$ feature against the Cartesian rotation matrix. |
| Errors grow with $\ell$ | Incorrect Wigner matrices, CG normalization, or numerical conditioning | Test each irrep and the group composition law separately. |
| Mirror images get different scalar energies unexpectedly | Model enforces $SO(3)$ but not inversion parity | Compare a structure with its inverted/reflected counterpart. |
| Force is not a rotated vector | Componentwise activation/readout breaks equivariance, or force is not an energy derivative | Rotate one structure and compare finite differences and predicted forces. |
| Poor transfer to close contacts or unusual coordination | Cutoff, radial basis, or training coverage is insufficient | Inspect radial coverage and class-conditional errors; add representative configurations. |
| Spikes near cutoff | Neighbor cutoff is not sufficiently smooth or basis envelope is discontinuous | Plot energy and force under a pair-distance scan across $r_c$. |
| Results depend on neighbor ordering | Aggregation is not a symmetric sum or an indexing bug exists | Randomly permute the neighbor list repeatedly. |

## 10. Practical Checklist

- [ ] State the coordinate convention: active/passive, harmonic basis (complex/real), normalization, and Wigner-D index order.
- [ ] Confirm translation invariance from relative vectors and neighbor permutation invariance from aggregation.
- [ ] Record radial basis, cutoff envelope, density smoothing width, $\ell_{max}$, and parity convention.
- [ ] For every CG path, verify triangle selection, magnetic-index conservation, and parity multiplication.
- [ ] Use only irrep-compatible linear maps and validated scalar/norm/gated nonlinearities.
- [ ] Check random-rotation equivariance for each $(\ell,p)$ block and rotation invariance for total energy.
- [ ] Check $D(Q_1Q_2)=D(Q_1)D(Q_2)$ and $D^\dagger D=I$ numerically.
- [ ] Check reflection/inversion behavior for the physical target, including force parity.
- [ ] Check neighbor permutation invariance and smoothness across the cutoff.
- [ ] Verify forces against finite differences of the same scalar energy and test force rotation under a random $Q$.
- [ ] Report equivariance residuals, numerical tolerance, precision, and rotation-sampling protocol.

## 11. References and Relation

- A. P. Bartók, R. Kondor, and G. Csányi, “On representing chemical environments,” *Physical Review B* **87**, 184115 (2013), DOI: [10.1103/PhysRevB.87.184115](https://doi.org/10.1103/PhysRevB.87.184115).
- R. Drautz, “Atomic cluster expansion for accurate and transferable interatomic potentials,” *Physical Review B* **99**, 014104 (2019), DOI: [10.1103/PhysRevB.99.014104](https://doi.org/10.1103/PhysRevB.99.014104).
- S. Batzner et al., “E(3)-equivariant graph neural networks for data-efficient and accurate interatomic potentials,” *Nature Communications* **13**, 2453 (2022), DOI: [10.1038/s41467-022-29939-5](https://doi.org/10.1038/s41467-022-29939-5).
- I. Batatia et al., “MACE: Higher Order Equivariant Message Passing Neural Networks for Fast and Accurate Force Fields,” arXiv:2206.07697 (2022).
- M. Geiger and T. Smidt, “e3nn: Euclidean Neural Networks,” arXiv:2207.09453 (2022).
- e3nn documentation, irreducible representations and tensor products: https://docs.e3nn.org/.
- L. Zhang, J. Han, H. Wang, R. Car, and W. E, "Deep Potential Molecular Dynamics: A Scalable Model with the Accuracy of Quantum Mechanics," *Physical Review Letters* **120**, 143001 (2018), DOI: [10.1103/PhysRevLett.120.143001](https://doi.org/10.1103/PhysRevLett.120.143001).
- H. Wang, L. Zhang, J. Han, and W. E, "DeePMD-kit: A deep learning package for many-body potential energy representation and molecular dynamics," *Computer Physics Communications* **228**, 178–184 (2018), DOI: [10.1016/j.cpc.2018.03.016](https://doi.org/10.1016/j.cpc.2018.03.016).

## Relation

- **[mlip_family.md](mlip_family.md)** — architecture families and the role of equivariant features in MLIPs.
- **[message_passing_neural_network.md](message_passing_neural_network.md)** — how these features enter a graph message-passing model.
- **[spin_aware_mlip.md](spin_aware_mlip.md)** — extending the same symmetry language to vector magnetic moments.
- **[mlip_validation_active_learning.md](mlip_validation_active_learning.md)** — validation and active-learning checks for fitted potentials.
- **[plane_wave_expansion_vasp.md](../01_DFT/plane_wave_expansion_vasp.md)** — DFT reference calculations that supply energies and forces.
- **[../CDD/FINAL_REPORT.md](../CDD/FINAL_REPORT.md)** — the Pd–O descriptor screen (§4), the distance/ICOHP scaling, and the negative results discussed in §8.1.

## 12. Appendix — Seven properties, one script

The seven properties are stated in Sections 2–6. The table below maps each to the identity that is actually tested and to the residual measured by `_scripts/verify_spherical_harmonics.py` on this machine (torch 2.13, scipy 1.15, double precision, $\ell_{max}=3$).

| Property | Section | Identity tested | Measured residual |
|---|---|---|---:|
| Irreducibility | §3 | $D$ is block diagonal by $\ell$ | $1.3\times10^{-14}$ |
| Equivariance | §3 | $Y(Qv)=D(Q)Y(v)$ | $5.7\times10^{-15}$ |
| Orthogonality | §5.2 | $D^{\mathsf T}D=I$ | $4.3\times10^{-15}$ |
| Group law | §5.2 | $D(Q_1Q_2)=D(Q_1)D(Q_2)$ | $9.6\times10^{-15}$ |
| Orthonormality | §2.2 | $\langle Y_a,Y_b\rangle=\delta_{ab}$ | $1.0\times10^{-14}$ |
| Parity | §6 | $Y(-v)=(-1)^\ell Y(v)$ | $6.2\times10^{-16}$ |
| CG coupling | §4 | $1\otimes1=0\oplus1\oplus2$ (Cartesian) | $2.8\times10^{-17}$ |
| Addition theorem | §2.2 | $\sum_m Y_{\ell m}(x)Y_{\ell m}(y)=\frac{2\ell+1}{4\pi}P_\ell(x\cdot y)$ | $6.7\times10^{-16}$ |

For the CG check, $M=\mathbf a\mathbf b^{\mathsf T}$ is split into $\mathrm{tr}(M)/3$, the antisymmetric part (the axial vector $-\tfrac12[\mathbf a\times\mathbf b]_\times$), and the symmetric traceless part; each is rotated and compared with its expected transform. Setting $\mathbf a=\mathbf b$ makes the antisymmetric part vanish, which is the same statement as "the $L=1$ channel of a self-product is empty".

Completeness is checked separately, because it is a convergence statement rather than an identity. Fitting $f(\hat{\mathbf r})=1+0.4\hat z+0.3\hat x\hat y$ on a $32\times64$ Gauss–Legendre grid gives:

| Basis | Relative residual |
|---|---:|
| $\ell\le0$ | $2.8\times10^{-1}$ |
| $\ell\le1$ | $6.3\times10^{-2}$ |
| $\ell\le2$ | $9.3\times10^{-15}$ |
| $\ell\le3$ | $9.4\times10^{-15}$ |

The function contains only $\ell\le2$, so the residual reaches round-off at $\ell=2$ and does not improve at $\ell=3$. That is the signature of a converged expansion, not of a residual that must decrease at every added order.

### How the script is built, and what it does not prove

Real spherical harmonics come from `scipy.special.sph_harm_y` and are recombined into an orthonormal real basis with $m=-\ell,\ldots,\ell$. The Wigner matrices are then *derived numerically* from that basis:

```python
def d_matrix(l, q, u=None):
    """Real Wigner matrix from Y(q u) = D(q) Y(u)."""
    u = u if u is not None else ref_dirs(l)   # well-conditioned directions
    return torch.linalg.solve(real_sh(l, u), real_sh(l, u @ q.T)).T
```

Two consequences follow. First, the check tests the basis and the rotation law together: a swapped polar/azimuthal angle or a wrong phase shows up immediately as a large equivariance residual, even though orthonormality and parity still pass. Second, the reference directions must be checked for conditioning. In the first version of the script the frame for $\ell=1$ happened to be singular; `solve` then returned a garbage $D$ while every scalar identity still looked fine. The condition-number guard is not cosmetic.

The residuals are not a proof of any theorem. They are a check that this implementation, in this convention, satisfies the identities it claims. A different library (e3nn, for example) uses a different orthonormal real basis, related by a constant orthogonal matrix; its $D$ matrices differ by that change of basis, while every residual here stays the same.

Reproduce with:

```bash
python _scripts/verify_spherical_harmonics.py
```

Dependencies: `torch` and `scipy` only (no e3nn, no network).
