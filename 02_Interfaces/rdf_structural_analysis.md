# Radial Distribution Functions and Structural Analysis

## 0. Read This First: The Whole Idea in One Page

An RDF compares the observed pair density at separation $r$ with the pair density expected for an ideal reference fluid at the chosen number density. Here $g_{\alpha\beta}(r)$ is the partial pair distribution and $\rho_\beta$ is the number density of species $\beta$. The coordination number $\mathrm{CN}_{\alpha\beta}(r_c)$ is the mean number of $\beta$ neighbors within radius $r_c$ around one $\alpha$ atom. For a homogeneous isotropic one-component system, $g(r)\to1$ at large $r$ in the thermodynamic limit; peaks mark enhanced pair probability relative to that reference.

$$
\boxed{\mathrm{CN}_{\alpha\beta}(r_c)=4\pi\rho_\beta\int_0^{r_c}g_{\alpha\beta}(r)r^2\,dr}
$$

This coordination number is an integral under a stated normalization and density convention. It is not generally an integer and depends on the cutoff or first minimum chosen. A finite simulation cell only contains independent minimum-image pair vectors up to roughly half its shortest box dimension; beyond that, spherical shells are incomplete or self-overlap with periodic images. Interfacial systems are anisotropic, so a bulk three-dimensional RDF can average away layering and orientation. Use density profiles and in-plane or layer-resolved correlations when they match the question.

The Fourier transform of $g(r)-1$ gives the structure factor under a specified convention. That connection is exact for an infinite homogeneous system with the stated definitions; a finite trajectory, finite box, window, and reciprocal-space grid introduce sampling and truncation errors. Comparing to diffraction requires scattering weights, isotope composition, and experimental resolution, not just an unweighted RDF transform.

Throughout, distinguish **definitions** (normalization and observables), **identities** (Fourier relations under stated conditions), and **approximations** (finite bins, finite trajectory, finite cell, isotropic averaging).

## 1. Notation

| Symbol | Meaning |
|---|---|
| $N_\alpha,N_\beta$ | Number of atoms of species $\alpha,\beta$ |
| $V,\Omega$ | Cell volume |
| $\rho_\alpha=N_\alpha/V$ | Number density of species $\alpha$ in a homogeneous bulk reference |
| $g_{\alpha\beta}(r)$ | Partial radial distribution function under the ordered-pair convention below |
| $h_{\alpha\beta}(r)=g_{\alpha\beta}(r)-1$ | Total-correlation function |
| $r,\Delta r,r_c$ | Radial distance, bin width, and coordination cutoff |
| $\mathrm{CN}_{\alpha\beta}$ | Mean number of $\beta$ neighbors within $r_c$ around an $\alpha$ atom |
| $S_{\alpha\beta}(q)$ | Partial number-density structure-factor matrix under the stated convention |
| $q$ | Scattering-wavevector magnitude; distinct from atomic charge notation in Bader note |
| $b_\alpha$ | Coherent neutron scattering length for species/isotope $\alpha$ |
| $A,L_z$ | Interface area and cell repeat length normal to interface |
| $\rho(z)$ | One-dimensional number-density profile along the surface normal |
| $\tau$ | Autocorrelation time of a structural observable or bin count |

## 2. Model structure

| Item | Content |
|---|---|
| State space | Particle coordinates in a periodic cell, species labels, and sampled trajectory frames; ensemble/cell constraints define the probability distribution. |
| Observable | Pair counts normalized by ideal reference counts, coordination integrals, density profiles, and Fourier-transformed correlations. |
| Control parameters | Species selection, ordered/unordered pair convention, density normalization, bin width, $r_{\max}$, layer definitions, and frame/block selection. |
| Approximation chain | Finite trajectory sampling; histogram binning; finite periodic cell/minimum image; isotropic or layer averaging; finite radial cutoff/window; optional comparison to classical scattering weights. |
| Error terms | Correlated-frame sampling error; pair-count noise growing at large $r$; finite-size and shell truncation; normalization bias; anisotropy loss; transform-window and experimental-resolution error. |
| Failure criterion | $r_{\max}$ exceeds a valid minimum-image range, density/pair normalization is inconsistent, block estimates disagree, or bulk isotropic assumptions are applied to a strongly anisotropic interface. |

## 3. Definition and normalization of $g(r)$

### 3.1 Pair density definition

For a homogeneous mixture, define the ordered partial pair density by

$$
\rho^{(2)}_{\alpha\beta}(\mathbf r_1,\mathbf r_2)
=\left\langle\sum_{i\in\alpha}\sum_{j\in\beta}'
\delta(\mathbf r_1-\mathbf r_i)\delta(\mathbf r_2-\mathbf r_j)\right\rangle.
$$

The prime excludes $i=j$ when $\alpha=\beta$. Homogeneity means this density depends only on $\mathbf r=\mathbf r_2-\mathbf r_1$. **Definition:**

$$
\rho^{(2)}_{\alpha\beta}(\mathbf r_1,\mathbf r_2)
=\rho_\alpha\rho_\beta g_{\alpha\beta}(r),\qquad r=|\mathbf r|,
$$

when the system is also isotropic. In a finite canonical cell, one may use $N_\beta/V$ or the finite-population reference $(N_\beta-\delta_{\alpha\beta})/V$; state the estimator convention. The difference is $O(1/N)$ and can matter in small cells.

### 3.2 Histogram estimator

For a shell $[r,r+\Delta r]$, its volume is exactly

$$
\Delta V_r=\frac{4\pi}{3}\left[(r+\Delta r)^3-r^3\right].
$$

Let $C_{\alpha\beta}(r)$ be the number of ordered pairs in that shell, averaged over frames or accumulated consistently. An ideal homogeneous reference has expected ordered count $N_\alpha\rho_\beta\Delta V_r$ under the bulk normalization. Thus the estimator is

$$
g_{\alpha\beta}(r)\approx\frac{C_{\alpha\beta}(r)}{N_\alpha\rho_\beta\Delta V_r}.
$$

This is a finite-bin estimator: it estimates a shell average, not the point value at the bin center. If unique unordered same-species pairs are counted, the numerator and ideal-gas denominator both require a factor-of-two adjustment. Counting unordered pairs but retaining the ordered-pair denominator makes $g$ too small by about two.

The density in the denominator must match the sampled phase and reference. Bulk liquid oxygen RDFs use bulk number density. A slab-wide density that includes vacuum is not the local liquid density and suppresses the normalized RDF artificially.

### 3.3 Coordination number

The expected number of $\beta$ atoms in a spherical shell of radius $r$ and thickness $dr$ around a tagged $\alpha$ atom is

$$
d\mathrm{CN}_{\alpha\beta}=\rho_\beta g_{\alpha\beta}(r)4\pi r^2dr.
$$

Integrating from zero to $r_c$ gives

$$
\mathrm{CN}_{\alpha\beta}(r_c)=4\pi\rho_\beta\int_0^{r_c}g_{\alpha\beta}(r)r^2dr.
$$

In a histogram, the consistent shell-sum estimate is $\sum_k\rho_\beta g_k\Delta V_k$. Choosing $r_c$ at the first minimum is a structural convention; thermal broadening and overlapping shells can make that minimum ambiguous. Report the value of $r_c$ and preferably show sensitivity to a reasonable range.

## 4. Finite-size geometry and periodic boundaries

### 4.1 Minimum-image validity

For an orthorhombic cell with side lengths $L_x,L_y,L_z$, a spherical shell is fully represented under the minimum-image convention only while

$$
r<\tfrac12\min(L_x,L_y,L_z).
$$

For a general cell, the corresponding limit is the inradius of the Wigner-Seitz cell of the periodic lattice (half the shortest nonzero lattice translation in the relevant minimum-image metric). Using $r>L/2$ for a cubic box makes shells overlap with periodic images or become incomplete; the resulting tail is not a bulk RDF estimate.

The finite-size restriction is geometric and separate from statistical convergence. Even below the limit, a small box constrains long-wavelength density fluctuations and can suppress or distort long-range structure. Replicating a small configuration does not add independent long-wavelength physics.

### 4.2 Slab cells

In a slab periodic in $x,y,z$ with vacuum along $z$, a three-dimensional isotropic shell samples a large fraction of vacuum and mixes bulk-like in-plane neighbors with the finite interfacial normal direction. A conventional bulk normalization by $N/V$ is especially inappropriate because $V$ includes vacuum.

Use a planar density profile for species $\alpha$:

$$
\rho_\alpha(z)=\frac{\langle N_\alpha([z,z+\Delta z])\rangle}{A\Delta z},
$$

with a clearly stated bin origin and periodic wrapping. This is a number density in the bin and should not be confused with electron density.

For atoms selected in a layer, a two-dimensional in-plane RDF can be normalized as

$$
g^{2D}_{\alpha\beta}(r_\parallel)=
\frac{C_{\alpha\beta}(r_\parallel)}{N_\alpha\rho^{2D}_\beta\,2\pi r_\parallel\Delta r_\parallel},
$$

for narrow bins and an isotropic in-plane distribution. Here $\rho^{2D}_\beta=N_\beta/A$ for the selected layer. For finite bin width, replace the denominator annulus by $\pi[(r+\Delta r)^2-r^2]$. Layer membership and whether pairs are selected by instantaneous or reference layer must be stated.

Layer-resolved cross-correlations can distinguish water-water, metal-water, and within-layer versus cross-layer structure. If the interface is laterally anisotropic or crystalline, do not assume in-plane angular isotropy without checking; report $g(r_\parallel,\phi)$ or directional correlations where needed.

## 5. Relation to structure factors and scattering

### 5.1 Fourier transform identity

For an infinite homogeneous isotropic one-component system, define the static structure factor by the Fourier transform of density fluctuations. With $h(r)=g(r)-1$ and the convention $S(q)=1+\rho\int h(\mathbf r)e^{-i\mathbf q\cdot\mathbf r}d\mathbf r$,

$$
S(q)=1+4\pi\rho\int_0^\infty h(r)r^2\frac{\sin(qr)}{qr}\,dr.
$$

The radial form follows by orienting $\mathbf q$ along the polar axis and integrating the angular factor:

$$
\int e^{-i\mathbf q\cdot\mathbf r}d\Omega
=2\pi\int_{-1}^{1}e^{-iqr\mu}d\mu
=4\pi\frac{\sin(qr)}{qr}.
$$

The transform relation is an identity under the infinite homogeneous definitions. A finite simulation replaces the infinite integral with a truncated, noisy estimate, so the computed $S(q)$ depends on the radial window and tapering.

### 5.2 Mixtures and neutron weighting

One useful partial number-density convention is

$$
S_{\alpha\beta}(q)=\delta_{\alpha\beta}+\sqrt{\rho_\alpha\rho_\beta}
\int h_{\alpha\beta}(\mathbf r)e^{-i\mathbf q\cdot\mathbf r}d\mathbf r.
$$

Other partial structure-factor conventions place concentration factors differently; never compare partial $S_{\alpha\beta}$ tables without checking definitions.

For isotropic coherent neutron scattering in a simple Faber-Ziman-style normalization, the distinct-structure contribution is commonly written

$$
S_n(q)=1+\frac{\rho}{\langle b\rangle^2}
\sum_{\alpha\beta}c_\alpha c_\beta b_\alpha b_\beta
\int h_{\alpha\beta}(\mathbf r)e^{-i\mathbf q\cdot\mathbf r}d\mathbf r,
\qquad \langle b\rangle=\sum_\alpha c_\alpha b_\alpha.
$$

This expression assumes the stated coherent weighting, isotropic homogeneous sample, and normalization convention. Experimental comparisons also require isotope-specific scattering lengths, instrument resolution, background/self-scattering treatment, and possible inelastic corrections. X-ray weights use q-dependent form factors rather than constant neutron scattering lengths.

An interface is anisotropic; the natural reciprocal-space quantity is generally $S(\mathbf q_\parallel,q_z)$, not only an isotropic function of $q$. Powder averaging or experimental geometry may project that anisotropy, but the projection should be modeled explicitly.

## 6. Normalization pitfalls

| Choice | Correct practice | Common error |
|---|---|---|
| Reference density | Use the density of the phase/layer represented by the ideal reference | Divide liquid pairs by slab density including vacuum |
| Pair ordering | Match ordered or unordered counts to denominator | Count unique pairs and forget factor two |
| Same-species pairs | Exclude self pairs and state finite-$N$ convention | Include $i=j$, creating a spurious zero-distance contribution |
| Species labels | Define alpha/beta and whether water means O-O, O-H, or molecular centers | Call several distinct partials "the water RDF" |
| Cell distance | Apply minimum image with correct triclinic geometry | Use raw wrapped coordinate differences |
| Layer assignment | Define boundaries and update rule | Mix atoms across layers without stating it |
| Time averaging | Normalize frame-wise or from total counts consistently | Divide counts from only selected frames by full trajectory length |

For frame-wise normalization in NPT, instantaneous volume and density vary. Averaging normalized per-frame RDFs and normalizing pooled counts are not exactly the same estimator; state which is used. For fixed-volume NVT they coincide more closely apart from weighting details.

## 7. Statistical uncertainty

At small $r$, many frames contribute many pairs to a shell; at large $r$, the shell volume grows but the finite box and correlation structure limit independent information. In a bulk ideal reference, expected pair count scales approximately as $N_\alpha\rho_\beta 4\pi r^2\Delta r$ per frame, but pair counts within one frame are correlated, and adjacent frames are correlated. Therefore Poisson counting errors alone usually underestimate uncertainty.

Divide the trajectory into blocks longer than the relevant structural autocorrelation time. Compute the RDF and coordination number in each block, then use the variation among block estimates. If blocks are too short, their errors are correlated; if there are too few blocks, the error estimate is unstable. Increasing $r$ generally increases sensitivity to finite-size effects and often worsens uncertainty in the tail.

Use the same bin width and normalization across compared systems. A visually smooth curve obtained by heavy binning or smoothing can conceal uncertainty. Report unsmoothed estimates or specify the smoothing kernel and retain block-based uncertainties.

## 8. Failure modes

| Failure | Symptom | Diagnosis |
|---|---|---|
| $r_{\max}$ too large | Tail bends or oscillates near cell half-length | Enforce minimum-image limit and report $r_{\max}/L_{\min}$ |
| Wrong density normalization | Bulk plateau differs strongly from one or slab RDF is suppressed | Check phase volume, vacuum exclusion, and frame-wise density |
| Pair double-count error | RDF amplitude near all distances is about half/double expected | Audit ordered/unordered counting and self-pair exclusion |
| Interface isotropized | Layering/orientation disappear into a broad RDF | Use $\rho(z)$, in-plane RDF, and layer-resolved partials |
| Insufficient sampling | First minimum/coordination changes across time blocks | Extend production and estimate correlation times |
| Small-box artifact | Long-range peaks or fluctuations differ with cell size | Increase lateral dimensions and compare independent cells |
| Misleading structure-factor transform | Strong low-$q$ ripples or window dependence | Vary $r_{\max}$, taper $h(r)$, and compare direct reciprocal-space estimates |
| Misread coordination | Noninteger CN reported as a fixed chemical valence | State $r_c$ and interpret as a mean neighbor count under that cutoff |

## 9. Reporting checklist

- [ ] Ensemble, temperature, cell vectors, box dimensions, atom counts, and trajectory duration
- [ ] Species definitions and partial pairs (for water, specify O-O, O-H, H-H, etc.)
- [ ] Ordered/unordered pair convention, self exclusion, density used, and normalization formula
- [ ] Bin width, $r_{\max}$, minimum-image criterion, and any smoothing/window
- [ ] Coordination cutoff and numerical integration convention
- [ ] For interfaces: vacuum thickness, area, $\rho(z)$ binning, layer boundaries, and 2D normalization density
- [ ] Frame stride, equilibration discard, block length/count, autocorrelation estimate, and uncertainty
- [ ] For $S(q)$/experiment: transform convention, scattering lengths/form factors, isotope mixture, resolution, and anisotropic projection

---

## Relation

- **[interface_profiles.md](interface_profiles.md)** —— 平面平均给出层结构，RDF 给出配位。
- **[aimd.md](../03_MD_FreeEnergy/aimd.md)** —— RDF 来自轨迹，轨迹的采样质量决定 RDF 是否收敛。
- **[cross_method_validation.md](../05_Validation/cross_method_validation.md)** —— 两种方法给出相同 RDF 是
  结构层面的交叉验证，不涉及能量。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
