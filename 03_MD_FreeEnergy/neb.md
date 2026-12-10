# Nudged Elastic Band and the Climbing Image

## 0. Read This First

You know two stable structures. You want the barrier between them.

NEB answers this by turning a **search for one point** (the saddle) into a **relaxation of a chain of points** (the band). The chain is harmless to relax; the saddle is not, because every gradient there is zero.

Four steps:

1. **Interpolate** between the two minima to get $N$ images and a path.
2. **Spring** the images together so they stay evenly spaced.
3. **Project** forces so that the true force only moves images perpendicular to the path, and the spring force only acts along it.
4. **Climb** (CI-NEB): let the highest image feel a reversed parallel force so it settles exactly on the saddle.

The projected force is

$$
\boxed{\;
\mathbf F_i^{\text{NEB}}
=\underbrace{\mathbf F_i-\bigl(\mathbf F_i\cdot\hat{\boldsymbol\tau}_i\bigr)\hat{\boldsymbol\tau}_i}_{\text{true force, perpendicular}}
+\underbrace{k\bigl(\lVert\mathbf R_{i+1}-\mathbf R_i\rVert-\lVert\mathbf R_i-\mathbf R_{i-1}\rVert\bigr)\hat{\boldsymbol\tau}_i}_{\text{spring, parallel}}
\;}
$$

Everything else in this note is a consequence of that one line.

---

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathbf R_i$ | coordinates of image $i$ (a $3N_{\text{atom}}$ vector) |
| $N$ | number of moving images between the fixed endpoints |
| $\mathbf F_i=-\nabla V(\mathbf R_i)$ | true force on image $i$ |
| $\hat{\boldsymbol\tau}_i$ | unit tangent to the path at image $i$ |
| $k$ | spring constant |
| $V$ | potential energy (DFT or MLIP) |
| $E_a$ | activation energy, $V_{\text{saddle}}-V_{\text{initial}}$ |
| $S_{\rm spr}$ | Discrete quadratic spring regularizer for the band |
| $d_i$ | Length of link $\mathbf R_{i+1}-\mathbf R_i$ |
| $\delta\mathbf R_i$ | Virtual displacement of interior image $i$ |

---

## 2. Model structure

| Item | Content |
|---|---|
| State space | A discrete path $\{\mathbf R_i\}_{i=0}^{N}$ in nuclear configuration space, both endpoints fixed; each interior image carries $3N_{\text{atom}}$ coordinates. The path is parameterised by image index, not by arc length. |
| Observable | The energy profile $\{V(\mathbf R_i)\}$, the maximum $V_{\text{saddle}}$, the barrier $E_a$, and the saddle geometry; forces are the negative gradients of the same $V$. |
| Control parameters | Number of images $N$, spring constant $k$, tangent scheme, optimiser and its force threshold, whether climbing image is enabled, and the choice of $V$ (DFT functional or MLIP). |
| Approximation chain | Discrete path (finite $N$); fixed endpoints; local relaxation instead of a global search; projected forces instead of the full gradient; tangent discretisation; converged-but-finite force threshold; for CI-NEB, an approximate saddle from a finite band. |
| Error terms | Discretisation error $O(1/N^2)$ on a smooth path; corner-cutting bias (always lowers the barrier); tangent error near kinks; force-threshold error; potential error if $V$ is an MLIP. |
| Failure criterion | Barrier changes beyond the stated uncertainty when $N$ is doubled; the saddle has other than exactly one imaginary frequency; adjacent images jump; a second potential gives a barrier outside the quoted spread. |

## 3. Why the projections are necessary

Two failures appear if you skip them, and they are **opposite** failures.

### Failure A: no perpendicular projection of the spring force

The spring pulls image $i$ toward its neighbors in **all** directions. Near a curved path it drags the image off the path and toward the nearest minimum. The band "cuts the corner" and the computed barrier is **too low**. This is the classic corner-cutting artefact.

### Failure B: no parallel projection of the true force

The true force always pushes downhill. Along the path, that means every image slides toward whichever endpoint minimum is closer. Images pile up at the two ends, the middle of the band empties, and the path is unresolved.

So:

| Component removed | Failure removed |
|---|---|
| spring, perpendicular | corner cutting |
| true force, parallel | sliding into minima |

"Nudged" refers precisely to these two removals. The method does not invent a force; it **deletes the wrong components**.

---

## 4. The tangent

The projections are only as good as $\hat{\boldsymbol\tau}_i$. A naive central difference

$$
\boldsymbol\tau_i=\mathbf R_{i+1}-\mathbf R_{i-1}
$$

fails when the images are unevenly spaced or when the path has a kink: the tangent then points into the kink and the band oscillates.

The standard fix is the **energy-weighted tangent** (Henkelman & Jónsson): choose the forward or backward difference depending on which neighbor is higher in energy,

$$
\boldsymbol\tau_i=
\begin{cases}
\mathbf R_{i+1}-\mathbf R_i, & V_{i+1}>V_i>V_{i-1}\\[2pt]
\mathbf R_i-\mathbf R_{i-1}, & V_{i+1}<V_i<V_{i-1}\\[2pt]
\text{energy-weighted combination}, & \text{otherwise}
\end{cases}
$$

The idea: near a maximum, the tangent should point **up the slope**, not across it.

---

## 5. Climbing image

Plain NEB keeps the highest image tied to its neighbors by springs. The springs pull it off the saddle, so the barrier is systematically underestimated by an amount that shrinks slowly with the number of images.

CI-NEB removes the spring from that one image and flips its parallel force:

$$
\mathbf F_{i_{\max}}^{\text{CI}}
=\mathbf F_{i_{\max}}-2\bigl(\mathbf F_{i_{\max}}\cdot\hat{\boldsymbol\tau}_{i_{\max}}\bigr)\hat{\boldsymbol\tau}_{i_{\max}}
$$

Read it as: keep the perpendicular part (normal relaxation), and **reverse** the parallel part so it is pushed uphill instead of down. The image then relaxes to the point where the parallel gradient vanishes — the saddle.

Note the cost: CI-NEB converges the saddle **to first order**, and gives no information about the curvature along the path. That must come from a separate frequency calculation.

---

## 6. What the method does not give you

| Claimed | Actually true |
|---|---|
| "the reaction path" | *a* path between the two chosen minima |
| "the barrier" | the barrier **for that path**, given that potential |
| "the mechanism" | a candidate mechanism; other paths may be lower |
| "the transition state" | a stationary point; verify it is a saddle, not a shoulder |

If there is a lower path, NEB will happily converge the higher one. **NEB never searches; it only refines.**

---

## 7. Verification

A converged band is not a validated result. The checks, in order of importance:

1. **One imaginary frequency** at the saddle. Zero means you found a minimum; two or more means a higher-order stationary point, and the path is wrong.
2. **Continuity**: adjacent images must not differ abruptly. A jump means an image fell into a different basin.
3. **Endpoint sanity**: both endpoints fully relaxed, all frequencies real.
4. **Force criterion**: max projected force below threshold (commonly $0.05\ \mathrm{eV}\,\text{Å}$).
5. **Image count**: double $N$. If the barrier moves by more than your error bar, $N$ was too small.

---

## 8. Cost

Per iteration the band needs $N$ energy-and-force evaluations. A typical run is 8–16 images and 100–300 iterations:

$$
\text{evaluations}\approx N\times(\text{iterations})\approx 10^3\text{–}10^4
$$

That is cheap for an MLIP and expensive for DFT. It is the reason NEB moved from "occasional expensive calculation" to "routine workflow" once machine-learned potentials appeared.

---

## 9. Failure modes specific to MLIPs

| Failure | Cause | Symptom |
|---|---|---|
| Barrier off by 0.1–0.3 eV | training set has no saddle-region configurations | path shape looks right, energy does not |
| Barrier error larger than endpoint errors | $E_a$ is a **difference of large numbers** | cancellation amplifies error |
| Path distorted | force and energy from the model are inconsistent | forces disagree with finite differences |
| "Path looks fine but is flat" | model potential is too smooth; corner cutting is worse | barrier decreases as $N$ increases |

The decisive diagnostic: **compare the barrier from two independent models.** A single number hides the problem; a spread does not.

---

## 10. Further derivations

### 9.1 Variational source of the spring force

**Definition.** For fixed endpoints and image coordinates $\mathbf R_0,\ldots,\mathbf R_N$, define the discrete elastic regularizer

$$
S_{\rm spr}=\frac{k}{2}\sum_{i=0}^{N-1}\lVert\mathbf R_{i+1}-\mathbf R_i\rVert^2.
$$

This is an algorithmic penalty for uneven image spacing, not a physical contribution to the system's potential energy. For an interior image $i$, only the two adjacent terms vary. Writing $\delta\mathbf R_i$ for a virtual displacement,

$$
\delta S_{\rm spr}
=k(\mathbf R_i-\mathbf R_{i-1})\cdot\delta\mathbf R_i
+k(\mathbf R_i-\mathbf R_{i+1})\cdot\delta\mathbf R_i.
$$

Therefore

$$
\nabla_{\mathbf R_i}S_{\rm spr}
=k[2\mathbf R_i-\mathbf R_{i-1}-\mathbf R_{i+1}],\qquad
\mathbf F_i^{\rm spr}=-\nabla_{\mathbf R_i}S_{\rm spr}
=k[(\mathbf R_{i+1}-\mathbf R_i)-(\mathbf R_i-\mathbf R_{i-1})].
$$

Let $d_i=\lVert\mathbf R_{i+1}-\mathbf R_i\rVert$. Project this variational force onto the local unit tangent $\hat{\boldsymbol\tau}_i$:

$$
\mathbf F_{i,\parallel}^{\rm spr}
=k\left[(\mathbf R_{i+1}-\mathbf R_i)\cdot\hat{\boldsymbol\tau}_i
-(\mathbf R_i-\mathbf R_{i-1})\cdot\hat{\boldsymbol\tau}_i\right]\hat{\boldsymbol\tau}_i.
$$

**Local-linear approximation.** If both adjacent links are parallel to the local tangent and point in its forward direction, the dot products are $d_i$ and $d_{i-1}$, giving the standard NEB spring term $k(d_i-d_{i-1})\hat{\boldsymbol\tau}_i$. For a curved or kinked discrete band, the projected variational expression need not equal that scalar-length form exactly; standard NEB uses the latter as a tangent-directed reparameterization force.

Why a spring? The quadratic link functional is the simplest smooth local regularizer whose projected gradient drives neighboring segment lengths toward equality. A hard equal-spacing constraint would instead require solving coupled nonlinear constraints at every relaxation step; this becomes awkward when the path bends, images cross geometrically, or a tangent changes. The spring supplies a soft, stable parameterization while leaving the physical path determined by perpendicular energy forces. This is an algorithmic design choice, not a theorem that no other reparameterizer can work.

**Approximation and consequence.** NEB deletes the perpendicular spring component and the parallel physical-force component. The resulting projected force is not the full gradient of $V+S_{\rm spr}$; this deliberate nonconservative projection prevents corner cutting and image sliding. At finite image count, the spring constant and tangent discretization can affect image placement and numerical barrier error, so converge the band and test image refinement.

## 11. Checklist

Record these with every NEB run:

- [ ] endpoints: method, convergence, frequencies all real
- [ ] images $N$, spring constant $k$, optimizer, force threshold
- [ ] tangent scheme (energy-weighted or not)
- [ ] CI-NEB enabled for exactly one image
- [ ] saddle verified: exactly one imaginary frequency, and its mode visualised
- [ ] $N$ doubled once; barrier change recorded
- [ ] second potential (if MLIP): barrier from both, spread reported

---

## Relation

- **[geometry_optimization_vibrations.md](../02_Interfaces/geometry_optimization_vibrations.md)** —— NEB 的
  两个端点来自几何优化。
- **[reaction_coordinate_umbrella_wham.md](reaction_coordinate_umbrella_wham.md)** —— NEB
  给的是零温最小能量路径，伞形采样给的是有限温自由能路径，二者不是同一个量。
- **[dft_model_validation.md](../05_Validation/dft_model_validation.md)** —— 势垒对泛函敏感，这是模型误差。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
