# Plane-Wave Expansion of Wavefunctions in VASP

## 0. Read This First: The Whole Idea in One Page

This note answers one practical question:

> How does VASP turn a periodic Kohn-Sham equation into a finite numerical problem?

The answer is a sequence of four reductions:

1. **Crystal periodicity** means that translating the system by a lattice vector does not change its potential.
2. **Bloch's theorem** uses that symmetry to label a wavefunction by a wavevector $\mathbf{k}$ and write it as a plane wave times a periodic function.
3. **Fourier expansion** writes that periodic function as a sum of plane waves indexed by reciprocal lattice vectors $\mathbf{G}$.
4. **`ENCUT` truncation** keeps only the plane waves whose kinetic energy is below the cutoff, turning the infinite sum into a finite vector of coefficients.

The central formula is therefore

$$
\psi_{n\mathbf{k}}(\mathbf{r})
=\frac{1}{\sqrt{\Omega}}
\sum_{\mathbf{G}}c_{n\mathbf{k}}(\mathbf{G})
e^{i(\mathbf{k}+\mathbf{G})\cdot\mathbf{r}}.
$$

Read this formula from right to left:

- $e^{i(\mathbf{k}+\mathbf{G})\cdot\mathbf{r}}$ is one basis function, a plane wave.
- $\mathbf{k}$ identifies the point being sampled in the first Brillouin zone.
- $\mathbf{G}$ runs over the reciprocal-lattice points compatible with the crystal periodicity.
- $c_{n\mathbf{k}}(\mathbf{G})$ says how much of that plane wave is present in band $n$ at $\mathbf{k}$.
- VASP solves for these coefficients.

The eigenproblem is solved at every selected $\mathbf{k}$-point for the bands requested by the calculation. The occupied wavefunctions are then used to build the electron density, the density gives a new effective potential, and the cycle is repeated until the density and energy stop changing. This is the self-consistent field (SCF) loop.

### 0.1 Notation used throughout

| Symbol | Meaning | A useful way to think about it |
|---|---|---|
| $\mathbf{a}_1,\mathbf{a}_2,\mathbf{a}_3$ | Real-space primitive vectors | Unit-cell edges |
| $\mathbf{R}$ | $n_1\mathbf{a}_1+n_2\mathbf{a}_2+n_3\mathbf{a}_3$ | Translation to an equivalent cell |
| $\mathbf{b}_1,\mathbf{b}_2,\mathbf{b}_3$ | Reciprocal primitive vectors | Fourier-space unit-cell edges |
| $\mathbf{G}$ | $m_1\mathbf{b}_1+m_2\mathbf{b}_2+m_3\mathbf{b}_3$ | Allowed reciprocal-lattice shift |
| $\mathbf{k}$ | Wavevector in the first Brillouin zone | Which crystal momentum is being sampled |
| $n$ | Band index | Which eigenstate at the same $\mathbf{k}$ |
| $\Omega$ | Real-space unit-cell volume | Volume used for normalization |
| $E_{\text{cut}}$ | Plane-wave kinetic-energy cutoff | How many basis functions are retained |
| $c_{n\mathbf{k}}(\mathbf{G})$ | Plane-wave coefficient | Unknown solved by diagonalization |

The symbols $\mathbf{k}$ and $\mathbf{G}$ are related but play different roles. The chosen $\mathbf{k}$ labels one problem in the Brillouin zone; the many $\mathbf{G}$ values form the basis used inside that problem.

### 0.2 Real space and reciprocal space are two descriptions of the same calculation

| Real-space question | Reciprocal-space answer |
|---|---|
| Is the crystal periodic? | Use lattice vectors $\mathbf{R}$ and reciprocal vectors $\mathbf{G}$. |
| How does the wavefunction vary? | Expand it in plane waves. |
| How does the kinetic operator act? | It is diagonal: each plane wave has a known kinetic energy. |
| How does the potential act? | It couples plane waves through Fourier components of the potential. |
| How is the density evaluated? | Transform plane-wave coefficients to a real-space FFT grid. |
| How is the SCF loop closed? | Transform the new density back to reciprocal space to build the next Hamiltonian. |

This real-space/reciprocal-space alternation is why FFTs are central to plane-wave DFT.

## Overview

The foundation of plane-wave DFT codes like VASP rests on two ideas: **Bloch's theorem**, which encodes the periodicity of the crystal lattice into the form of the wavefunction, and **reciprocal-space discretization**, which converts an infinite basis-set problem into a finite matrix diagonalization. This document develops the mathematics step by step, from the single-electron wavefunction to the Hamiltonian matrix, and explains how each VASP keyword maps onto the theory.

---

## 1. Bloch's Theorem and the Plane-Wave Expansion

### 1.1 The periodic potential

A crystal lattice is defined by a set of **Bravais lattice vectors**

$$
\mathbf{R} = n_1 \mathbf{a}_1 + n_2 \mathbf{a}_2 + n_3 \mathbf{a}_3, \qquad n_i \in \mathbb{Z},
$$

where $\mathbf{a}_1, \mathbf{a}_2, \mathbf{a}_3$ are the primitive lattice vectors. The set of all $\mathbf{R}$ forms a group under addition: the sum of any two lattice vectors is another lattice vector, and the inverse $-\mathbf{R}$ is also a lattice vector.

In a crystal, the arrangement of nuclei creates an electrostatic potential that is periodic with the lattice. Within Kohn–Sham density functional theory, the **effective potential** — which includes the external (nuclear) potential, the Hartree potential, and the exchange–correlation potential — inherits this periodicity:

$$
V_{\text{eff}}(\mathbf{r} + \mathbf{R}) = V_{\text{eff}}(\mathbf{r}) \quad \forall\, \mathbf{R} \in \text{lattice}.
$$

This single constraint — that the potential is invariant under all lattice translations — is enough to determine the general form of the electronic wavefunctions.

### 1.2 Bloch's theorem: proof from translation symmetry

**Define the translation operator.** For each lattice vector $\mathbf{R}$, define the translation operator $\hat{T}_{\mathbf{R}}$ by its action on a function:

$$
\hat{T}_{\mathbf{R}} f(\mathbf{r}) = f(\mathbf{r} + \mathbf{R}).
$$

**Step 1: $\hat{T}_{\mathbf{R}}$ commutes with $\hat{H}$.**

The single-electron Kohn–Sham Hamiltonian is

$$
\hat{H} = -\frac{\hbar^2}{2m}\nabla^2 + V_{\text{eff}}(\mathbf{r}).
$$

The kinetic energy operator $-\nabla^2$ is invariant under any translation (derivatives don't change when you shift the origin). The potential satisfies $V_{\text{eff}}(\mathbf{r} + \mathbf{R}) = V_{\text{eff}}(\mathbf{r})$ by assumption. Therefore:

$$
[\hat{H}, \hat{T}_{\mathbf{R}}] = 0 \quad \forall\, \mathbf{R}.
$$

**Step 2: Shared eigenstates.**

Since $\hat{H}$ commutes with every $\hat{T}_{\mathbf{R}}$, and the translation operators commute with each other ($\hat{T}_{\mathbf{R}_1}\hat{T}_{\mathbf{R}_2} = \hat{T}_{\mathbf{R}_1 + \mathbf{R}_2} = \hat{T}_{\mathbf{R}_2}\hat{T}_{\mathbf{R}_1}$), we can find simultaneous eigenstates of $\hat{H}$ and all $\hat{T}_{\mathbf{R}}$.

**Step 3: Eigenvalues of $\hat{T}_{\mathbf{R}}$ are phase factors.**

Let $\psi$ be a simultaneous eigenstate:

$$
\hat{T}_{\mathbf{R}} \psi(\mathbf{r}) = \psi(\mathbf{r} + \mathbf{R}) = c(\mathbf{R}) \, \psi(\mathbf{r}).
$$

Since $\hat{T}_{\mathbf{R}_1} \hat{T}_{\mathbf{R}_2} = \hat{T}_{\mathbf{R}_1 + \mathbf{R}_2}$, the eigenvalues must satisfy

$$
c(\mathbf{R}_1) \, c(\mathbf{R}_2) = c(\mathbf{R}_1 + \mathbf{R}_2).
$$

This is a **homomorphism** from the additive group of lattice vectors to the multiplicative group of complex numbers. The only solutions that keep $\psi$ normalizable (i.e., $|c(\mathbf{R})| = 1$) are

$$
c(\mathbf{R}) = e^{i\mathbf{k} \cdot \mathbf{R}},
$$

for some vector $\mathbf{k}$. (Proof: write $c(\mathbf{R}) = e^{f(\mathbf{R})}$ where $f$ is additive: $f(\mathbf{R}_1) + f(\mathbf{R}_2) = f(\mathbf{R}_1 + \mathbf{R}_2)$. The only such functions linear in $\mathbf{R}$ are $f(\mathbf{R}) = i\mathbf{k}\cdot\mathbf{R}$ for some $\mathbf{k}$, where the factor of $i$ ensures $|c| = 1$.)

**Step 4: The Bloch form.**

We have shown that every eigenstate of $\hat{H}$ satisfies

$$
\psi(\mathbf{r} + \mathbf{R}) = e^{i\mathbf{k} \cdot \mathbf{R}} \, \psi(\mathbf{r}).
$$

Define $u(\mathbf{r}) = e^{-i\mathbf{k}\cdot\mathbf{r}} \psi(\mathbf{r})$. Then

$$
u(\mathbf{r} + \mathbf{R}) = e^{-i\mathbf{k}\cdot(\mathbf{r}+\mathbf{R})} \psi(\mathbf{r}+\mathbf{R}) = e^{-i\mathbf{k}\cdot\mathbf{r}} e^{-i\mathbf{k}\cdot\mathbf{R}} \cdot e^{i\mathbf{k}\cdot\mathbf{R}} \psi(\mathbf{r}) = e^{-i\mathbf{k}\cdot\mathbf{r}} \psi(\mathbf{r}) = u(\mathbf{r}).
$$

Therefore $u(\mathbf{r})$ is periodic with the lattice, and

$$
\boxed{\psi_{n\mathbf{k}}(\mathbf{r}) = e^{i\mathbf{k} \cdot \mathbf{r}} \, u_{n\mathbf{k}}(\mathbf{r}), \qquad u_{n\mathbf{k}}(\mathbf{r} + \mathbf{R}) = u_{n\mathbf{k}}(\mathbf{r}).}
$$

This is **Bloch's theorem**. The vector $\mathbf{k}$ labels the eigenvalue of the translation operator and is called the **crystal momentum** or **wavevector**. The index $n$ is the **band index**, enumerating different solutions at the same $\mathbf{k}$.

**Physical meaning:** The electron is not localized at any single cell. The probability density $|\psi(\mathbf{r})|^2 = |u(\mathbf{r})|^2$ has the same pattern in every unit cell, although it can vary strongly within each cell around the atoms and bonds. The phase factor $e^{i\mathbf{k}\cdot\mathbf{r}}$ encodes how the wavefunction's phase advances from cell to cell, analogous to a free-electron plane wave $e^{i\mathbf{k}\cdot\mathbf{r}}$ modulated by a periodic envelope.

> **Important distinction:** Bloch periodicity does not mean that $\psi_{n\mathbf{k}}(\mathbf{r})$ itself is periodic. In general, it acquires a phase when moved by one lattice vector. The periodic object is $u_{n\mathbf{k}}(\mathbf{r})$, and the probability density $|\psi_{n\mathbf{k}}(\mathbf{r})|^2$ is periodic.

### 1.2.1 A one-dimensional picture

For a one-dimensional lattice with spacing $a$, Bloch's theorem is simply

$$
\psi_k(x+a)=e^{ika}\psi_k(x).
$$

The magnitude repeats from cell to cell, while the phase advances by $ka$. If $ka=0$, the wavefunction has the same phase in neighboring cells. If $ka=\pi$, neighboring cells differ by a minus sign. This is why $k$ is often called a crystal wavevector: it records how the state changes under translation, rather than being an ordinary free-particle momentum in every situation.

### 1.3 Plane-wave expansion of the periodic part

Since $u_{n\mathbf{k}}(\mathbf{r})$ is periodic on the lattice, it can be expanded as a **Fourier series**. To see why the Fourier components live on reciprocal lattice vectors, consider the orthogonality relation for plane waves on the unit cell:

$$
\frac{1}{\Omega} \int_{\Omega} e^{i(\mathbf{G} - \mathbf{G}') \cdot \mathbf{r}} \, d\mathbf{r} = \delta_{\mathbf{G}\mathbf{G}'},
$$

which holds when $\mathbf{G} - \mathbf{G}'$ is a reciprocal lattice vector (the integral of $e^{i\mathbf{G}''\cdot\mathbf{r}}$ over one unit cell is $\Omega$ if $\mathbf{G}'' = 0$ and $0$ otherwise). This means the set $\{e^{i\mathbf{G}\cdot\mathbf{r}} / \sqrt{\Omega}\}$ forms an **orthonormal basis** for square-integrable periodic functions on the unit cell.

Therefore we can write

$$
u_{n\mathbf{k}}(\mathbf{r}) = \frac{1}{\sqrt{\Omega}} \sum_{\mathbf{G}} c_{n\mathbf{k}}(\mathbf{G}) \, e^{i\mathbf{G} \cdot \mathbf{r}},
$$

and the coefficients are obtained by projection:

$$
c_{n\mathbf{k}}(\mathbf{G}) = \frac{1}{\sqrt{\Omega}} \int_{\Omega} u_{n\mathbf{k}}(\mathbf{r}) \, e^{-i\mathbf{G} \cdot \mathbf{r}} \, d\mathbf{r}.
$$

Substituting back:

$$
\boxed{
\psi_{n\mathbf{k}}(\mathbf{r}) = \frac{1}{\sqrt{\Omega}} \sum_{\mathbf{G}} c_{n\mathbf{k}}(\mathbf{G}) \, e^{i(\mathbf{k} + \mathbf{G}) \cdot \mathbf{r}}
}
$$

Each term in the sum is a **plane wave** with wavevector $\mathbf{k} + \mathbf{G}$. The entire Bloch state is a superposition of plane waves, all sharing the same $\mathbf{k}$ but differing by reciprocal lattice vectors $\mathbf{G}$. The coefficients $c_{n\mathbf{k}}(\mathbf{G})$ are the unknowns to be determined by solving the Kohn–Sham equations.

**Why only $\mathbf{k} + \mathbf{G}$ and not arbitrary wavevectors?** This is the key insight. If we tried to include a plane wave with wavevector $\mathbf{k} + \mathbf{q}$ where $\mathbf{q}$ is not a reciprocal lattice vector, the resulting function would not satisfy Bloch's theorem — it would not have the correct translation property. The lattice periodicity **quantizes** the allowed wavevectors into a discrete set of "rungs" centered on $\mathbf{k}$.

### 1.3.1 How to read the coefficient expansion

The expansion is a Fourier series for the periodic part, followed by multiplication by the Bloch phase:

$$
u_{n\mathbf{k}}(\mathbf{r})
=\frac{1}{\sqrt{\Omega}}
\sum_{\mathbf{G}}c_{n\mathbf{k}}(\mathbf{G})e^{i\mathbf{G}\cdot\mathbf{r}}
\quad\Longrightarrow\quad
\psi_{n\mathbf{k}}(\mathbf{r})
=e^{i\mathbf{k}\cdot\mathbf{r}}u_{n\mathbf{k}}(\mathbf{r}).
$$

The coefficients are not probabilities by themselves. For a normalized state, $|c_{n\mathbf{k}}(\mathbf{G})|^2$ is the weight of that basis component in the chosen normalization, but the observable density in real space comes from the coherent sum of all components:

$$
|\psi_{n\mathbf{k}}(\mathbf{r})|^2
=\frac{1}{\Omega}
\left|
\sum_{\mathbf{G}}c_{n\mathbf{k}}(\mathbf{G})e^{i(\mathbf{k}+\mathbf{G})\cdot\mathbf{r}}
\right|^2.
$$

The square contains cross terms between different plane waves. Those interference terms are what allow a smooth plane-wave basis to describe bonding charge, nodes, and spatial modulation.

### 1.4 Reciprocal lattice vectors

The **reciprocal lattice** is the Fourier-space counterpart of the real-space Bravais lattice. Its primitive vectors $\mathbf{b}_1, \mathbf{b}_2, \mathbf{b}_3$ are defined by

$$
\mathbf{a}_i \cdot \mathbf{b}_j = 2\pi \delta_{ij},
$$

which gives explicitly

$$
\mathbf{b}_1 = \frac{2\pi}{\Omega} (\mathbf{a}_2 \times \mathbf{a}_3), \quad
\mathbf{b}_2 = \frac{2\pi}{\Omega} (\mathbf{a}_3 \times \mathbf{a}_1), \quad
\mathbf{b}_3 = \frac{2\pi}{\Omega} (\mathbf{a}_1 \times \mathbf{a}_2),
$$

where $\Omega = \mathbf{a}_1 \cdot (\mathbf{a}_2 \times \mathbf{a}_3)$ is the unit cell volume. One can verify that $\mathbf{a}_i \cdot \mathbf{b}_j = \frac{2\pi}{\Omega} \mathbf{a}_i \cdot (\mathbf{a}_{j+1} \times \mathbf{a}_{j+2}) = 2\pi \delta_{ij}$ by the cyclic property of the scalar triple product.

Any reciprocal lattice vector is an integer combination:

$$
\mathbf{G} = m_1 \mathbf{b}_1 + m_2 \mathbf{b}_2 + m_3 \mathbf{b}_3, \qquad m_i \in \mathbb{Z}.
$$

**Physical interpretation of reciprocal space:**

- Each point $\mathbf{G}$ in reciprocal space corresponds to a family of lattice planes in real space. The plane spacing is $d = 2\pi / |\mathbf{G}|$, and the plane normal is $\hat{\mathbf{G}}$. This is the origin of Bragg's law: constructive interference of waves scattered by lattice planes occurs when the momentum transfer equals a reciprocal lattice vector.

- The **first Brillouin zone** is the Wigner–Seitz cell of the reciprocal lattice: the set of points in reciprocal space closer to $\mathbf{G} = 0$ than to any other reciprocal lattice point. It is the natural domain for $\mathbf{k}$ because any $\mathbf{k}$ outside the first BZ can be mapped back by subtracting an appropriate $\mathbf{G}$, yielding an equivalent Bloch state.

**Key consequence:** The periodicity of the lattice in real space forces the reciprocal space to be **discrete**. The allowed plane-wave wavevectors for a given $\mathbf{k}$ are not continuous — they form a grid of points $\mathbf{k} + \mathbf{G}$ centered on $\mathbf{k}$, like a comb of allowed momenta.

---

## 2. How Periodicity Enters the Calculation

Periodicity manifests at three distinct levels, each reducing the computational cost. Understanding all three is essential for setting up VASP calculations correctly.

### 2.1 Real-space periodicity → Reciprocal-space discretization

**Claim:** If $f(\mathbf{r})$ is periodic on the lattice, then its Fourier transform $\tilde{f}(\mathbf{q})$ is non-zero only at $\mathbf{q} = \mathbf{G}$.

**Proof:** The Fourier transform is

$$
\tilde{f}(\mathbf{q}) = \int_{\mathbb{R}^3} f(\mathbf{r}) \, e^{-i\mathbf{q} \cdot \mathbf{r}} \, d\mathbf{r}.
$$

Decompose the integral into unit cells:

$$
\tilde{f}(\mathbf{q}) = \sum_{\mathbf{R}} \int_{\Omega} f(\mathbf{r} + \mathbf{R}) \, e^{-i\mathbf{q} \cdot (\mathbf{r} + \mathbf{R})} \, d\mathbf{r} = \sum_{\mathbf{R}} e^{-i\mathbf{q} \cdot \mathbf{R}} \int_{\Omega} f(\mathbf{r}) \, e^{-i\mathbf{q} \cdot \mathbf{r}} \, d\mathbf{r}.
$$

The sum $\sum_{\mathbf{R}} e^{-i\mathbf{q} \cdot \mathbf{R}}$ is a lattice sum. By the Poisson summation formula,

$$
\sum_{\mathbf{R}} e^{-i\mathbf{q} \cdot \mathbf{R}} = \frac{(2\pi)^3}{\Omega} \sum_{\mathbf{G}} \delta(\mathbf{q} - \mathbf{G}).
$$

Therefore $\tilde{f}(\mathbf{q})$ is a sum of delta functions at reciprocal lattice vectors:

$$
\tilde{f}(\mathbf{q}) = \frac{(2\pi)^3}{\Omega} \sum_{\mathbf{G}} f(\mathbf{G}) \, \delta(\mathbf{q} - \mathbf{G}),
$$

where $f(\mathbf{G}) = \frac{1}{\Omega} \int_{\Omega} f(\mathbf{r}) \, e^{-i\mathbf{G} \cdot \mathbf{r}} \, d\mathbf{r}$ is the Fourier coefficient.

**Physical meaning:** A periodic potential can only scatter an electron by a reciprocal lattice vector. If an electron with wavevector $\mathbf{k}$ interacts with the lattice, the scattered wave has wavevector $\mathbf{k} + \mathbf{G}$. No other momentum transfers are possible because the lattice can only absorb momentum in units of $\hbar\mathbf{G}$ — this is the **conservation of crystal momentum**.

For the effective potential:

$$
V_{\text{eff}}(\mathbf{r}) = \sum_{\mathbf{G}} V_{\text{eff}}(\mathbf{G}) \, e^{i\mathbf{G} \cdot \mathbf{r}},
$$

$$
V_{\text{eff}}(\mathbf{G}) = \frac{1}{\Omega} \int_{\Omega} V_{\text{eff}}(\mathbf{r}) \, e^{-i\mathbf{G} \cdot \mathbf{r}} \, d\mathbf{r}.
$$

This means the potential couples plane waves $\mathbf{k} + \mathbf{G}$ and $\mathbf{k} + \mathbf{G}'$ only through the Fourier component $V_{\text{eff}}(\mathbf{G} - \mathbf{G}')$. There are no continuous integrals over reciprocal space — everything is a discrete sum over the reciprocal lattice.

### 2.2 Bloch's theorem → k-point sampling

Bloch's theorem tells us that $\psi_{n\mathbf{k}}$ and $\psi_{n,\mathbf{k}+\mathbf{G}}$ describe the **same physical state**. To see this explicitly, note that

$$
\psi_{n,\mathbf{k}+\mathbf{G}}(\mathbf{r}) = \frac{1}{\sqrt{\Omega}} \sum_{\mathbf{G}'} c_{n,\mathbf{k}+\mathbf{G}}(\mathbf{G}') \, e^{i(\mathbf{k}+\mathbf{G}+\mathbf{G}') \cdot \mathbf{r}}.
$$

Letting $\mathbf{G}'' = \mathbf{G} + \mathbf{G}'$ (which is also a reciprocal lattice vector), this becomes

$$
\psi_{n,\mathbf{k}+\mathbf{G}}(\mathbf{r}) = \frac{1}{\sqrt{\Omega}} \sum_{\mathbf{G}''} c_{n,\mathbf{k}+\mathbf{G}}(\mathbf{G}'' - \mathbf{G}) \, e^{i(\mathbf{k}+\mathbf{G}'') \cdot \mathbf{r}},
$$

which is the same expansion as $\psi_{n\mathbf{k}}$ with a relabeling of coefficients. Therefore:

- $\mathbf{k}$ is restricted to the **first Brillouin zone** (any $\mathbf{k}$ outside can be folded back).
- The eigenvalues satisfy $\varepsilon_n(\mathbf{k}) = \varepsilon_n(\mathbf{k} + \mathbf{G})$ — the band structure is periodic in reciprocal space.
- Crystal point-group symmetries further reduce the number of **inequivalent** (irreducible) $\mathbf{k}$-points within the first BZ.

**The Brillouin zone and k-point meshes.** In VASP, the `KPOINTS` file specifies the $\mathbf{k}$-point mesh. A Monkhorst–Pack mesh uniformly divides each reciprocal lattice direction into $N_i$ intervals:

$$
\mathbf{k}_{ijk} = \frac{2i - N_i - 1}{2N_i} \mathbf{b}_1 + \frac{2j - N_j - 1}{2N_j} \mathbf{b}_2 + \frac{2k - N_k - 1}{2N_k} \mathbf{b}_3,
$$

for $i = 1, \ldots, N_1$, etc. This generates a uniform grid that does not include $\Gamma = (0,0,0)$ when all $N_i$ are even, and includes $\Gamma$ when any $N_i$ is odd. A $\Gamma$-centered mesh shifts the grid to always include the zone center.

For integrals over the BZ (e.g., total energy, charge density), the discrete sum over $\mathbf{k}$-points approximates

$$
\frac{\Omega_{\text{BZ}}}{(2\pi)^3} \int_{\text{BZ}} f(\mathbf{k}) \, d\mathbf{k} \approx \sum_{\mathbf{k}} w_{\mathbf{k}} \, f(\mathbf{k}),
$$

where $w_{\mathbf{k}}$ are weights determined by symmetry reduction. For the slab models in this project (large cell $\sim 10 \times 9 \times 35$ Å), the Brillouin zone is very small, and $\Gamma$-only sampling is sufficient.

### 2.3 Energy cutoff → Finite basis set

In principle, the sum over $\mathbf{G}$ is infinite. In practice, we truncate it by requiring that the kinetic energy of each plane wave does not exceed a cutoff:

$$
\frac{\hbar^2}{2m} |\mathbf{k} + \mathbf{G}|^2 \leq E_{\text{cut}}.
$$

For a fixed $\mathbf{k}$, this condition selects reciprocal-lattice points inside a sphere centered at $-\mathbf{k}$. The sphere is drawn in reciprocal space, and its radius is

$$
G_{\max}\approx\frac{\sqrt{2mE_{\text{cut}}}}{\hbar}.
$$

So `ENCUT` does not select a fixed number of plane waves. The number changes with cell volume, cell shape, and $\mathbf{k}$-point. Increasing `ENCUT` enlarges the sphere and adds higher-frequency basis functions.

> **Convergence meaning:** An energy, force, or charge is converged with respect to `ENCUT` when increasing the cutoff changes that quantity by less than the tolerance needed for the study. The recommended cutoff in a `POTCAR` is a starting point, not a universal proof of convergence.

**Why kinetic energy as the cutoff criterion?** The plane waves $e^{i(\mathbf{k}+\mathbf{G})\cdot\mathbf{r}}$ are eigenfunctions of the kinetic energy operator $-\frac{\hbar^2}{2m}\nabla^2$ with eigenvalue $\frac{\hbar^2}{2m}|\mathbf{k}+\mathbf{G}|^2$. A plane wave with large $|\mathbf{k}+\mathbf{G}|$ oscillates rapidly in space and carries high kinetic energy. Near atomic nuclei, the all-electron wavefunction has sharp peaks (radial nodes, cusps) that require many high-$|\mathbf{G}|$ plane waves to represent. This is computationally wasteful because core electrons don't participate in bonding.

**Pseudopotentials solve this problem.** A pseudopotential replaces the strong Coulomb potential near the nucleus and the corresponding core-electron oscillations with a smoother effective potential. The valence pseudo-wavefunction is nodeless near the nucleus and can be represented accurately with far fewer plane waves. The PAW (Projector Augmented Wave) method used by VASP goes further: it maintains the mathematical connection between the smooth pseudo-wavefunction and the all-electron wavefunction, allowing recovery of the full-electron density for properties like Bader charges.

**Counting plane waves.** The number of reciprocal lattice points $\mathbf{G}$ satisfying $|\mathbf{k}+\mathbf{G}|^2 \leq 2mE_{\text{cut}}/\hbar^2$ is approximately the volume of a sphere in reciprocal space divided by the volume per reciprocal lattice point:

$$
N_{\text{PW}} \approx \frac{\frac{4}{3}\pi G_{\text{max}}^3}{\Omega_{\text{rec}}} = \frac{\frac{4}{3}\pi \left(\sqrt{2mE_{\text{cut}}}/\hbar\right)^3}{(2\pi)^3 / \Omega} = \frac{\Omega}{6\pi^2} \left(\frac{2mE_{\text{cut}}}{\hbar^2}\right)^{3/2}.
$$

Therefore

$$
\boxed{N_{\text{PW}} \propto \Omega \cdot E_{\text{cut}}^{3/2}.}
$$

This shows that the basis set size grows with both cell volume and cutoff energy. Doubling $E_{\text{cut}}$ increases the basis by a factor of $2^{3/2} \approx 2.83$. A dense, direct diagonalization of an $N_{\text{PW}}\times N_{\text{PW}}$ matrix would scale as $O(N_{\text{PW}}^3)$, but VASP normally uses iterative eigensolvers and FFT-based Hamiltonian applications instead of forming and fully diagonalizing that dense matrix. The scaling estimate still explains why larger cells and higher cutoffs cost more.

### 2.3.1 Why the cutoff is a physical resolution parameter

The wavelength of a plane wave is related to its wavevector by

$$
\lambda=\frac{2\pi}{|\mathbf{k}+\mathbf{G}|}.
$$

Large $|\mathbf{k}+\mathbf{G}|$ means short spatial wavelength and therefore finer resolution. A higher cutoff allows the wavefunction to represent sharper spatial features. PAW potentials make the valence pseudo-wavefunctions smooth enough that a practical cutoff can describe them accurately.

For this reason, `ENCUT` affects more than an abstract matrix size. It controls the spatial resolution of the variational basis and can change total energies, forces, stresses, and charge densities until the basis is converged.

---

## 3. The Hamiltonian Matrix

### 3.1 Derivation from the Kohn–Sham equation

The Kohn–Sham equation is

$$
\hat{H} \psi_{n\mathbf{k}}(\mathbf{r}) = \varepsilon_{n\mathbf{k}} \psi_{n\mathbf{k}}(\mathbf{r}),
$$

where $\hat{H} = -\frac{\hbar^2}{2m}\nabla^2 + V_{\text{eff}}(\mathbf{r})$. Substitute the plane-wave expansion:

$$
\hat{H} \left[ \frac{1}{\sqrt{\Omega}} \sum_{\mathbf{G}'} c_{n\mathbf{k}}(\mathbf{G}') \, e^{i(\mathbf{k}+\mathbf{G}')\cdot\mathbf{r}} \right] = \varepsilon_{n\mathbf{k}} \left[ \frac{1}{\sqrt{\Omega}} \sum_{\mathbf{G}'} c_{n\mathbf{k}}(\mathbf{G}') \, e^{i(\mathbf{k}+\mathbf{G}')\cdot\mathbf{r}} \right].
$$

**Kinetic energy acting on a plane wave:**

$$
-\frac{\hbar^2}{2m}\nabla^2 e^{i(\mathbf{k}+\mathbf{G}')\cdot\mathbf{r}} = \frac{\hbar^2}{2m}|\mathbf{k}+\mathbf{G}'|^2 \, e^{i(\mathbf{k}+\mathbf{G}')\cdot\mathbf{r}}.
$$

**Potential energy acting on a plane wave:**

$$
V_{\text{eff}}(\mathbf{r}) \, e^{i(\mathbf{k}+\mathbf{G}')\cdot\mathbf{r}} = \left[\sum_{\mathbf{G}''} V_{\text{eff}}(\mathbf{G}'') \, e^{i\mathbf{G}''\cdot\mathbf{r}}\right] e^{i(\mathbf{k}+\mathbf{G}')\cdot\mathbf{r}} = \sum_{\mathbf{G}''} V_{\text{eff}}(\mathbf{G}'') \, e^{i(\mathbf{k}+\mathbf{G}'+\mathbf{G}'')\cdot\mathbf{r}}.
$$

Now project both sides onto the bra $\frac{1}{\sqrt{\Omega}} e^{-i(\mathbf{k}+\mathbf{G})\cdot\mathbf{r}}$ by integrating over the unit cell. Using the orthogonality relation $\frac{1}{\Omega}\int_\Omega e^{i(\mathbf{G}'-\mathbf{G})\cdot\mathbf{r}} d\mathbf{r} = \delta_{\mathbf{G}\mathbf{G}'}$:

**Left side (kinetic):**

$$
\frac{1}{\Omega}\int_\Omega \frac{\hbar^2}{2m}|\mathbf{k}+\mathbf{G}'|^2 \, c_{n\mathbf{k}}(\mathbf{G}') \, e^{i(\mathbf{G}'-\mathbf{G})\cdot\mathbf{r}} \, d\mathbf{r} = \frac{\hbar^2}{2m}|\mathbf{k}+\mathbf{G}|^2 \, c_{n\mathbf{k}}(\mathbf{G}).
$$

**Left side (potential):**

$$
\sum_{\mathbf{G}'} c_{n\mathbf{k}}(\mathbf{G}') \sum_{\mathbf{G}''} V_{\text{eff}}(\mathbf{G}'') \, \frac{1}{\Omega}\int_\Omega e^{i(\mathbf{G}'+\mathbf{G}''-\mathbf{G})\cdot\mathbf{r}} \, d\mathbf{r} = \sum_{\mathbf{G}'} c_{n\mathbf{k}}(\mathbf{G}') \, V_{\text{eff}}(\mathbf{G} - \mathbf{G}'),
$$

where we set $\mathbf{G}'' = \mathbf{G} - \mathbf{G}'$ to satisfy the orthogonality condition.

**Right side:**

$$
\varepsilon_{n\mathbf{k}} \, c_{n\mathbf{k}}(\mathbf{G}).
$$

Combining:

$$
\boxed{
\sum_{\mathbf{G}'} \left[ \frac{\hbar^2}{2m}|\mathbf{k}+\mathbf{G}|^2 \delta_{\mathbf{G}\mathbf{G}'} + V_{\text{eff}}(\mathbf{G} - \mathbf{G}') \right] c_{n\mathbf{k}}(\mathbf{G}') = \varepsilon_{n\mathbf{k}} \, c_{n\mathbf{k}}(\mathbf{G}).
}
$$

This is a matrix eigenvalue problem $\mathbf{H}_{\mathbf{k}} \mathbf{c}_{n\mathbf{k}} = \varepsilon_{n\mathbf{k}} \mathbf{c}_{n\mathbf{k}}$ for each $\mathbf{k}$. 

### 3.1.1 What the matrix equation means computationally

For one fixed $\mathbf{k}$, VASP stores the coefficients as a vector:

$$
\mathbf{c}_{n\mathbf{k}}
=\left(
c_{n\mathbf{k}}(\mathbf{G}_1),
c_{n\mathbf{k}}(\mathbf{G}_2),
\ldots,
c_{n\mathbf{k}}(\mathbf{G}_{N_{\text{PW}}})
\right)^T.
$$

The unknown eigenvalue $\varepsilon_{n\mathbf{k}}$ is the energy of band $n$ at that $\mathbf{k}$. The corresponding eigenvector gives the mixture of plane waves that forms the orbital. In other words, the output is not one special plane wave; it is a set of coefficients that makes the kinetic and potential terms balance in the Kohn-Sham equation.

The matrix has two qualitatively different parts:

1. The kinetic term assigns a known energy to each plane wave and therefore appears on the diagonal.
2. The periodic potential scatters one plane wave into another and therefore appears off the diagonal.

If the potential were zero, each plane wave would be an independent eigenstate. The crystal potential is what mixes them and creates bands, gaps, and spatially varying electron density.

### 3.2 Structure of the Hamiltonian matrix

The matrix elements are

$$
H_{\mathbf{k}}(\mathbf{G}, \mathbf{G}') = \underbrace{\frac{\hbar^2}{2m} |\mathbf{k} + \mathbf{G}|^2 \, \delta_{\mathbf{G}\mathbf{G}'}}_{\text{kinetic (diagonal)}} + \underbrace{V_{\text{eff}}(\mathbf{G} - \mathbf{G}')}_{\text{potential (non-diagonal)}}.
$$

**Kinetic energy term — diagonal.**

$$
T(\mathbf{G}) = \frac{\hbar^2}{2m} |\mathbf{k} + \mathbf{G}|^2.
$$

Each plane wave is an eigenfunction of $-\frac{\hbar^2}{2m}\nabla^2$, so the kinetic energy matrix is diagonal. This is one of the great advantages of the plane-wave basis: the kinetic energy requires no integrals at all — just evaluating $|\mathbf{k}+\mathbf{G}|^2$ for each basis function.

**Potential energy term — non-diagonal, but structured.**

$$
V_{\text{eff}}(\mathbf{G} - \mathbf{G}') = \frac{1}{\Omega} \int_{\Omega} V_{\text{eff}}(\mathbf{r}) \, e^{-i(\mathbf{G} - \mathbf{G}') \cdot \mathbf{r}} \, d\mathbf{r}.
$$

This couples different plane waves: a plane wave $\mathbf{k}+\mathbf{G}'$ is scattered into $\mathbf{k}+\mathbf{G}$ by the potential. The coupling strength depends on the Fourier component of the potential at the momentum transfer $\mathbf{G} - \mathbf{G}'$.

**Important property:** The matrix element depends only on the **difference** $\mathbf{G} - \mathbf{G}'$, not on $\mathbf{G}$ and $\mathbf{G}'$ individually. In an ideal regularly indexed basis this is a convolution-like, Toeplitz structure. In actual VASP calculations the cutoff sphere and parallel data layout complicate the literal matrix shape, but the difference structure is still what makes FFT-based matrix–vector products useful.

### 3.2.1 Why VASP does not usually build the full dense matrix

The formal matrix is useful for deriving the equations, but storing every element would be expensive. VASP normally applies the Hamiltonian to a trial coefficient vector:

$$
\mathbf{y}=\mathbf{H}_{\mathbf{k}}\mathbf{c}
$$

without explicitly storing all $N_{\text{PW}}^2$ entries. The usual pattern is:

1. Multiply each coefficient by its diagonal kinetic energy.
2. Transform the wavefunction from reciprocal space to the real-space FFT grid.
3. Multiply by $V_{\text{eff}}(\mathbf{r})$ on that grid.
4. Transform the result back to reciprocal space.
5. Add the nonlocal PAW projector contribution.

This is why a plane-wave calculation can handle a large basis more efficiently than a naive dense diagonalization estimate would suggest.

**The effective potential has three contributions:**

| Contribution | Formula | Physical origin |
|---|---|---|
| $V_{\text{ext}}(\mathbf{G})$ | Pseudopotential (PAW) | Attraction between valence electrons and ion cores |
| $V_{\text{Hartree}}(\mathbf{G})$ | $\frac{4\pi e^2}{|\mathbf{G}|^2} \rho(\mathbf{G})$ for $\mathbf{G} \neq 0$ | Classical electron–electron Coulomb repulsion |
| $V_{\text{xc}}(\mathbf{G})$ | FFT of $v_{\text{xc}}[\rho](\mathbf{r})$ | Quantum exchange–correlation (LDA, GGA, etc.) |

The Hartree term is computed directly in reciprocal space using the analytical Fourier transform of $1/r$. The exchange–correlation potential is a local function of $\rho(\mathbf{r})$ in real space (for LDA/GGA), so it is computed by: $\rho(\mathbf{G}) \xrightarrow{\text{IFFT}} \rho(\mathbf{r}) \to v_{\text{xc}}(\mathbf{r}) \xrightarrow{\text{FFT}} v_{\text{xc}}(\mathbf{G})$.

### 3.3 The self-consistent field (SCF) cycle

The Hamiltonian depends on $V_{\text{eff}}$, which depends on the electron density $\rho(\mathbf{r})$, which is built from the occupied eigenstates:

$$
\rho(\mathbf{r}) = \sum_{n}^{\text{occ}} \sum_{\mathbf{k}} w_{\mathbf{k}} \, |\psi_{n\mathbf{k}}(\mathbf{r})|^2 = \frac{1}{\Omega} \sum_{n}^{\text{occ}} \sum_{\mathbf{k}} w_{\mathbf{k}} \left| \sum_{\mathbf{G}} c_{n\mathbf{k}}(\mathbf{G}) \, e^{i(\mathbf{k}+\mathbf{G})\cdot\mathbf{r}} \right|^2.
$$

This circular dependency — $H$ determines $\psi$, $\psi$ determines $\rho$, $\rho$ determines $H$ — is resolved by the **self-consistent field (SCF) iteration**:

```
1. Guess initial density ρ⁽⁰⁾(r)  (typically superposition of atomic densities)

2. LOOP (iteration i = 0, 1, 2, ...):

   a. Construct V_eff⁽ⁱ⁾(r) from ρ⁽ⁱ⁾(r):
      - V_ext: from pseudopotential tables (fixed)
      - V_Hartree: solve Poisson equation ∇²V_H = -4πe²ρ in reciprocal space
      - V_xc: evaluate xc functional v_xc[ρ⁽ⁱ⁾(r)]

   b. FFT: V_eff⁽ⁱ⁾(r) → V_eff⁽ⁱ⁾(G)

   c. For each k-point, build H_k(G, G')

   d. Diagonalize H_k → eigenvalues ε_nk, eigenvectors c_nk(G)

   e. Construct new density ρ_new(r) from occupied eigenstates

   f. Compute total energy:
      E = Σ_nk f_nk ε_nk - E_Hartree[ρ] + E_xc[ρ] - ∫ v_xc(ρ) ρ(r) dr + E_ion-ion
      (The double-counting corrections ensure each energy term is counted once.)

   g. Mix: ρ⁽ⁱ⁺¹⁾ = mix(ρ⁽ⁱ⁾, ρ_new)  (e.g., Pulay / Broyden mixing)

   h. Check convergence: |E⁽ⁱ⁺¹⁾ - E⁽ⁱ⁾| < EDIFF  →  if yes, STOP

3. Output: converged ρ(r), ε_nk, c_nk(G), total energy E
```

**Why charge mixing?** Direct substitution $\rho^{(i+1)} = \rho_{\text{new}}$ typically oscillates or diverges because the Hamiltonian is sensitive to $\rho$. **Pulay mixing** (DIIS: Direct Inversion in the Iterative Subspace) constructs the next input density as an optimal linear combination of previous input/output densities, minimizing the residual. This dramatically accelerates convergence, typically to 10–20 SCF cycles for metals and 5–10 for insulators.

### 3.3.1 The SCF loop in plain language

One SCF iteration can be read as the following chain:

$$
\rho^{(i)}(\mathbf{r})
\longrightarrow V_{\text{eff}}^{(i)}(\mathbf{r})
\longrightarrow \mathbf{H}_{\mathbf{k}}^{(i)}
\longrightarrow \{\psi_{n\mathbf{k}}^{(i)},\varepsilon_{n\mathbf{k}}^{(i)}\}
\longrightarrow \rho_{\text{new}}(\mathbf{r}).
$$

The input density produces a trial Hamiltonian. Solving that Hamiltonian produces orbitals. Occupied orbitals are squared and summed to produce a new density. Self-consistency means that the density used to build the Hamiltonian agrees with the density obtained from its eigenstates.

The calculation can stop when the energy change is small, but energy convergence alone should be interpreted together with the density and force criteria relevant to the calculation. A converged electronic density is also not the same as a relaxed ionic structure: an ionic relaxation adds an outer loop in which the atomic positions are updated.

**The total energy expression** deserves comment. The sum of eigenvalues $\sum_{nk} f_{nk} \varepsilon_{nk}$ (where $f_{nk}$ are occupation numbers) is NOT the total energy. It double-counts the Hartree and xc interactions. The correct total energy is

$$
E_{\text{tot}} = \sum_{nk} f_{nk} \varepsilon_{nk} - \frac{1}{2} \int \frac{e^2 \rho(\mathbf{r})\rho(\mathbf{r}')}{|\mathbf{r}-\mathbf{r}'|} d\mathbf{r}\,d\mathbf{r}' + E_{\text{xc}}[\rho] - \int v_{\text{xc}}(\mathbf{r}) \rho(\mathbf{r}) \, d\mathbf{r} + E_{\text{ion-ion}},
$$

where the second term removes the double-counted Hartree energy, the third and fourth correct the double-counted xc energy, and the last term is the nuclear repulsion energy.

---

## 4. Periodicity at Two Levels — Summary Table

| Level | Real space | Reciprocal space |
|---|---|---|
| **Lattice** | Bravais vectors $\mathbf{R}$; translational symmetry | Reciprocal vectors $\mathbf{G}$; discrete grid |
| **Potential** | $V(\mathbf{r} + \mathbf{R}) = V(\mathbf{r})$ | $V(\mathbf{G})$ non-zero only at reciprocal lattice vectors |
| **Wavefunction** | Bloch form: $e^{i\mathbf{k}\cdot\mathbf{r}} u(\mathbf{r})$ | Expanded as $\sum_{\mathbf{G}} c(\mathbf{G}) e^{i(\mathbf{k}+\mathbf{G})\cdot\mathbf{r}}$ |
| **k-points** | — | Sampled in the first BZ; symmetry-reduced to irreducible wedge |
| **Basis size** | — | Controlled by $E_{\text{cut}}$ (ENCUT) |

The two key reductions are:

1. **Discretization of reciprocal space** — The lattice periodicity forces $\mathbf{G}$ to be discrete. Without periodicity, we would need a continuous integral over all wavevectors (as in free-space quantum chemistry with Gaussian basis sets).

2. **Restriction of $\mathbf{k}$ to the first BZ** — Bloch's theorem ensures that all distinct electronic states are captured by $\mathbf{k}$ in the first BZ. Without this, we would need to solve for all $\mathbf{k}$ in infinite reciprocal space.

Together, these two reductions transform an intractable continuum problem into a finite matrix diagonalization at each $\mathbf{k}$-point.

### 4.1 A complete calculation map

The following map connects the mathematics to the files and outputs encountered in a VASP directory:

| Mathematical object | VASP input or output | What it controls |
|---|---|---|
| $\mathbf{a}_i$ and atomic positions | `POSCAR` | Real-space periodic cell and nuclear arrangement |
| $V_{\text{eff}}(\mathbf{r})$ | `POTCAR`, functional settings, electron density | Kohn-Sham potential |
| $\mathbf{k}$ points and weights | `KPOINTS` | Brillouin-zone integration |
| $E_{\text{cut}}$ | `ENCUT` and `POTCAR` recommendations | Plane-wave basis resolution |
| FFT mesh | `NGX`, `NGY`, `NGZ`, `NGXF`, `NGYF`, `NGZF`, `PREC` | Real-space grid resolution |
| $\varepsilon_{n\mathbf{k}}$ | `EIGENVAL`, `vasprun.xml`, `OUTCAR` | Band energies and occupations |
| $\rho(\mathbf{r})$ | `CHGCAR`, `AECCAR*` | Valence or reconstructed all-electron charge density |
| $\psi_{n\mathbf{k}}$ coefficients | `WAVECAR` | Wavefunctions for restart and analysis |
| SCF stopping criterion | `EDIFF` | Electronic self-consistency |
| Ionic stopping criterion | `EDIFFG` | Geometry optimization convergence |

This table also explains why a calculation can have a small total-energy error but a poorly resolved charge density: the energy is controlled by the electronic basis and SCF convergence, while a charge analysis additionally depends on the FFT grid, PAW reconstruction, and analysis settings.

---

## 5. VASP Implementation Details

### 5.1 Key parameters and their theoretical meaning

| VASP keyword | Theoretical role | Effect |
|---|---|---|
| `ENCUT` | Plane-wave kinetic energy cutoff $E_{\text{cut}}$ | Controls basis set size: $N_{\text{PW}} \propto E_{\text{cut}}^{3/2}$ |
| `KPOINTS` | $\mathbf{k}$-point mesh in the first BZ | Controls sampling density of the Brillouin zone |
| `PREC` | FFT grid density and default `ENCUT` | `Normal` vs `Accurate`: affects aliasing errors in the potential |
| `NGX, NGY, NGZ` | FFT mesh dimensions | Determines real-space grid for $V(\mathbf{r}) \leftrightarrow V(\mathbf{G})$ transforms |
| `EDIFF` | SCF convergence threshold on total energy | When $\|E^{(n)} - E^{(n-1)}\| < \text{EDIFF}$, SCF loop terminates |
| `PRECFOCK` | FFT grid for exact exchange (HF exchange) | Relevant for hybrid functionals (HSE, PBE0) |

### 5.1.1 How to choose the main numerical settings

For a routine calculation, use the following order:

1. **Choose the physical model.** Set the cell, atoms, species, exchange-correlation functional, and PAW datasets in `POSCAR` and `POTCAR`.
2. **Converge `ENCUT`.** Increase the cutoff and compare the quantity that matters: energy differences, forces, stress, adsorption energies, or charge transfer.
3. **Converge `KPOINTS`.** Increase the mesh until Brillouin-zone sampling changes the target quantity by an acceptable amount. Large surface cells often need fewer in-plane points; a slab still needs the vacuum direction treated consistently with the periodic cell.
4. **Choose `PREC` and FFT settings.** Use a sufficiently fine grid for forces, stress, charge density, and Bader analysis. If an explicit fine grid is set, verify the actual grid printed in `OUTCAR`.
5. **Set `EDIFF` and `EDIFFG` separately.** `EDIFF` controls the inner electronic loop. `EDIFFG` controls the outer ionic relaxation and does not replace `EDIFF`.

The reliable workflow is a convergence study on the final observable, not a decision based on one keyword in isolation.

### 5.2 The FFT grid: detailed derivation

The FFT grid is the bridge between real space and reciprocal space. The potential $V_{\text{eff}}(\mathbf{r})$ is evaluated on a real-space grid of dimensions $\text{NGX} \times \text{NGY} \times \text{NGZ}$, and the FFT transforms it to $V_{\text{eff}}(\mathbf{G})$.

**The Nyquist criterion.** A grid with spacing $\Delta x = |\mathbf{a}_1| / \text{NGX}$ can faithfully represent plane waves with wavevectors up to $k_{\text{Nyquist}} = \pi / \Delta x$. Beyond this, higher-frequency signals are **aliased** — they appear as lower-frequency signals on the grid, corrupting the result.

The maximum plane-wave wavevector in the basis is $G_{\text{max}} = \sqrt{2mE_{\text{cut}}}/\hbar$. However, when we compute products of wavefunctions (e.g., the charge density $\rho \sim |\psi|^2$), the product of two plane waves with wavevectors $\mathbf{G}_1$ and $\mathbf{G}_2$ generates a component at $\mathbf{G}_1 + \mathbf{G}_2$, which can be up to $2G_{\text{max}}$. To avoid aliasing in such products, the grid must resolve wavevectors up to $2G_{\text{max}}$:

$$
\frac{\pi}{\Delta x} \geq 2G_{\text{max}} \quad \Rightarrow \quad \text{NGX} \geq \frac{2 G_{\text{max}} |\mathbf{a}_1|}{\pi} = \frac{2|\mathbf{a}_1|}{\pi} \frac{\sqrt{2mE_{\text{cut}}}}{\hbar}.
$$

Similar expressions hold for NGY and NGZ along $\mathbf{a}_2$ and $\mathbf{a}_3$.

**The aliasing problem in practice.** The exchange–correlation potential $v_{\text{xc}}[\rho](\mathbf{r})$ is a non-linear function of $\rho(\mathbf{r})$. When evaluated on the real-space grid, products like $\rho^2(\mathbf{r})$, $\rho^3(\mathbf{r})$, or $|\nabla\rho(\mathbf{r})|^2$ (in GGA) generate Fourier components beyond $G_{\text{max}}$ that alias back into the resolved range. This is called **wrap-around error** or **aliasing error**.

**How `PREC` controls this:**

- `PREC = Normal`: The FFT grid is set to the minimum required by the default `ENCUT` for the pseudopotential. Aliasing errors are small but non-negligible.
- `PREC = Accurate`: The grid is increased by ~30% (the "prescale" factor), pushing the Nyquist frequency well above $2G_{\text{max}}$. This reduces aliasing errors to $\sim 10^{-4}$ eV/atom, which is essential for accurate forces, stress tensors, and Bader charges.

The exact FFT dimensions are implementation choices made by VASP and can depend on the cell, cutoff, and parallel settings. Therefore, treat the formulas above as a resolution argument and inspect the grid reported in `OUTCAR` when documenting a calculation.

### 5.3 Why LREAL matters for Bader analysis

By default, VASP evaluates the PAW augmentation charges in reciprocal space. Setting `LREAL = Auto` projects these onto a real-space grid, which is faster for large cells (the cost of the FFT-based Hartree solver scales better than the reciprocal-space approach for $N > 100$ atoms) but introduces interpolation errors from the real-space projection.

For Bader charge analysis, the partitioning of space into atomic basins depends on the topology of $\nabla \rho \cdot \hat{\mathbf{n}} = 0$ (zero-flux surfaces). Small errors in $\rho(\mathbf{r})$ can shift these surfaces, changing the integrated charges by $\sim 0.005$–$0.01\;e$. Setting `LREAL = .FALSE.` ensures that the all-electron charge density is constructed entirely in reciprocal space and then transformed to real space on a fine FFT grid, avoiding real-space interpolation of the augmentation charges.

### 5.3.1 A practical setting checklist for charge analysis

Before interpreting a Bader charge or charge-difference map, check:

- the `ENCUT` is converged for the charge-related quantity;
- the FFT grid is fine enough and is the same for the densities being compared;
- `CHGCAR`, `AECCAR0`, and `AECCAR2` use compatible grid dimensions;
- the PAW reconstruction and `LREAL` choice are consistent across systems;
- the total integrated electron count agrees with the expected valence count;
- the same cell, atomic positions, and reference-density convention are used when forming a difference density.

These checks matter because a smooth-looking charge-density plot can still be numerically inconsistent if the underlying grids or PAW components differ.

---

## 6. A One-Dimensional Example with Explicit Matrix

Consider a 1D crystal with lattice constant $a$. The reciprocal lattice vectors are

$$
G_m = \frac{2\pi m}{a}, \qquad m \in \mathbb{Z}.
$$

### 6.1 Setting up the matrix

The Bloch wavefunction at wavevector $k \in [-\pi/a, \pi/a]$ is truncated to $2M+1$ plane waves:

$$
\psi_k(x) = \frac{1}{\sqrt{L}} \sum_{m=-M}^{M} c_k(m) \, e^{i(k + 2\pi m/a) x},
$$

where $M$ is determined by the cutoff:

$$
\frac{\hbar^2}{2m_e} \left| k + \frac{2\pi m}{a} \right|^2 \leq E_{\text{cut}} \quad \Rightarrow \quad |m| \leq M \approx \frac{a}{2\pi} \sqrt{\frac{2m_e E_{\text{cut}}}{\hbar^2}}.
$$

The Hamiltonian matrix in the basis $\{|k + G_m\rangle\}$ is a $(2M+1) \times (2M+1)$ matrix:

$$
H_k(m, m') = \frac{\hbar^2}{2m_e}\left(k + \frac{2\pi m}{a}\right)^2 \delta_{mm'} + V(G_{m-m'}).
$$

For $M = 2$ (5 plane waves), the explicit matrix is:

$$
H_k = \begin{pmatrix}
T_{-2} & V_1 & V_2 & V_3 & V_4 \\
V_{-1} & T_{-1} & V_1 & V_2 & V_3 \\
V_{-2} & V_{-1} & T_0 & V_1 & V_2 \\
V_{-3} & V_{-2} & V_{-1} & T_1 & V_1 \\
V_{-4} & V_{-3} & V_{-2} & V_{-1} & T_2
\end{pmatrix}
$$

where $T_m = \frac{\hbar^2}{2m_e}(k + 2\pi m/a)^2$ and $V_n = V(G_n)$. The diagonal elements are the kinetic energies, increasing quadratically away from the center. The off-diagonal elements are the Fourier components of the potential, coupling plane waves that differ by a reciprocal lattice vector.

**Note the Toeplitz structure:** $H_k(m, m')$ depends on $m - m'$ through $V_{m-m'}$. This means all diagonals of the potential part are constant — a structure that enables $O(N \log N)$ matrix–vector products via FFT instead of $O(N^2)$ direct multiplication.

### 6.2 Band gap at the zone boundary

At $k = \pi/a$ (the zone boundary), the plane waves $k + G_0 = \pi/a$ and $k + G_{-1} = \pi/a - 2\pi/a = -\pi/a$ have the **same kinetic energy** $T_0 = T_{-1} = \frac{\hbar^2 \pi^2}{2m_e a^2}$. They are **degenerate** in the free-electron model.

When the potential is turned on, the off-diagonal element $V_1 = V(2\pi/a)$ couples these two degenerate states. The $2 \times 2$ secular equation is

$$
\begin{vmatrix} T_0 - \varepsilon & V_1 \\ V_1^* & T_0 - \varepsilon \end{vmatrix} = 0 \quad \Rightarrow \quad \varepsilon = T_0 \pm |V_1|.
$$

The degeneracy is broken: a **band gap** of $2|V_1|$ opens at the zone boundary. This is the origin of the distinction between conductors, semiconductors, and insulators in band theory. The gap magnitude is set by the strength of the potential's Fourier component at the relevant reciprocal lattice vector.

### 6.3 Periodicity check

$$
\psi_k(x + a) = \frac{1}{\sqrt{L}} \sum_m c_k(m) \, e^{i(k + 2\pi m/a)(x+a)}.
$$

Expanding the exponent:

$$
(k + 2\pi m/a)(x + a) = (k + 2\pi m/a)x + ka + 2\pi m.
$$

Since $e^{i2\pi m} = 1$ for all integer $m$:

$$
\psi_k(x + a) = e^{ika} \cdot \frac{1}{\sqrt{L}} \sum_m c_k(m) \, e^{i(k + 2\pi m/a)x} = e^{ika} \, \psi_k(x).
$$

This is exactly Bloch's theorem: $\psi_k(x+a) = e^{ika}\psi_k(x)$. The periodicity is **automatically satisfied** by the plane-wave construction — no additional constraint is needed. The phase advance $ka$ per unit cell is the crystal momentum times the lattice constant.

---

## 7. Summary

| Question | Answer |
|---|---|
| How is the wavefunction expanded? | $\psi_{n\mathbf{k}}(\mathbf{r}) = \frac{1}{\sqrt{\Omega}} \sum_{\mathbf{G}} c_{n\mathbf{k}}(\mathbf{G}) \, e^{i(\mathbf{k}+\mathbf{G})\cdot\mathbf{r}}$ |
| Why does Bloch's theorem hold? | $[\hat{H}, \hat{T}_{\mathbf{R}}] = 0$ → simultaneous eigenstates → eigenvalues of $\hat{T}_{\mathbf{R}}$ are $e^{i\mathbf{k}\cdot\mathbf{R}}$ |
| Why is reciprocal space discrete? | Real-space periodicity → Fourier transform is a sum of $\delta$-functions at $\mathbf{G}$ (Poisson summation) |
| How does Bloch's theorem help computationally? | Restricts $\mathbf{k}$ to the first BZ; all distinct states captured by irreducible $\mathbf{k}$-points |
| What controls the basis set size? | `ENCUT` — the kinetic energy cutoff; $N_{\text{PW}} \propto \Omega \cdot E_{\text{cut}}^{3/2}$ |
| What controls k-point sampling? | `KPOINTS` file — mesh density and centering |
| Why is $V(\mathbf{G})$ only non-zero at reciprocal lattice vectors? | Because $V(\mathbf{r})$ is periodic; its Fourier transform has support only on the reciprocal lattice |
| What is the structure of $H_{\mathbf{k}}$? | Diagonal kinetic energy + Toeplitz-structured potential coupling $\mathbf{G}$ and $\mathbf{G}'$ through $V(\mathbf{G}-\mathbf{G}')$ |
| How is the SCF loop closed? | $\rho \to V_{\text{eff}} \to H \to \{\psi\} \to \rho$, with Pulay mixing, until $\|\Delta E\| < \text{EDIFF}$ |
| Why use pseudopotentials? | Remove core-electron oscillations → smoother valence wavefunctions → fewer plane waves needed |
| What causes band gaps? | Potential Fourier components $V(\mathbf{G})$ couple degenerate plane waves at zone boundaries, splitting them by $2|V(\mathbf{G})|$ |

---

## Relation

- **[fft_in_vasp.md](fft_in_vasp.md)** —— 本篇建立的倒空间图像，在那里变成实空间采样。
  `ENCUT` 决定 `G_max`，`G_max` 决定 FFT 网格，网格决定之后所有电荷量的分辨率。
- **[vasp_scf_paw.md](vasp_scf_paw.md)** —— 基组是 SCF 循环的输入；本篇讲基组有多大，
  那篇讲在这个基组下怎么收敛到自洽。
- **`surface_slab_model.md`** —— 平板模型要求真空层厚到波函数不重叠，这是基组选择的一部分。

## References

> 本篇正文没有给出外部文献。补的时候只写能查到的，**不要凭记忆写 DOI**。
