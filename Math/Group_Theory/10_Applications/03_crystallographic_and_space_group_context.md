---
title: crystallographic and space group context
status: draft
prerequisites: group actions, normal subgroups, quotient groups, semidirect products, representations
source: see 12_References/source_register.md
---

# crystallographic and space group context

## Definition / Setup

A lattice in $\mathbb{R}^d$ is a discrete subgroup

$$
\Lambda=\mathbb{Z}a_1\oplus\cdots\oplus\mathbb{Z}a_d
$$

for linearly independent vectors $a_i$. A crystallographic space group $G$ is a discrete group of Euclidean isometries preserving a lattice and a periodic crystal structure.

> **Notation warning.** This library uses the mathematical convention $D_{2n}$ for the dihedral group of order $2n$, so the symmetry group of the square is $D_8$ here but $D_4$ in the chemical (Schoenflies) convention. Chemistry-facing point-group symbols elsewhere in this library ($C_{2v}$, $D_{3h}$, $T_d$) follow Schoenflies. Always state the order to avoid ambiguity: $D_4^{\text{chem}}\cong D_8^{\text{order}}$. Its translation subgroup $T\cong\mathbb{Z}^d$ is normal in $G$.

The quotient records the point operations after translations are identified:

$$
1\longrightarrow T\longrightarrow G\longrightarrow P\longrightarrow1,
$$

where $P=G/T$ is a finite point group acting on the lattice. This is a group extension; in a symmorphic case it is a semidirect product $G\cong T\rtimes P$. A nonsymmorphic group has glide reflections or screw rotations and need not split in this way.

In two dimensions the translation quotient first gives the 10 two-dimensional crystallographic point groups; combining these with the different lattice actions and the nonsymmorphic extensions yields the 17 wallpaper groups. The quotient alone does not produce all 17. In three dimensions there are 230 crystallographic space-group types. The classification is a classification up to appropriate affine equivalence, not a claim that every crystal has all those symmetries.

## Main results

The crystallographic restriction theorem says that a rotation preserving a lattice in Euclidean dimensions $2$ or $3$ can have order only $1,2,3,4,$ or $6$. In two dimensions, if a rotation has order $n$, its matrix has integer trace in a lattice basis and trace $2\cos(2\pi/n)$; the algebraic-integer condition forces the listed values. Fivefold rotational symmetry is therefore incompatible with a single periodic lattice, although it can occur in quasicrystals without ordinary translation periodicity.

The factor group $P=G/T$ acts on a unit cell's symmetry data. A coset $gT$ represents all operations with the same linear point part but possibly different fractional translations. The quotient is well-defined because $T\lhd G$; confusing a set of representatives with a subgroup loses the extension information.

Translations have one-dimensional complex representations indexed by wavevectors $k$ modulo the reciprocal lattice:

$$
\rho_k(t)=e^{i k\cdot t}\qquad(t\in T).
$$

The point group acts on these translation characters, and the stabilizer of $k$ is the little group $G_k$. It is useful to separate the full little group $G_k$ from the little co-group $P_k=G_k/T$; for a nonsymmorphic space group, the relevant objects are **projective (factor-system) representations** of $P_k$, not ordinary linear representations. At a fixed $k$, these representations describe symmetry types of Bloch states. This is the representation-theoretic reason that crystal momentum is defined modulo reciprocal-lattice vectors.

For a periodic function, the translation action on Fourier modes is diagonal. The finite quotient and its characters then organize degeneracies and selection rules at high-symmetry wavevectors. The details of Brillouin zones and reciprocal lattices belong to crystallography and solid-state physics; here the group extension and representation roles are the main boundary.

## Examples

1. The square lattice has translation group $\mathbb{Z}^2$ and a point group containing rotations of order $4$ and reflections. The wallpaper group with only these operations in a split form is modeled by $\mathbb{Z}^2\rtimes D_8$ subject to the chosen lattice action.

2. A triangular lattice admits point rotations of orders $3$ and $6$, but not $5$. A $60$-degree rotation acts by an integer matrix in a suitable lattice basis, while a $72$-degree rotation cannot preserve any rank-two lattice.

3. A glide reflection is a reflection followed by a translation parallel to the mirror line. Its square is a nontrivial translation, so the corresponding space group extension cannot be treated as if the glide itself had order $2$ in the quotient-free group. In $G/T$, its coset has order $2$.

4. For $T=\mathbb{Z}^3$ and $k$ a reciprocal-lattice class fixed by a point-group subgroup $P_k$, the little group representation is obtained by restricting the full crystal-state representation to $P_k$. Character decomposition of $P_k$ labels symmetry-adapted combinations at that $k$.

## Common pitfalls

- The translation subgroup is infinite, while the point group quotient is finite. Do not use finite-group counting formulas directly on the full space group.
- A space group is generally an extension, not automatically a direct or semidirect product. Screw and glide components carry fractional translations.
- The 230 count refers to three-dimensional space-group types under crystallographic equivalence; it is not the number of elements of a space group.
- The crystallographic restriction theorem assumes an ordinary periodic lattice. It does not rule out nonperiodic quasicrystalline order.
- A point-group operation and a space-group operation with the same linear part can differ by a translation and act differently on Bloch phases.

## Connections

The exact sequence is the extension and quotient language from earlier chapters, and a split case uses the semidirect product construction. Characters of the normal translation subgroup are one-dimensional representations; restricting to their stabilizers is an application of restriction and induced-representation ideas. Molecular point groups are finite, whereas space groups add an infinite normal translation subgroup.

## Checkpoint

1. Write the exact sequence for a two-dimensional space group and explain why $T$ is normal.
2. Use the trace of a lattice rotation to see why a $5$-fold planar rotation is excluded.
3. Explain why a glide reflection can have square equal to a translation.
4. Define the little group of a wavevector and state which representation it acts on.
