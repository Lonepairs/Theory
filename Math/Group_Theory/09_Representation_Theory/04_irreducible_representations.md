---
title: irreducible representations
status: draft
prerequisites: characters, maschkes theorem, finite groups, direct sums
source: see 12_References/source_register.md
---

# irreducible representations

## Definition / Setup

A representation $V$ of $G$ is irreducible if its only invariant subspaces are $0$ and $V$. The trivial one-dimensional representation sends every element to $1$. Two irreducibles are equivalent when they are isomorphic as $F[G]$-modules. Over $\mathbb{C}$ and for finite $G$, write $\operatorname{Irr}(G)$ for a set of representatives of equivalence classes of irreducibles.

Maschke's theorem gives a decomposition

$$
V\cong\bigoplus_{\lambda\in\operatorname{Irr}(G)}m_\lambda V_\lambda,
$$

with finite multiplicities $m_\lambda$. Over $\mathbb{C}$, the multiplicity is computed from characters:

$$
m_\lambda=\langle\chi_V,\chi_\lambda\rangle_G.
$$

The endomorphism algebra of an irreducible complex representation is scalar by Schur's lemma: if $T:V\to V$ intertwines the action, then $T=\alpha I$. More generally, an intertwiner between inequivalent irreducibles is zero.

## Main results

The number of inequivalent irreducible complex representations equals the number of conjugacy classes of $G$. Their dimensions $d_\lambda$ satisfy

$$
\sum_{\lambda\in\operatorname{Irr}(G)}d_\lambda^2=|G|.
$$

The regular representation contains $V_\lambda$ with multiplicity $d_\lambda$. Consequently, the irreducible dimensions give strong arithmetic restrictions. For an abelian finite group, every conjugacy class is a singleton, so the number of irreducibles is $|G|$; the sum-of-squares identity then forces every $d_\lambda=1$. Conversely, if all complex irreducibles are one-dimensional, $G$ is abelian because one-dimensional characters separate conjugacy classes.

For a subgroup $H\leq G$, the restriction $\operatorname{Res}^G_H V$ is obtained by forgetting the action of elements outside $H$. For an $H$-representation $W$, induction produces a $G$-representation $\operatorname{Ind}_H^G W$ on a vector space of dimension $[G:H]\dim W$; one concrete model is the tensor product $\mathbb{C}[G]\otimes_{\mathbb{C}[H]}W$. Restriction and induction are related by Frobenius reciprocity:

$$
\operatorname{Hom}_G(\operatorname{Ind}_H^G W,V)\cong\operatorname{Hom}_H(W,\operatorname{Res}^G_H V).
$$

This note uses induction only as a construction; detailed branching rules require additional hypotheses and notation.

## Examples

1. For $S_3$, the conjugacy classes are $\{1\}$, the three transpositions, and the two $3$-cycles. The degree equation and three classes permit degrees $1,1,2$, and the character table in the characters note confirms them. The standard representation is the sum-zero subspace of the three-dimensional permutation representation.

2. For $C_4=\langle r\rangle$, all four irreducibles are one-dimensional: $\rho_j(r)=i^j$ for $j=0,1,2,3$. Their direct sum is the regular representation, and each occurs once because each degree is one.

3. The dihedral group $D_{2n}=\langle r,s\mid r^n=s^2=1,\ srs=r^{-1}\rangle$ has one-dimensional representations determined by signs subject to the relation, and two-dimensional representations obtained from $r\mapsto\begin{pmatrix}\zeta&0\\0&\zeta^{-1}\end{pmatrix}$ and $s\mapsto\begin{pmatrix}0&1\\1&0\end{pmatrix}$ for suitable $n$th roots of unity $\zeta$. The exact list depends on whether $n$ is odd or even; the dimensions still satisfy the sum-of-squares formula.

4. For an abelian group $C_2\times C_3\cong C_6$, all six irreducibles are homomorphisms to $\mathbb{C}^{\times}$. This illustrates that an abelian group may have many inequivalent irreducibles even though none has dimension greater than one.

## Common pitfalls

- Irreducible means no invariant subspaces for the specified field. A representation irreducible over $\mathbb{R}$ may become reducible after extending scalars to $\mathbb{C}$.
- The list of irreducible dimensions is constrained by conjugacy classes and the sum of squares, but those two facts alone do not always identify the group or every character value.
- A decomposition into irreducibles is unique up to isomorphism and multiplicity, not as a literal collection of subspaces.
- Induction multiplies dimension by $[G:H]$; restriction does not generally preserve irreducibility.

## Connections

The decomposition of a finite-group representation is the module version of splitting extensions. Character inner products provide the computational test, while group actions supply permutation representations from which many irreducibles are extracted. In chemistry, irreducible labels distinguish symmetry-adapted orbitals and normal modes; in quantum mechanics they label invariant state sectors and degeneracies.

## Checkpoint

1. Use the number of conjugacy classes and the sum-of-squares identity to constrain possible irreducible dimensions of a group of order $8$.
2. Show that every irreducible representation of a finite abelian group over $\mathbb{C}$ is one-dimensional.
3. Construct the standard $S_3$ representation from the permutation representation and identify its character.
4. For $H=\{1,(12)\}\leq S_3$, compare the dimensions of a one-dimensional $H$-representation and its induced representation.
