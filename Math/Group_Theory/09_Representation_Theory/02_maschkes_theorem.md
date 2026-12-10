---
title: maschkes theorem
status: draft
prerequisites: group representations and modules, finite groups, linear algebra, averaging
source: see 12_References/source_register.md
---

# maschkes theorem

## Definition / Setup

Let $G$ be finite, let $F$ be a field, and let $V$ be a finite-dimensional $F[G]$-module. A submodule $W\leq V$ is a direct summand if there is a $G$-invariant subspace $U$ with $V=W\oplus U$. The module is **semisimple** (or completely reducible) if every submodule has an invariant complement, equivalently if it is a direct sum of irreducible submodules.

The key numerical condition is that the group order $|G|$ is nonzero in $F$, or equivalently

$$
\operatorname{char}F\nmid |G|.
$$

When $F$ has characteristic zero, this condition always holds. When $F$ has positive characteristic $p$, it fails exactly when $p$ divides $|G|$.

## Main results

**Maschke's theorem.** If $G$ is finite and $\operatorname{char}F\nmid |G|$, every finite-dimensional representation of $G$ over $F$ is completely reducible. Equivalently, every invariant subspace has a $G$-invariant complement, and every short exact sequence of finite-dimensional $F[G]$-modules splits.

To prove the complement statement, begin with any linear projection $P:V\to W$ satisfying $P|_W=\operatorname{id}_W$. Average it over the group:

$$
P_G=\frac{1}{|G|}\sum_{g\in G}\rho(g)P\rho(g)^{-1}.
$$

The scalar $1/|G|$ exists precisely under the characteristic condition. The map $P_G$ is still a projection onto $W$, and for every $h\in G$,

$$
\rho(h)P_G\rho(h)^{-1}=P_G.
$$

Thus $\ker P_G$ is invariant and $V=W\oplus\ker P_G$.

Iterating on the dimension yields a decomposition into irreducibles. The decomposition is not usually unique as a list of subspaces, but over suitable fields its multiplicities are intrinsic. The theorem also applies to any representation on a finite-dimensional vector space, even if $F$ is not algebraically closed.

The averaging argument gives a useful projection onto the invariant subspace:

$$
\mathcal{R}(v)=\frac{1}{|G|}\sum_{g\in G}\rho(g)v,
$$

with image $V^G$ and kernel a complementary invariant subspace. This is the Reynolds operator. It is a projection because averaging twice gives the same average.

If $\operatorname{char}F$ divides $|G|$, the conclusion can fail. The group algebra $F[G]$ is then called modular, and non-split extensions and indecomposable modules can occur.

## Examples

1. Let $S_3$ act on $\mathbb{C}^3$ by permuting coordinates. Since $\operatorname{char}\mathbb{C}=0$, the invariant line $W=\mathbb{C}(1,1,1)$ has the invariant complement $U=\{x_1+x_2+x_3=0\}$. The projection is

$$
P_W(x_1,x_2,x_3)=\frac{x_1+x_2+x_3}{3}(1,1,1).
$$

2. Let $C_2=\langle r\rangle$ act on $F^2$ by swapping the basis vectors. If $\operatorname{char}F\neq2$, the vectors $(1,1)$ and $(1,-1)$ give trivial and sign summands. If $\operatorname{char}F=2$, these vectors coincide and the matrix is not diagonalizable; the line $F(1,1)$ has no invariant complement. Here $2\mid|C_2|$.

3. For a finite group acting on a finite set $X$, averaging a function $f:X\to F$ over the group produces a $G$-invariant function. If the action is transitive, the invariant functions are exactly the constant functions, so the Reynolds operator has one-dimensional image.

4. Over $\mathbb{Q}$, every finite-group representation is completely reducible even when matrices do not have all eigenvalues in $\mathbb{Q}$. Extending scalars to $\mathbb{C}$ may split an irreducible rational representation further, so the field must be recorded.

## Common pitfalls

- The hypothesis is $\operatorname{char}F\nmid|G|$, not merely that $G$ is finite. In characteristic $p$ dividing $|G|$, division by $|G|$ is impossible.
- Maschke's theorem gives existence of complements, not a canonical choice of basis or a unique decomposition into subspaces.
- Averaging requires a finite group. For infinite groups one needs extra hypotheses, such as compactness with a Haar integral or a separately proved boundedness argument.
- Complete reducibility over $F$ does not imply that every irreducible is one-dimensional or that every matrix diagonalizes over $F$.

## Connections

Maschke's theorem is the representation-theoretic form of splitting short exact sequences, so it uses kernels, quotients, and direct products from earlier chapters. In characteristic zero it justifies decomposing permutation representations into symmetry-adapted subspaces. Its failure in modular characteristic is the reason finite-group representation theory in characteristic dividing $|G|$ has a different structure.

## Checkpoint

1. Locate exactly where $1/|G|$ is used in the averaging proof.
2. For the coordinate action of $S_3$, write the Reynolds projection onto the fixed line.
3. Diagonalize the swap matrix over a field of characteristic different from $2$, and explain what changes in characteristic $2$.
4. State a reason why the theorem does not automatically extend to an arbitrary infinite group.
