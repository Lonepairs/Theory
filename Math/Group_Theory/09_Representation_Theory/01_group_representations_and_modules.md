---
title: group representations and modules
status: draft
prerequisites: group actions, homomorphisms, vector spaces, linear maps
source: see 12_References/source_register.md
---

# group representations and modules

## Definition / Setup

Let $G$ be a group and $V$ a vector space over a field $F$. A (linear) representation of $G$ on $V$ is a homomorphism

$$
\rho:G\to\operatorname{GL}(V),\qquad \rho(gh)=\rho(g)\rho(h),\quad \rho(1_G)=I_V.
$$

Equivalently, it is an action of $G$ on $V$ by invertible linear maps, written $g\cdot v=\rho(g)v$. If $V$ is finite-dimensional of dimension $n$, a choice of basis identifies $\rho(g)$ with an invertible matrix in $\operatorname{GL}_n(F)$. The same abstract representation can have different matrices after a change of basis.

The representation is **faithful** when $\ker\rho=\{1_G\}$. In general, the action factors through the quotient $G/\ker\rho$. A subspace $W\leq V$ is **$G$-invariant** if $\rho(g)W\subseteq W$ for every $g\in G$; because every $\rho(g)$ is invertible, equality holds. The zero subspace and $V$ are always invariant. A representation with no other invariant subspaces is irreducible.

For representations $\rho:G\to\operatorname{GL}(V)$ and $\sigma:G\to\operatorname{GL}(U)$, a linear map $T:V\to U$ is an intertwiner if

$$
T\rho(g)=\sigma(g)T\qquad(g\in G).
$$

An invertible intertwiner is an equivalence (or isomorphism) of representations. Thus equivalent matrix representations differ by one simultaneous change of basis, $\sigma(g)=T\rho(g)T^{-1}$.

## Main results

The fixed-point space of a subgroup $H\leq G$ is

$$
V^H=\{v\in V: \rho(h)v=v\text{ for every }h\in H\}.
$$

It is a subspace. For a $G$-invariant subspace $W$, the restricted maps $\rho(g)|_W$ form a representation on $W$, and the quotient maps induce a representation on $V/W$ by $g(v+W)=\rho(g)v+W$.

The direct sum of representations is defined componentwise:

$$
(\rho\oplus\sigma)(g)(v,u)=(\rho(g)v,\sigma(g)u).
$$

The tensor product is another representation, $(\rho\otimes\sigma)(g)(v\otimes u)=\rho(g)v\otimes\sigma(g)u$. A representation is reducible exactly when it has a nonzero proper invariant subspace; then it can be studied through the corresponding subrepresentation and quotient, even when those two pieces do not form a direct sum.

There is an equivalent module language. The group algebra $F[G]$ consists of finite sums $\sum_{g\in G}a_g g$ with multiplication extended linearly from the group law. A representation $\rho$ defines an $F[G]$-module structure by

$$
\left(\sum_{g\in G}a_g g\right)\cdot v=\sum_{g\in G}a_g\rho(g)v.
$$

Conversely, an $F[G]$-module restricts to a representation by letting $g$ act as multiplication by the basis element $g\in F[G]$. Submodules are exactly invariant subspaces, and module homomorphisms are exactly intertwiners. Therefore representation equivalence is module isomorphism.

If $G$ acts on a finite set $X$, the permutation representation on $F^X$ has basis vectors $e_x$ and $g\cdot e_x=e_{g\cdot x}$. Its matrix has one $1$ in each row and column. The orbit decomposition of $X$ gives a direct sum decomposition of $F^X$ into subspaces spanned by individual orbits.

## Examples

1. The sign representation of $S_n$ is the one-dimensional representation $\operatorname{sgn}:S_n\to F^\times$, with $\operatorname{sgn}(\pi)=1$ for even $\pi$ and $-1$ for odd $\pi$ (assuming $\operatorname{char}F\neq2$). Its kernel is $A_n$.

2. Let $S_3$ act on $V=F^3$ by permuting coordinates. The line $F(1,1,1)$ is invariant. If $\operatorname{char}F$ does not divide $3$, the plane $\{(x_1,x_2,x_3):x_1+x_2+x_3=0\}$ is also invariant and gives the standard two-dimensional representation. The two subspaces intersect trivially and span $V$ when $3$ is invertible in $F$.

3. For $C_n=\langle r\rangle$ over $\mathbb{C}$, choose an $n$th root of unity $\zeta$. The rule $\rho(r)=\zeta$ gives a one-dimensional representation. Every one-dimensional complex representation of $C_n$ is obtained this way because $\rho(r)^n=1$.

4. The conjugation action of $G$ on the vector space $F[G]$ has $g\cdot e_x=e_{gxg^{-1}}$. Its invariant subspace of class functions is related to the center of the group algebra, while the orbit partition is the partition into conjugacy classes.

## Common pitfalls

- A representation is a homomorphism into an invertible linear group; arbitrary matrices that do not satisfy the group relations do not define one.
- An invariant subspace need not have an invariant complement. Existence of complements is a semisimplicity statement, not part of the definition.
- Equivalent representations may have different matrices. Compare them by an intertwining change of basis, not entry by entry.
- The permutation representation on $F^X$ and the action on the set $X$ are different objects, although the latter constructs the former.
- Quotient representations require $W$ to be invariant. A general linear quotient does not inherit a $G$-action.

## Connections

The kernel and image of a representation use the homomorphism and quotient theorems: $G/\ker\rho\cong\operatorname{im}\rho$. The orbit-stabilizer viewpoint describes permutation bases, while conjugacy classes control traces because equivalent matrices have the same trace. In later notes, Maschke's theorem supplies invariant complements for finite groups under a characteristic hypothesis, and characters compress matrix data to class functions.

## Checkpoint

1. Verify that a proposed assignment on generators of a presented group respects every relator before calling it a representation.
2. For the coordinate-permutation representation of $S_3$, find the fixed line and the sum-zero plane and check their dimensions.
3. Show directly that an intertwiner is an $F[G]$-module homomorphism.
4. Determine the kernel of the one-dimensional representation $C_6\to\mathbb{C}^{\times}$ sending a generator to $e^{2\pi i/3}$.
