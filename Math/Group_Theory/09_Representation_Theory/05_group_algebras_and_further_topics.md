---
title: group algebras and further topics
status: draft
prerequisites: group representations and modules, characters, irreducible representations, rings and tensor products
source: see 12_References/source_register.md
---

# group algebras and further topics

## Definition / Setup

For a group $G$ and field $F$, the group algebra $F[G]$ is the vector space with basis symbols $\{g:g\in G\}$ and multiplication determined by

$$
\left(\sum_{g}a_g g\right)\left(\sum_h b_h h\right)=\sum_{g,h}a_gb_h(gh),
$$

where each sum is finite. The identity is $1_G$, and the group elements are units. A representation of $G$ over $F$ is the same thing as a left $F[G]$-module. For finite $G$, $\dim_FF[G]=|G|$.

The center $Z(F[G])$ contains the class sums

$$
K_C=\sum_{g\in C}g
$$

for conjugacy classes $C$. These class sums form a basis of the center when $G$ is finite. Central elements act on an irreducible complex representation by scalars, by Schur's lemma.

## Main results

If $\operatorname{char}F\nmid|G|$, Maschke's theorem says that $F[G]$ is semisimple as a finite-dimensional algebra. Over an algebraically closed field of characteristic zero, the finite-group algebra has the Wedderburn decomposition

$$
\mathbb{C}[G]\cong\bigoplus_{\lambda\in\operatorname{Irr}(G)}M_{d_\lambda}(\mathbb{C}),
$$

where $d_\lambda=\dim V_\lambda$. The dimension identity for the two sides is the representation-theoretic sum-of-squares formula. Each matrix block acts on one irreducible type, and a general module is obtained by taking corresponding multiplicities.

For an abelian finite group, $\mathbb{C}[G]$ is commutative and splits as a direct sum of copies of $\mathbb{C}$, one for each character. For $C_n=\langle r\rangle$,

$$
\mathbb{C}[C_n]\cong\mathbb{C}[x]/(x^n-1),
$$

and over $\mathbb{C}$ the polynomial $x^n-1$ has $n$ distinct roots, yielding $n$ one-dimensional modules.

The element

$$
e_\lambda=\frac{d_\lambda}{|G|}\sum_{g\in G}\chi_\lambda(g^{-1})g
$$

is the central primitive idempotent attached to an irreducible complex character $\chi_\lambda$. The idempotents are pairwise orthogonal, sum to $1$, and project a representation onto its $\lambda$-isotypic component. Thus character orthogonality is encoded directly inside the algebra.

When the characteristic divides $|G|$, $F[G]$ need not be semisimple. The augmentation map $\varepsilon:F[G]\to F$, $\varepsilon(\sum a_gg)=\sum a_g$, gives the augmentation ideal $I=\ker\varepsilon$. In modular examples, $I$ may be nonzero and nilpotent, and simple modules need not have invariant complements. This is the entry point to modular representation theory.

Further constructions include induced modules, tensor products, dual representations, and restriction to subgroups. For a dual representation $V^*$, define $(g\cdot f)(v)=f(g^{-1}\cdot v)$; the inverse is required for the group law to act correctly.

## Examples

1. For $S_3$, the degrees $1,1,2$ give

$$
\mathbb{C}[S_3]\cong\mathbb{C}\oplus\mathbb{C}\oplus M_2(\mathbb{C}),
$$

with total dimension $1+1+4=6$. The three central primitive idempotents correspond to the three rows of its character table.

2. For $C_2=\{1,r\}$ over a field of characteristic different from $2$, the elements

$$
e_+=\frac{1+r}{2},\qquad e_- =\frac{1-r}{2}
$$

are orthogonal idempotents with sum $1$. They project onto the trivial and sign submodules. In characteristic $2$, these formulas do not exist and $r-1$ is nilpotent because $(r-1)^2=0$.

3. The left regular action of $G$ on $F[G]$ has basis $e_g$ and character $|G|$ at $1$ and $0$ elsewhere. Its module decomposition records every irreducible with multiplicity equal to its dimension.

4. For a normal subgroup $N\lhd G$, the quotient map $G\to G/N$ extends linearly to an algebra homomorphism $F[G]\to F[G/N]$. Modules on which $N$ acts trivially are exactly modules obtained by pulling back $F[G/N]$-modules along this map.

## Common pitfalls

- The symbol $g$ in $F[G]$ is a basis element and also a unit; it is not a scalar unless the action or a quotient identifies it with one.
- Semisimplicity of $F[G]$ requires the finite-group and characteristic hypotheses. The Wedderburn display over $\mathbb{C}$ is not a statement for arbitrary fields.
- Central idempotents project onto isotypic components, which may contain several copies of one irreducible; they do not usually project onto a chosen individual copy.
- In the dual action, using $g\cdot f=f\circ g$ instead of $f\circ g^{-1}$ reverses the multiplication order.

## Connections

The group algebra packages every representation into one module category, so kernels, quotients, direct sums, and tensor products become algebraic operations. The Wedderburn blocks explain the character sum-of-squares identity and why $S_3$ has a two-dimensional irreducible. Quotient groups from normal subgroups appear as quotient algebras, linking the representation theory back to the earlier isomorphism theorems.

## Checkpoint

1. Verify directly that $e_+$ and $e_-$ for $C_2$ are idempotent and orthogonal when $2$ is invertible.
2. Check the dimensions in the Wedderburn decomposition of $\mathbb{C}[S_3]$.
3. Explain why a module with trivial $N$-action factors through $G/N$.
4. Compute the dual action of a generator of $C_3$ on a chosen dual basis.
