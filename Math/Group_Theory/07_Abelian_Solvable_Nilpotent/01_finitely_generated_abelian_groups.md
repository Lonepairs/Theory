---
title: finitely generated abelian groups
status: draft
prerequisites: abelian groups, direct products, quotient groups, modules over $\mathbb{Z}$
source: see 12_References/source_register.md
---

# finitely generated abelian groups

## Definition / Setup

An abelian group $G$ is finitely generated if there are $g_1,\ldots,g_m$ such that every element of $G$ is an integer linear combination of these generators. Thus an abelian group can be viewed as a finitely generated module over $\mathbb{Z}$.

The torsion subgroup is

$$
T(G)=\{g\in G: ng=0\text{ for some }n\geq 1\},
$$

where additive notation is used. The free rank of $G$ is the number of copies of $\mathbb{Z}$ in its free part. For $n\geq 1$, write $\mathbb{Z}_n=\mathbb{Z}/n\mathbb{Z}$.

## Main results

**Structure theorem, invariant-factor form.** Every finitely generated abelian group has a decomposition

$$
G\cong \mathbb{Z}^r\oplus\mathbb{Z}_{d_1}\oplus\cdots\oplus\mathbb{Z}_{d_k},
$$

where $r\geq 0$, each $d_i>1$, and $d_1\mid d_2\mid\cdots\mid d_k$. The integers $r,d_1,\ldots,d_k$ are uniquely determined. The finite group $T(G)$ is exactly the finite direct-sum part, and $G/T(G)\cong\mathbb{Z}^r$.

**Elementary-divisor form.** The same group can be written as

$$
G\cong\mathbb{Z}^r\oplus\bigoplus_{p}\bigoplus_{j=1}^{m_p}\mathbb{Z}_{p^{e_{p,j}}},
$$

where $p$ runs over finitely many primes and each $e_{p,j}\geq 1$. The summands of prime-power order are the elementary divisors. This form is obtained by factoring each $d_i$ into prime powers and regrouping equal-prime components; the Chinese remainder theorem gives $\mathbb{Z}_{ab}\cong\mathbb{Z}_a\oplus\mathbb{Z}_b$ when $\gcd(a,b)=1$.

For a finite group, $|G|=d_1\cdots d_k$. The minimal number of generators is $r+k$ in invariant-factor form. These conclusions follow by applying the classification of finitely generated $\mathbb{Z}$-modules, equivalently Smith normal form to an integer relation matrix.

## Examples

1. The group $\mathbb{Z}_{12}\oplus\mathbb{Z}_{18}$ has elementary divisors

$$
\mathbb{Z}_{12}\oplus\mathbb{Z}_{18}\cong(\mathbb{Z}_4\oplus\mathbb{Z}_3)\oplus(\mathbb{Z}_2\oplus\mathbb{Z}_9)\cong\mathbb{Z}_2\oplus\mathbb{Z}_3\oplus\mathbb{Z}_4\oplus\mathbb{Z}_9.
$$

Pairing the coprime prime-power factors gives invariant factors $d_1=6$ and $d_2=36$:

$$
\mathbb{Z}_{12}\oplus\mathbb{Z}_{18}\cong\mathbb{Z}_6\oplus\mathbb{Z}_{36}.
$$

Both sides have order $216$ and two invariant-factor generators.

2. For $G=\mathbb{Z}^2\oplus\mathbb{Z}_{8}\oplus\mathbb{Z}_{15}$, the free rank is $2$, the torsion subgroup is $\mathbb{Z}_{8}\oplus\mathbb{Z}_{15}\cong\mathbb{Z}_{120}$, and $G/T(G)\cong\mathbb{Z}^2$. Its invariant-factor form is already $\mathbb{Z}^2\oplus\mathbb{Z}_{120}$.

3. The order-$16$ abelian groups include $\mathbb{Z}_{16}$, $\mathbb{Z}_8\oplus\mathbb{Z}_2$, $\mathbb{Z}_4\oplus\mathbb{Z}_4$, $\mathbb{Z}_4\oplus\mathbb{Z}_2\oplus\mathbb{Z}_2$, and $\mathbb{Z}_2^4$. Their different invariant factors show that equal order does not determine an abelian group.

## Common pitfalls

- The decomposition is not an arbitrary direct sum: invariant factors must satisfy $d_i\mid d_{i+1}$.
- Torsion-free does not mean free for arbitrary abelian groups; it means only that no nonzero element has finite order. The finite-generation hypothesis is essential for the conclusion $G\cong\mathbb{Z}^r$.
- The cyclic group $\mathbb{Z}_{ab}$ splits as $\mathbb{Z}_a\oplus\mathbb{Z}_b$ only when $a$ and $b$ are coprime.

## Connections

The theorem is the abelian counterpart of decomposing a finite group into structural pieces, and it uses quotient and direct-sum ideas from earlier chapters. In chemistry, an abelian symmetry group means all symmetry operations commute; its irreducible complex representations are then one-dimensional, which simplifies simultaneous phase or sign labels for orbitals and vibrations.

## Checkpoint

1. Put $\mathbb{Z}_{18}\oplus\mathbb{Z}_{24}$ into invariant-factor and elementary-divisor form.
2. For $G=\mathbb{Z}^3\oplus\mathbb{Z}_{4}\oplus\mathbb{Z}_{25}$, identify $T(G)$, the free rank, and $G/T(G)$.
3. Why does $\mathbb{Z}_{12}\cong\mathbb{Z}_3\oplus\mathbb{Z}_4$ but $\mathbb{Z}_{12}\not\cong\mathbb{Z}_6\oplus\mathbb{Z}_2$?
4. How many generators are needed for $\mathbb{Z}_{8}\oplus\mathbb{Z}_{12}\oplus\mathbb{Z}_{18}$ in invariant-factor form?
