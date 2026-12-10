---
title: nilpotent groups and central series
status: draft
prerequisites: normal subgroups, commutators, centers, quotient groups
source: see 12_References/source_register.md
---

# nilpotent groups and central series

## Definition / Setup

The lower central series of $G$ is

$$
\gamma_1(G)=G,\qquad \gamma_{i+1}(G)=[\gamma_i(G),G].
$$

The upper central series is $Z_0(G)=1$. Define $Z_{i+1}(G)$ as the preimage under the quotient map $G\to G/Z_i(G)$ of the center of that quotient; equivalently,

$$
Z_{i+1}(G)/Z_i(G)=Z\bigl(G/Z_i(G)\bigr).
$$

The group $G$ is nilpotent of class at most $c$ if $\gamma_{c+1}(G)=1$. Equivalently, $Z_c(G)=G$. A central series is a chain whose successive factors lie in the center of the corresponding quotient.

## Main results

The following conditions are equivalent for a group $G$ and integer $c\geq1$: $\gamma_{c+1}(G)=1$; $Z_c(G)=G$; and $G$ has a central series of length $c$. The lower and upper series therefore measure the same nilpotent depth from opposite directions.

Every abelian group is nilpotent of class at most $1$. If $G$ is nilpotent, then it is solvable. A short reason is that successive lower-central factors are central and hence abelian; commutators of sufficiently deep terms vanish, so the derived series reaches $1$.

Finite $p$-groups are nilpotent. One proof uses the nontrivial center of every finite $p$-group and induction on $|G|$. A finite group is nilpotent exactly when it is the direct product of its Sylow subgroups.

## Examples

1. For an abelian group $A$, $\gamma_1(A)=A$ and $\gamma_2(A)=1$, while $Z_1(A)=A$. Thus a nontrivial abelian group has class $1$.

2. In $D_8=\langle r,s\mid r^4=s^2=1,\ srs=r^{-1}\rangle$, the commutator subgroup is $\gamma_2(D_8)=\langle r^2\rangle$ and $\gamma_3(D_8)=1$. Also $Z(D_8)=\langle r^2\rangle$, and the quotient $D_8/Z(D_8)$ is abelian, so $Z_2(D_8)=D_8$. Hence $D_8$ has nilpotency class $2$.

3. The integer Heisenberg group consists of matrices

$$
H(\mathbb{Z})=\left\{\begin{pmatrix}1&a&c\\0&1&b\\0&0&1\end{pmatrix}:a,b,c\in\mathbb{Z}\right\}.
$$

Its commutators lie in the subgroup with $a=b=0$, which is central, and nontrivial commutators occur. Therefore $\gamma_2(H(\mathbb{Z}))$ is central and $\gamma_3(H(\mathbb{Z}))=1$: it is nilpotent of class $2$ and nonabelian.

4. $S_3$ is solvable but not nilpotent. Its center is trivial, so $Z_1(S_3)=1$; then $S_3/Z_1(S_3)\cong S_3$ still has trivial center, and the upper central series never reaches $S_3$.

## Common pitfalls

- The upper and lower central series are different chains; their terms should not be identified term by term.
- Nilpotent class $1$ means abelian. A group with class $2$ can be nonabelian because its first commutator subgroup is central but nontrivial.
- A solvable group need not be nilpotent: $S_3$ is the standard finite counterexample.

## Connections

Central series are useful when noncommutativity is controlled by layers, as in $p$-groups and unipotent matrix groups. In physics, operators whose commutators are central behave like controlled noncommuting observables; in chemistry, a central operation commutes with every symmetry operation and therefore can label symmetry sectors consistently.

## Checkpoint

1. Compute the lower central series of $D_8$ through the trivial subgroup.
2. Why does a nontrivial abelian group have nilpotency class $1$ rather than $0$ under this convention?
3. Explain the first two terms of the upper central series of $D_8$.
4. Give the implication from nilpotent to solvable and a counterexample to its converse.
