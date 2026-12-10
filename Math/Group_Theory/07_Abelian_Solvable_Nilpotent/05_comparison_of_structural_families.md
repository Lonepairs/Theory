---
title: comparison of structural families
status: draft
prerequisites: abelian groups, commutators, derived series, central series
source: see 12_References/source_register.md
---

# comparison of structural families

## Definition / Setup

The three families are defined by different ways of making a group simpler:

- $G$ is abelian when $[G,G]=1$.
- $G$ is nilpotent when its lower central series reaches $1$, or equivalently its upper central series reaches $G$.
- $G$ is solvable when its derived series reaches $1$.

The central series uses commutators with the whole group at each step, whereas the derived series takes commutators of a term with itself.

## Main results

There is a chain of implications

$$
\text{abelian}\Longrightarrow\text{nilpotent}\Longrightarrow\text{solvable}.
$$

The first implication holds because an abelian group has $\gamma_2(G)=1$. For the second, the successive quotients in a central series are abelian, so repeated derived commutators eventually vanish.

Neither implication reverses in general. A nonabelian nilpotent group gives a counterexample to nilpotent implying abelian. A solvable nonnilpotent group gives a counterexample to solvable implying nilpotent. Every subgroup and quotient of a solvable group is solvable; subgroups and quotients of nilpotent groups also remain nilpotent, with the quotient statement using the induced central series.

For finite groups, nilpotence has the additional test that all Sylow subgroups are normal, equivalently the group is their direct product. Solvability instead concerns iterated abelian quotients and does not require normal Sylow subgroups.

## Examples

1. $D_8$ is nonabelian because $sr=r^{-1}s\neq rs$, but $\gamma_2(D_8)=\langle r^2\rangle$ and $\gamma_3(D_8)=1$. Thus it is nilpotent of class $2$ and hence solvable.

2. $S_3$ has $S_3'=A_3$ and $A_3'=1$, so it is solvable. Its center is trivial and its upper central series does not grow, so it is not nilpotent. This separates the last implication.

3. $A_4$ is solvable because its normal Klein four subgroup $V_4$ is abelian and $A_4/V_4\cong\mathbb{Z}_3$. It is not nilpotent: its Sylow $3$-subgroups are not normal, since there are four of them. Thus there are further solvable nonnilpotent examples beyond $S_3$.

4. For $G=\mathbb{Z}_{12}\oplus\mathbb{Z}_2$, all commutators are trivial, so $G'=1$, $\gamma_2(G)=1$, and the group lies in all three families at their first possible step.

## Common pitfalls

- The implication chain is one-way; replacing arrows by equivalences gives false statements.
- "Nilpotent" is not a synonym for "finite $p$-group". Finite $p$-groups are nilpotent, but groups such as $\mathbb{Z}$ and $D_8\times\mathbb{Z}$ are nilpotent too.
- Solvability concerns the derived series, not the lower central series. Computing the wrong series can lead to a wrong classification.

## Connections

These families organize increasingly weak forms of controlled noncommutativity. The comparison prepares the study of free groups, where the free group itself is usually neither solvable nor nilpotent, but its abelianization and nilpotent quotients remain useful. In chemistry, commuting symmetry operations form abelian sectors, while normal layers and quotient symmetries describe reductions caused by constraints or isotopic labeling.

## Checkpoint

1. Fill in the implication chain among abelian, nilpotent, and solvable groups.
2. Use $D_8$ and $S_3$ to show that both reverse implications fail.
3. Why is $A_4/V_4\cong\mathbb{Z}_3$ enough to prove that $A_4$ is solvable?
4. For a finite group, what normality condition on Sylow subgroups characterizes nilpotence?
