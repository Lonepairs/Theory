---
title: Group axioms and examples
status: draft
prerequisites: none
source: see 12_References/source_register.md
---

# Group axioms and examples

## Definition

A group is a set $G$ with a binary operation, written multiplicatively as $ab$, satisfying:

1. Closure: $ab$ is in $G$ for all $a,b$ in $G$.
2. Associativity: $(ab)c = a(bc)$ for all $a,b,c$ in $G$.
3. Identity: there is an element $e$ with $eg = ge = g$ for every $g$ in $G$.
4. Inverses: every $g$ has an element $g^{-1}$ with $gg^{-1} = g^{-1}g = e$.

The operation need not commute. A group is abelian when $ab = ba$ for every pair.

## Standard examples

- $(Z,+)$ is an infinite abelian group; its identity is $0$ and the inverse of $n$ is $-n$.
- $(Z/nZ,+)$ is a finite cyclic group of order $n$.
- The nonzero real numbers under multiplication form an abelian group.
- The permutations of a finite set form the symmetric group $S_n$ under composition.
- The rigid operations that preserve a molecule form a finite point group under successive composition.

The last example is a physical realization of an abstract finite group. The identity leaves the molecule unchanged, an inverse undoes an operation, and associativity comes from composition of functions.

## Useful consequences

The identity and each inverse are unique. Cancellation holds: $ab = ac$ implies $b = c$, and $ba = ca$ implies $b = c$. A finite group has an integer order $|G|$; an element $g$ has an order $\operatorname{ord}(g)$, the least positive integer $m$ for which $g^m=e$.

## Chemistry connection

For a molecule, a symmetry operation is allowed only when it maps every nucleus to a nucleus of the same element and isotope at the corresponding position. The group therefore depends on labels. A parent molecule may have $D_3h$ symmetry, while isotope substitution can remove some operations and leave a subgroup. This is a direct use of the group axioms, not merely a visual classification.

## Checkpoint

Given a proposed operation set, test closure first. Then identify the identity and inverse of each operation. For a point group, distinguish the physical operation from the matrix or permutation used to represent it.

