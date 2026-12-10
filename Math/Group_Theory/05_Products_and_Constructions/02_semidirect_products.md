---
title: Semidirect products
status: draft
prerequisites: group actions and automorphisms
source: see 12_References/source_register.md
---

# Semidirect products

## Construction

Suppose $H$ acts on $N$ by automorphisms, giving $\varphi:H \to \operatorname{Aut}(N)$. The semidirect product $N \rtimes H$ has pairs $(n,h)$ with multiplication

$(n,h)(n',h')=(n \varphi(h)(n'),hh')$.

The subgroup $N$ is normal, $H$ is a complement, and the quotient by $N$ is $H$. If the action is trivial, the construction reduces to a direct product.

## Examples

The dihedral group $D_n$ is $C_n \rtimes C_2$, where the nontrivial element of $C_2$ sends a rotation to its inverse. More generally, $C_nv$ has the same rotation-reflection pattern.

## Chemistry connection

Molecular point groups with rotations and reflections provide a concrete semidirect-product pattern: the reflection reverses the orientation of the rotation generator, so the two parts do not commute as independent factors. The construction also models a set of equivalent fragments whose internal symmetry is acted on by permutations of the fragments.

## Checkpoint

Write the action $H \to \operatorname{Aut}(N)$ explicitly. Without the action, the notation $N \rtimes H$ does not specify a unique group.

