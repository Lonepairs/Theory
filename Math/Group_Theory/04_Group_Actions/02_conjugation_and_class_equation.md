---
title: Conjugation and the class equation
status: draft
prerequisites: actions, orbits, and stabilizers
source: see 12_References/source_register.md
---

# Conjugation and the class equation

## Conjugation action

The group $G$ acts on itself by conjugation: $g.x = gxg^{-1}$. The orbit of $x$ is its conjugacy class, and the stabilizer is the centralizer $C_G(x)$. For finite $G$,

$|Cl_G(x)| = [G:C_G(x)]$.

The center $Z(G)$ consists of elements with one-element conjugacy classes. Splitting $G$ into conjugacy classes gives the class equation

$|G| = |Z(G)| + \sum [G:C_G(x_i)]$,

where the sum uses one representative from each noncentral class.

## Chemistry connection

Conjugate operations are related by changing the symmetry frame. In a point group, rotations about symmetry-equivalent axes may lie in the same conjugacy class. The centralizer identifies operations that commute with a selected operation, which is useful when choosing simultaneously compatible symmetry operators or organizing matrix representations.

The class equation is an abstract counting tool; a visual similarity between two molecular operations is not enough to establish conjugacy.

## Checkpoint

Compute a conjugacy class by conjugating with generators, then compute its centralizer. Check that the class size times the centralizer size equals $|G|$.

