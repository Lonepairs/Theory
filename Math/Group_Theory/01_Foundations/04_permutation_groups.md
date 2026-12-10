---
title: Permutation groups
status: draft
prerequisites: group axioms and examples
source: see 12_References/source_register.md
---

# Permutation groups

## Symmetric and alternating groups

The symmetric group $S_n$ is the group of all bijections of an $n$-element set. Its operation is composition, and $|S_n|=n!$. Every permutation decomposes into disjoint cycles, and disjoint cycles commute. The alternating group $A_n$ consists of the even permutations and has order $n!/2$ for $n \ge 2$.

A transposition is a two-cycle. The sign homomorphism sends a permutation to $+1$ or $-1$ according to whether it is even or odd; its kernel is $A_n$.

## Chemistry connection

Permutations describe relabeling of identical nuclei, equivalent ligand sites, or basis functions. A symmetry operation induces a permutation of atom positions, so a point group can be represented inside a symmetric group. This is useful for nuclear-spin symmetry and for tracking how orbitals or vibrational basis functions are rearranged.

The distinction matters: a permutation of identical nuclei can be a bookkeeping operation even when no rigid spatial motion realizes it. Physical molecular symmetry uses operations that preserve the geometry and element/isotope labels; permutation-inversion methods add a separate formal framework for nuclear motion.

## Example

The threefold rotation of a trigonal molecule permutes three equivalent sites as $(123)$. A reflection through a plane containing one site can act as $(23)$. These permutations need not be the complete point-group description, but they show how geometric operations induce elements of $S_3$.

## Checkpoint

Write a permutation in cycle notation, determine its order from cycle lengths, and determine its parity. Then state whether the permutation represents a geometric operation, a label change, or both.

