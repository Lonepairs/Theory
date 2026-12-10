---
title: Computational group theory
status: draft
prerequisites: subgroups, actions, and finite groups
source: see 12_References/source_register.md
---

# Computational group theory

## Reproducible workflow

For a finite group given by permutations or matrices:

1. Record the generators and the multiplication convention.
2. Verify closure or use a trusted group constructor.
3. Compute the order, element orders, center, conjugacy classes, and subgroup structure.
4. Compare the result with theoretical constraints such as Lagrange and Sylow.
5. Save the software name, version, input, and output summary.

Systems such as GAP and SageMath can perform these calculations, but the software output does not replace a mathematical definition of the group.

## Chemistry connection

Computational checks are useful for molecular point groups, permutation groups on equivalent nuclei, and representations of vibrational or orbital bases. A script can verify that a proposed set of symmetry matrices is closed, identify conjugacy classes, and construct a character table input. The geometry, atom labels, coordinate convention, and basis ordering must be recorded because different conventions can produce different-looking matrices for isomorphic groups.

## Checkpoint

Recompute at least one result by hand, such as an element order or a subgroup index. Treat generated files as reproducible evidence only when the input and version are preserved.

