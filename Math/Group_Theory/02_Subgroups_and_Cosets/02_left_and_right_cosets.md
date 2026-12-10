---
title: Left and right cosets
status: draft
prerequisites: subgroup tests and lattices
source: see 12_References/source_register.md
---

# Left and right cosets

## Definition

For a subgroup $H \le G$ and an element $g \in G$, the left coset is $gH=\{gh:h \in H\}$ and the right coset is $Hg=\{hg:h \in H\}$. Every coset has the same cardinality as $H$. Two left cosets are either equal or disjoint, so the left cosets partition $G$; the same holds for right cosets.

The number of left cosets is the index $[G:H]$. Left and right cosets have the same number, although an individual left coset need not equal the corresponding right coset. They agree for every $g$ exactly when $H$ is normal.

## Chemistry connection

Cosets organize descriptions relative to a chosen symmetry subgroup. If $H$ is the subgroup retained by a labeled or constrained structure, the cosets of $H$ in a parent group classify the distinct symmetry sectors reached by applying operations outside $H$. This language also appears in crystallography, where cosets of a translation subgroup describe distinct point-group parts of a space group.

The coset count should not be confused with the number of symmetry-related atoms; that count is usually an orbit size and is obtained from an action and a stabilizer.

## Example

In $S_3$, let $H=\{e,(12)\}$. The left cosets are $H$, $(13)H$, and $(23)H$, so $[S_3:H]=3$. Since $H$ is not normal, left and right cosets differ.

## Checkpoint

To find cosets, multiply every element of $H$ by the same element on the same side. Do not mix left and right multiplication during a calculation.

