---
title: Burnside's lemma
status: draft
prerequisites: actions, orbits, and stabilizers
source: see 12_References/source_register.md
---

# Burnside's lemma

## Statement

If a finite group $G$ acts on a finite set $X$, the number of orbits is

$|X/G| = (1/|G|) sum_{g \in G} |\operatorname{Fix}(g)|$,

where $\operatorname{Fix}(g)=\{x \in X:gx=x\}$. The formula counts configurations up to the symmetry represented by $G$.

## Chemistry connection

Burnside's lemma counts distinct arrangements of ligands, substituents, or colors on a molecular framework after arrangements related by a point group are identified. The set $X$ must contain the raw assignments, and $G$ must act by moving the sites. The result is the number of genuinely distinct symmetry classes of assignments.

This is a counting method. It does not by itself determine energetic stability, electronic preference, or whether an arrangement is chemically accessible.

## Example pattern

For a ring of $n$ equivalent sites, let the cyclic rotation group act on assignments of two labels. Count assignments fixed by each rotation and average. Adding reflections changes the acting group and produces a dihedral count.

## Checkpoint

List the fixed configurations for each conjugacy type when possible. Group elements with the same fixed-point count to reduce the calculation.

