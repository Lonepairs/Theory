---
title: Actions, orbits, and stabilizers
status: draft
prerequisites: homomorphisms and permutation groups
source: see 12_References/source_register.md
---

# Actions, orbits, and stabilizers

## Definition

A left action of a group $G$ on a set $X$ is a map $G \times X \to X$, written $(g,x) \to gx$, such that $ex=x$ and $(gh)x=g(hx)$. Each $g$ therefore gives a permutation of $X$, so an action is a homomorphism from $G$ to $S_X$.

The orbit of $x$ is $Gx=\{gx:g \in G\}$. The stabilizer is $G_x=\{g \in G:gx=x\}$. The orbit-stabilizer theorem states, for finite $G$,

$|Gx| = [G:G_x] = |G|/|G_x|$.

## Chemistry connection

Let a molecular point group act on the set of atom positions. The orbit of one atom is the set of symmetry-equivalent positions, and its stabilizer is the site-symmetry subgroup. A molecule with a group of order $12$ and a site stabilizer of order $3$ has an orbit of size $4$, so that site belongs to a set of four equivalent positions.

The same calculation applies to equivalent ligand orientations or basis functions, provided the action and the set being acted on are stated explicitly.

## Checkpoint

For every action, name $G$, $X$, the operation $gx$, one orbit, and one stabilizer before using orbit-stabilizer.

