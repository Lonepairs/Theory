---
title: Transitive and faithful actions
status: draft
prerequisites: actions, orbits, and stabilizers
source: see 12_References/source_register.md
---

# Transitive and faithful actions

## Definitions

An action is transitive when it has one orbit: for any $x,y \in X$, some $g \in G$ satisfies $gx=y$. It is faithful when the only element acting trivially on all of $X$ is the identity. The kernel of the action is

$\ker(G \to S_X) = \{g \in G:gx=x for every x \in X\}$.

Every action becomes faithful after replacing $G$ by its quotient by the kernel. A transitive action is equivalent to the action on cosets $G/H$ for a stabilizer $H$.

## Chemistry connection

The action of a point group on a set of equivalent sites is transitive when every site in that set can be reached from every other by a symmetry operation. It may fail to be faithful if some operations leave the selected set unchanged as a set and fix every selected site individually. This is why a selected atom set may show less symmetry than the complete molecule.

## Checkpoint

Compute both the orbit decomposition and the kernel. Do not call an action faithful merely because the group acts nontrivially somewhere.

