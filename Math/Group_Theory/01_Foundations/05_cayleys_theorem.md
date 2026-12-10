---
title: Cayley's theorem
status: draft
prerequisites: permutation groups
source: see 12_References/source_register.md
---

# Cayley's theorem

## Statement and construction

Every group $G$ is isomorphic to a subgroup of the symmetric group on the underlying set $G$. For each $g$ in $G$, define left multiplication $L_g(x)=gx$. The map $g \to L_g$ is a homomorphism into $S_G$; it is injective because $L_g(e)=g$.

This is the regular representation of $G$ by permutations. It proves that permutation groups are not a special corner of group theory: every abstract group has a faithful permutation realization.

## Chemistry connection

For a finite molecular point group, an explicit action on atom labels, ligand sites, or basis functions gives a permutation representation. Cayley's theorem guarantees a faithful permutation representation in principle, but the regular representation may be much larger than the chemically useful action. In practice, one chooses the smallest meaningful set, such as equivalent atoms or a basis of orbitals.

## Checkpoint

Construct $L_g$ for a small group such as $C_3$ or $S_3$. Check that composition of the permutations follows the original group multiplication.

