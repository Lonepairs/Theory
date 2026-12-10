---
title: Lagrange's theorem
status: draft
prerequisites: left and right cosets
source: see 12_References/source_register.md
---

# Lagrange's theorem

## Statement

If $G$ is finite and $H \le G$, then

$|G| = [G:H]|H|$.

Therefore the order of every subgroup divides the order of the group. The order of every element divides $|G|$, because the cyclic subgroup $\langle g\rangle$ has order $\operatorname{ord}(g)$.

If $|G|$ is prime, then $G$ is cyclic. The converse is false for infinite groups and must be stated with the correct hypotheses.

## Chemistry connection

For a finite molecular point group, the order of a retained symmetry subgroup must divide the order of the parent group. This gives a quick consistency check when comparing a high-symmetry molecule with a substituted or distorted structure. It does not by itself determine which subgroup is physically realized, nor does every divisor guarantee a subgroup of the desired geometric type.

## Example

The point group $C_3v$ has order $6$. Its rotation subgroup $C_3$ has order $3$ and index $2$; a reflection subgroup has order $2$ and index $3$.

## Checkpoint

Use Lagrange to rule out impossible subgroup or element orders. Do not use it as a classification theorem: divisibility is necessary, not sufficient.

