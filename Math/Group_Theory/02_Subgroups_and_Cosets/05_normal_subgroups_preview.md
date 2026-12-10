---
title: Normal subgroups preview
status: draft
prerequisites: conjugacy, normalizers, and centralizers
source: see 12_References/source_register.md
---

# Normal subgroups preview

## Definition

A subgroup $N \le G$ is normal, written $N \trianglelefteq G$, when $gNg^{-1}=N$ for every $g \in G$. Equivalent conditions are $gN=Ng$ for every $g$, or that $N$ is a union of conjugacy classes. Normality is exactly what makes multiplication of cosets well-defined.

The kernel of every homomorphism is normal. The center $Z(G)$ and every subgroup of an abelian group are normal.

## Chemistry connection

Quotienting by a normal subgroup can describe symmetry after operations in that subgroup are treated as equivalent. In crystallography, the translation subgroup is normal in a space group, and the resulting factor group captures the point-group part. For molecular point groups, a normal rotation subgroup can be factored out to record whether an operation contains an additional reflection component.

This is a structural reduction, not a claim that the removed operations cease to exist physically.

## Example

The rotation subgroup $C_n$ is normal in $C_nv$, and $C_nv/C_n$ has two elements. The two cosets distinguish the rotations from the operations obtained by composing a rotation with a vertical reflection.

## Checkpoint

Before writing $G/N$, prove that $N$ is normal. A set of cosets without normality is not automatically a quotient group.

