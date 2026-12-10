---
title: Normal subgroups and quotient groups
status: draft
prerequisites: normal subgroups preview and homomorphisms
source: see 12_References/source_register.md
---

# Normal subgroups and quotient groups

## Construction

For $N \trianglelefteq G$, the quotient group $G/N$ is the set of cosets $\{gN:g \in G\}$ with multiplication

$(gN)(hN)=(gh)N$.

Normality makes this operation independent of the chosen representatives. The identity is $N$, and the inverse of $gN$ is $g^{-1}N$. The canonical projection $\pi:G \to G/N$ sends $g$ to $gN$ and has kernel $N$.

## Examples

- $Z/nZ$ is the quotient $Z/nZ$ in additive notation, with kernel $nZ$ under reduction modulo $n$.
- $S_3/A_3 \cong C_2$ because $A_3$ is normal and has index $2$.
- $C_nv/C_n \cong C_2$ when the rotation subgroup is factored out.

## Chemistry connection

The quotient $C_nv/C_n$ records whether a symmetry operation belongs to the rotation sector or to the sector containing a vertical reflection. In crystallography, the factor group obtained by quotienting a space group by its translation subgroup records the point-group action on the lattice. These quotients retain a chosen layer of symmetry while identifying operations that differ by the subgroup being factored out.

## Checkpoint

To construct a quotient, verify normality, list the cosets, and check the multiplication table on cosets. Do not replace this construction with informal cancellation of subgroup symbols.

