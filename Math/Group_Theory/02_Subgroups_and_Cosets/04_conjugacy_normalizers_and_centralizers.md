---
title: Conjugacy, normalizers, and centralizers
status: draft
prerequisites: left and right cosets
source: see 12_References/source_register.md
---

# Conjugacy, normalizers, and centralizers

## Definitions

Elements $x$ and $y$ are conjugate if $y=gxg^{-1}$ for some $g \in G$. The conjugacy class of $x$ is its orbit under the conjugation action. A subgroup is normal exactly when it is a union of conjugacy classes.

The centralizer of $x$ is $C_G(x)=\{g \in G:gx=xg\}$. The normalizer of $H$ is $N_G(H)=\{g \in G:gHg^{-1}=H\}$. The centralizer measures commutation with an element; the normalizer measures preservation of a subgroup under conjugation.

## Chemistry connection

Conjugate symmetry operations have the same abstract behavior when viewed through symmetry-equivalent axes or sites. In a molecule, the centralizer of a selected operation collects the group operations that commute with it, which helps identify compatible symmetry operations and simultaneous matrix block structure. A normalizer describes operations that preserve a chosen subgroup, useful when comparing a local symmetry axis with the full point group.

The geometric statement must be checked carefully: abstract conjugacy can identify operations of the same group-theoretic type even when a particular molecular drawing does not make the corresponding axes visually interchangeable.

## Example

In $S_3$, all transpositions are conjugate, while the two three-cycles form another conjugacy class. The centralizer of $(123)$ has order $3$.

## Checkpoint

When classifying an operation, compute its conjugacy class and centralizer. Record whether the conjugacy is being interpreted abstractly or through a specific molecular geometry.

