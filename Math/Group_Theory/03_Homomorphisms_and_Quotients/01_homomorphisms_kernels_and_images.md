---
title: Homomorphisms, kernels, and images
status: draft
prerequisites: group axioms and subgroups
source: see 12_References/source_register.md
---

# Homomorphisms, kernels, and images

## Definition

A map $\varphi:G \to K$ is a group homomorphism when $\varphi(ab)=\varphi(a)\varphi(b)$ for all $a,b \in G$. It sends the identity to the identity and inverses to inverses. The kernel is $\ker(\varphi)=\{g:\varphi(g)=e_K\}$ and the image is $\operatorname{im}(\varphi)=\{\varphi(g):g \in G\}$. The kernel is normal in $G$; the image is a subgroup of $K$.

The map is injective exactly when its kernel is trivial. A homomorphism is an isomorphism when it is bijective.

## Examples

- Reduction modulo $n$ gives $Z \to Z/nZ$, with kernel $nZ$.
- The determinant map $\mathrm{GL}_n(R) \to R^*$ records the scalar determinant.
- The sign map $S_n \to \{+1,-1\}$ has kernel $A_n$.

## Chemistry connection

Let a molecular point group act on a selected set of equivalent atoms. Each symmetry operation induces a permutation, giving a homomorphism from the point group to a symmetric group. The kernel contains operations that leave every selected atom fixed; the image is the permutation symmetry visible on that set. A similar construction sends operations to matrices acting on a chosen orbital or vibrational basis.

The determinant map also separates proper and improper orthogonal operations: proper rotations have determinant $+1$, while reflections and inversion contribute $-1$ according to the matrix convention and dimension.

## Checkpoint

For a proposed map, test multiplication first. Then calculate its kernel and image separately; they answer different structural questions.

