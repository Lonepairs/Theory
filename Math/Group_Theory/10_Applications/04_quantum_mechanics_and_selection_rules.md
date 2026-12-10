---
title: quantum mechanics and selection rules
status: draft
prerequisites: complex representations, characters, irreducible decomposition, molecular point groups
source: see 12_References/source_register.md
---

# quantum mechanics and selection rules

## Definition / Setup

Let a finite symmetry group $G$ act unitarily on a Hilbert space $\mathcal{H}$ by a representation $U:G\to\operatorname{U}(\mathcal{H})$. A Hamiltonian $H$ has the symmetry $G$ when

$$
HU(g)=U(g)H\qquad(g\in G).
$$

Every eigenspace of $H$ is then $G$-invariant, so it decomposes into irreducible representations. For a finite-dimensional eigenspace, this is exactly the decomposition from Maschke's theorem over $\mathbb{C}$. An irreducible component is a symmetry sector; its dimension is a possible symmetry-enforced degeneracy.

An observable or transition operator $O$ transforms by conjugation. If its components span a representation $\Gamma_O$, then matrix elements between an initial state in $\Gamma_i$ and a final state in $\Gamma_f$ are constrained by the group action. The relevant tensor product is

$$
\Gamma_f^*\otimes\Gamma_O\otimes\Gamma_i.
$$

The dual appears because a bra transforms contragrediently. A matrix element can be nonzero only if this tensor product contains the trivial representation, equivalently if its character inner product with the trivial character is nonzero.

## Main results

If $H$ commutes with $G$, Schur's lemma implies that on an irreducible representation occurring with multiplicity one, the symmetry-preserving part of $H$ acts as a scalar. Thus all states in that irreducible multiplet have the same energy unless another term breaks the symmetry. If an irreducible type occurs with multiplicity greater than one, symmetry alone permits an arbitrary operator on the multiplicity space, so it does not by itself force all copies to be degenerate.

For a finite group and an operator transforming in $\Gamma_O$, the selection rule is

$$
\langle\Gamma_f,\Gamma_O\otimes\Gamma_i\rangle_G\neq0
$$

as a necessary condition for a nonzero transition. In the common one-dimensional totally symmetric case, this reduces to the requirement that $\Gamma_O$ occur in $\Gamma_f\otimes\Gamma_i^*$. It is a symmetry condition, not a guarantee that the integral is numerically nonzero.

For electric-dipole spectroscopy, $O=\boldsymbol{\mu}$ transforms as the vector representation $(x,y,z)$. For a nondegenerate totally symmetric ground state $\Gamma_i=\mathbf{1}$, an excited state is electric-dipole allowed when its symmetry appears among $x,y,z$. For Raman scattering, the polarizability components transform as quadratic products $x_ix_j$.

Inversion gives a particularly simple parity rule. If the dipole operator is odd under inversion and initial and final states have parities $p_i,p_f\in\{+1,-1\}$, then the product $p_fp_i(-1)$ must be $+1$, so allowed electric-dipole transitions connect opposite parities. This rule is a one-dimensional character calculation for the subgroup $\{1,i\}$.

## Examples

1. In $C_{2v}$, take $z\sim A_1$, $x\sim B_1$, and $y\sim B_2$. From a totally symmetric ground state $A_1$, electric-dipole transitions to $A_1$, $B_1$, or $B_2$ states are symmetry-allowed through the corresponding dipole component. An $A_2$ final state is forbidden in the electric-dipole approximation.

2. In $C_{3v}$, the pair $(x,y)$ transforms as the two-dimensional irrep $E$. **From a totally symmetric $A_1$ initial state**, a transition to an $E$ excited state can be driven by in-plane polarization, while a $z$-polarized transition probes $A_1$. For a general initial state the full criterion $\Gamma_f^*\otimes\Gamma_O\otimes\Gamma_i\ni\mathbf{1}$ must be used; the label alone is not enough.

3. For a Hamiltonian with symmetric-group symmetry $\mathfrak{S}_3$ (not to be confused with the Schoenflies improper rotation $S_3$), an eigenvalue whose eigenspace contains the standard two-dimensional irrep has a symmetry-related doublet. A perturbation that preserves only a subgroup can split the doublet according to the restriction of that irrep to the subgroup.

4. In a centrosymmetric molecule, an even ground state and an even excited state give $p_fp_i(-1)=-1$, so the electric-dipole matrix element is zero by inversion symmetry. An odd excited state passes the parity test, although other point-group factors may still forbid it.

## Common pitfalls

- A degeneracy is forced by a multidimensional irrep only when the Hamiltonian truly commutes with the full group and the representation occurs as a symmetry multiplet.
- Selection rules are necessary conditions. Accidental cancellation, radial integrals, spin restrictions, or broken symmetry can change the observed intensity.
- Use the dual representation for the bra; in real molecular point groups the distinction may be invisible numerically but it is part of the general argument.
- A character-table basis function identifies transformation behavior. It does not claim that every transition involving that function is allowed.
- Spin, time reversal, and continuous rotational symmetry introduce additional structures beyond a finite point-group calculation.

## Connections

The invariant eigenspaces are submodules, and their irreducible decomposition uses Maschke's theorem and character inner products. Point-group character tables provide the concrete irreducibles and tensor-product labels. Restricting a representation after symmetry breaking explains how degeneracies split, while quotient and subgroup ideas identify which operations remain exact.

## Checkpoint

1. Prove that an eigenspace of a symmetry-commuting Hamiltonian is invariant under $G$.
2. Derive the trivial-representation condition in $\Gamma_f^*\otimes\Gamma_O\otimes\Gamma_i$ from invariance of a matrix element.
3. Apply the $C_{2v}$ vector representation to classify dipole-allowed final states from an $A_1$ ground state.
4. Use inversion characters to derive the opposite-parity electric-dipole rule.
