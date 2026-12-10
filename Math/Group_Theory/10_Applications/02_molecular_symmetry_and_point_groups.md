---
title: molecular symmetry and point groups
status: draft
prerequisites: geometry and symmetry, group actions, characters, irreducible representations
source: see 12_References/source_register.md
---

# molecular symmetry and point groups

## Definition / Setup

A molecular point group is the group of rigid Euclidean operations that leave a molecule's nuclear arrangement unchanged. For a **nonlinear** molecule this group is finite; linear molecules belong to the infinite groups $C_{\infty v}$ or $D_{\infty h}$ and are treated separately. The allowed operations include rotations $C_n$, reflections $\sigma$, inversion $i$, and improper rotations $S_n$ (a rotation followed by reflection in a plane perpendicular to its axis). The group acts on nuclei, Cartesian coordinates, orbitals, and vibrational displacement vectors.

Common families are $C_n$ (only the principal rotation), $C_{nv}$ (a principal rotation and $n$ vertical mirror planes), $D_n$ (a principal rotation and $n$ twofold axes perpendicular to it), $D_{nh}$ and $D_{nd}$ (additional horizontal or diagonal mirrors), and the high-symmetry groups $T_d$, $O_h$, and $I_h$. A molecule belongs to the group of the operations that actually preserve all labeled nuclei; isotopic substitution can remove operations.

For a finite-dimensional space of molecular functions, an operation $g$ acts by a matrix $\rho(g)$. The trace $\chi(g)=\operatorname{tr}\rho(g)$ is the character. Character tables list irreducible characters by conjugacy classes and also record basis functions such as $x,y,z$, rotations, or quadratic products. The abstract representation-theoretic meaning is the same as in the character note; chemistry labels such as $A_1$, $B_2$, and $E$ are names for irreducible representations.

## Main results

To build a vibrational representation for a molecule with $N$ atoms, begin with the $3N$-dimensional displacement space. For each symmetry operation, the character can be computed by summing the trace of the $3\times3$ Cartesian action over atoms left in place; atoms moved to different sites contribute zero to the trace in a site basis. This gives a reducible representation $\Gamma_{3N}$.

For a nonlinear molecule, translations transform as the vector representation and rotations as the axial-vector representation. The vibrational representation is

$$
\Gamma_{\mathrm{vib}}=\Gamma_{3N}-\Gamma_{\mathrm{trans}}-\Gamma_{\mathrm{rot}},
$$

with $3N-6$ dimensions. For a linear molecule the count is $3N-5$ because rotation about the molecular axis is not an independent displacement.

Decompose using character inner products:

$$
a_\alpha=\langle\chi_{\Gamma_{\mathrm{vib}}},\chi_\alpha\rangle_G=\frac{1}{|G|}\sum_{g\in G}\chi_{\Gamma_{\mathrm{vib}}}(g)\overline{\chi_\alpha(g)}.
$$

The coefficient $a_\alpha$ is the number of normal modes transforming as irreducible type $\alpha$. Orthogonality guarantees integers when the character calculation and class sizes are correct.

For an electric-dipole infrared transition, the dipole operator transforms as $(x,y,z)$, so a vibrational mode is **symmetry-allowed** in the infrared when its irreducible representation occurs in the vector representation. This is a necessary condition: the transition integral may still vanish for other reasons. Raman activity is likewise determined, as a symmetry condition, by quadratic functions $x^2,y^2,z^2,xy,xz,yz$. These are representation statements; the table's basis-function column is a shorthand for the corresponding transformation law.

## Examples

1. Water has point group $C_{2v}$. Its four irreducibles are $A_1,A_2,B_1,B_2$. With the common axis convention, $z$ transforms as $A_1$, $x$ as $B_1$, and $y$ as $B_2$. The three vibrational modes of $\mathrm{H_2O}$ decompose as $2A_1+B_2$ (the exact $B_1/B_2$ labels swap if the $x$ and $y$ axes are renamed). The character-table convention must therefore be stated with the axis choice.

2. Ammonia has point group $C_{3v}$ and six normal modes, with $\Gamma_{\mathrm{vib}}(C_{3v})=2A_1+2E$. The vector representation is $A_1\oplus E$ because $z$ is $A_1$ and $(x,y)$ is $E$, so **all six modes are symmetry-allowed in the infrared**. Note that $\mathrm{NH_3}$ has no $A_2$ vibrational mode: $A_2$ is absent from $A_1\oplus E$, so a hypothetical $A_2$ mode would be infrared-forbidden, but this molecule does not provide that example.

3. Boron trifluoride is planar with point group $D_{3h}$ ($|G|=12$). With $N=4$ atoms the displacement space is $\Gamma_{3N}$, of dimension $12$, and

$$
\Gamma_{\mathrm{vib}}(D_{3h})=A_1'+A_2''+2E'
$$

of dimension $1+1+2\times2=6=3N-6$. Careful: the $9$-dimensional space of fluorine displacements alone is **not** $\Gamma_{3N}$ and cannot have the whole molecule's translations and rotations removed from it. Of these modes $A_2''$ and $E'$ are infrared-allowed, while $A_1'$ and $E'$ are Raman-allowed.

4. In methane, the four H nuclei form an orbit under $T_d$ ($|G|=24$, stabilizer $C_{3v}$ of order $6$, so the orbit has size $24/6=4$). The vibrational representation is

$$
\Gamma_{\mathrm{vib}}(T_d)=A_1+E+2T_2
$$

of dimension $1+2+2\times3=9=3N-6$. The $T_2$ modes are infrared-allowed; $A_1$, $E$ and $T_2$ all appear among the quadratic functions and are therefore Raman-allowed.

## Common pitfalls

- A point group preserves labeled nuclei. Treating isotopically distinct atoms as interchangeable creates a larger, incorrect group.
- Character-table labels depend on axis conventions. The physics is unchanged when axes are relabeled, but $B_1$ and $B_2$ names may exchange.
- The $3N$ displacement representation is not yet the vibrational representation; translations and rotations must be removed with the correct linear-versus-nonlinear count.
- A basis-function entry means that the span transforms as the listed irreducible representation; it does not say that the function is invariant under every operation.
- IR and Raman activity are selection-rule consequences of tensor products, not merely visual properties of a normal-mode drawing.

## Connections

The molecular point group is a finite subgroup of a Euclidean isometry group, and its operations act on finite sets and vector spaces exactly as in the representation notes. Character decomposition uses Maschke's theorem over $\mathbb{C}$, while conjugacy classes and class sizes come from the earlier conjugation action. Isotopic substitution is a concrete example of restricting a symmetry group by changing the object being acted on.

## Checkpoint

1. For $C_{2v}$, identify the group order, its four one-dimensional irreducibles, and the vector representation under a stated axis convention.
2. Explain why an atom moved to a different site contributes zero to the trace in a site basis.
3. Starting with $3N$, derive the number of vibrational degrees of freedom for nonlinear and linear molecules.
4. Use a character table to test whether a proposed mode is IR-active or Raman-active.
