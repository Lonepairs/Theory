# Group Theory Index

This is the working roadmap for the Group Theory library. The order is a recommended dependency order, not a restriction on where notes may be added.

## Status legend

- `planned`: topic is listed but has no note yet.
- `reading`: source material is being collected or studied.
- `draft`: a first note exists and needs review.
- `stable`: definitions, arguments, examples, and references have been checked.

## Learning path

| ID | Topic block | Main questions | Folder | Status |
|---|---|---|---|---|
| G01 | Foundations | What is a group, and how are groups generated? | [01 Foundations](01_Foundations/README.md) | draft |
| G02 | Subgroups and cosets | How do subgroups sit inside a group, and what does index measure? | [02 Subgroups and Cosets](02_Subgroups_and_Cosets/README.md) | draft |
| G03 | Homomorphisms and quotients | Which structure-preserving maps exist, and how do kernels produce quotients? | [03 Homomorphisms and Quotients](03_Homomorphisms_and_Quotients/README.md) | draft |
| G04 | Group actions | How can groups act on sets, and what do orbits and stabilizers reveal? | [04 Group Actions](04_Group_Actions/README.md) | draft |
| G05 | Products and constructions | How are larger groups built from smaller groups? | [05 Products and Constructions](05_Products_and_Constructions/README.md) | draft |
| G06 | Finite groups | What can order, Sylow subgroups, and counting say about a finite group? | [06 Finite Groups](06_Finite_Groups/README.md) | draft |
| G07 | Important families | What distinguishes abelian, solvable, and nilpotent groups? | [07 Abelian, Solvable, and Nilpotent](07_Abelian_Solvable_Nilpotent/README.md) | draft |
| G08 | Free groups and presentations | How can generators and relations describe a group? | [08 Free Groups and Presentations](08_Free_Groups_and_Presentations/README.md) | draft |
| G09 | Representation theory | How can abstract groups be studied through linear algebra? | [09 Representation Theory](09_Representation_Theory/README.md) | draft |
| G10 | Applications | Where do symmetry groups appear in chemistry, geometry, physics, and computation? | [10 Applications](10_Applications/README.md) | draft |
| G11 | **Intersections** | How do abstract theorems translate into chemical facts, and what structures can chemistry suggest back? | [13 Intersections](13_Intersections/README.md) | draft |

## Intersections（专题）

`13_Intersections/` 不是线性学习路径的一环，而是**横向专题**：把 Lagrange、轨道–稳定化子、维数平方和、正规子群、双覆盖等定理逐条翻译成化学事实，再反过来从化学命题提取同态结构。

建议在完成 G01–G06 后随时插入阅读，**不必等全部学完**。这两篇的用途偏向科研迁移，而非课程应试。

## Recommended first milestone

Complete the following minimum path before branching into advanced topics:

1. Group axioms and standard examples.
2. Subgroups, generated subgroups, cyclic groups, and order.
3. Cosets and Lagrange's theorem.
4. Homomorphisms, kernels, images, and the first isomorphism theorem.
5. Normal subgroups and quotient groups.
6. Group actions, orbit-stabilizer, and conjugation.
7. Sylow theorems and classification of finite abelian groups.

## Dependency map

```text
Foundations
    -> Subgroups and Cosets
    -> Homomorphisms and Quotients
    -> Group Actions
    -> Products and Constructions
    -> Finite Groups
    -> Abelian, Solvable, and Nilpotent Groups
    -> Free Groups and Presentations
    -> Representation Theory
    -> Applications
```

## Chemistry crosswalk

| Group-theory idea | Chemistry setting | What to look for |
|---|---|---|
| Finite symmetry group | Molecular point groups | Composition of rotations, reflections, inversion, and improper rotations |
| Subgroup | Symmetry retained after isotopic substitution or distortion | Which operations still preserve the labeled structure |
| Permutation group | Relabeling identical nuclei or equivalent sites | The permutation induced on atom labels, basis functions, or spin functions |
| Group action | Symmetry-related atoms, orbitals, and orientations | Orbits, stabilizers, and the number of equivalent positions |
| Homomorphism | Action on a selected set of atoms or basis functions | Kernel operations invisible to the selected object and the induced image |
| Quotient or factor group | Crystallographic factor groups and symmetry reduction | Identifying operations that differ only by a normal subgroup |
| Representation | Matrices acting on orbitals, vibrations, or electronic states | Characters, reducible representations, and irreducible components |

The chemistry examples in the first four sections use molecular symmetry as the main bridge. A point group describes rigid operations that preserve a molecule's nuclear arrangement; an isotopic label changes the object being preserved and can therefore reduce the group. A permutation of identical nuclei is an additional labeling action and should not automatically be confused with a physical rigid motion.

## Next actions

- [ ] Add the first source to `12_References/`.
- [ ] Choose a notation convention for left and right actions.
- [x] Draft the G01 notes using `templates/topic_template.md`.
- [x] Draft the G02 notes on subgroups and cosets.
- [x] Draft the G03 notes on homomorphisms and quotients.
- [x] Draft the G04 notes on group actions.
- [x] Draft the G05 notes on products and constructions.
- [x] Draft the G06 notes on finite groups.
- [ ] Add a small exercise set for each completed topic block.
- [x] Record chemistry-focused examples beside the relevant concepts.

