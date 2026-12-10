---
title: word and conjugacy problems
status: draft
prerequisites: free groups, presentations, normal forms, homomorphisms
source: see 12_References/source_register.md
---

# word and conjugacy problems

## Definition / Setup

For a finitely presented group $G=\langle X\mid R\rangle$, the **word problem** asks for an algorithm that decides, for every word $w$ in $X^{\pm1}$, whether $w=1$ in $G$. The **conjugacy problem** asks for an algorithm that decides, for words $u,v$, whether there is $g\in G$ with $g^{-1}ug=v$.

These are questions about the quotient defined by a presentation. A formal word can be nonempty and reduced in the free group while becoming trivial after relators are imposed.

## Main results

In a free group, the word problem is solved by free reduction: a word is the identity exactly when its reduced form is empty. The conjugacy problem is also decidable. First cyclically reduce each word by removing inverse pairs from the two ends; two cyclically reduced words are conjugate exactly when one is a cyclic permutation of the other.

For arbitrary finite presentations, no uniform solution to the word problem exists: there are finitely presented groups with undecidable word problem. The conjugacy problem can also be undecidable for finitely presented groups. Thus a presentation by itself does not guarantee an effective normal-form algorithm.

If a homomorphism $\varphi:G\to Q$ is available, $\varphi(w)\neq1$ proves $w\neq1$ in $G$. Such maps give useful certificates of nontriviality, but $\varphi(w)=1$ does not prove $w=1$ unless $\varphi$ is known to be injective on the relevant information.

## Examples

1. In $F(a,b)$,

$$
a b b^{-1} a^{-1}\longrightarrow a a^{-1}\longrightarrow1,
$$

so the word problem answer is yes. The word $ab a^{-1}b^{-1}$ is already reduced and is nontrivial in the free group.

2. The words $ab$ and $ba$ in $F(a,b)$ are conjugate because

$$
a^{-1}(ab)a=ba.
$$

They are distinct elements, since their reduced forms differ. By contrast, $ab$ and $ab^{-1}$ are cyclically reduced but are not cyclic permutations of one another, so they are not conjugate in $F(a,b)$.

3. In $G=\langle a\mid a^3\rangle$, the free word $a^4$ is not empty, but in $G$ it equals $a$ because $a^3=1$. The presentation supplies the extra reduction rule.

4. Mapping $F(a,b)$ to $\mathbb{Z}$ with $a\mapsto1$ and $b\mapsto0$ sends $a b a$ to $2$, so $a b a\neq1$ in the free group. This illustrates how a homomorphism can certify nontriviality.

## Common pitfalls

- Free reduction solves the word problem only in a free group; relators in a presentation create additional identifications.
- Conjugate elements need not be equal. The words $ab$ and $ba$ are a concrete example.
- A homomorphism sending a word to the identity cannot certify that the original word is trivial unless injectivity is available.

## Connections

The word and conjugacy problems connect algebra to algorithms, rewriting systems, and computational group theory. In physics and chemistry, deciding whether two operation strings represent the same symmetry or the same operation up to a change of reference frame is a concrete instance of equality or conjugacy testing.

## Checkpoint

1. Reduce $a^{-1}b^{-1}b a$ in a free group.
2. Are $abc$ and $bca$ conjugate in $F(a,b,c)$? Exhibit a conjugating element.
3. Why does $a^6=1$ in $\langle a\mid a^3\rangle$?
4. What extra information would make a homomorphism useful for proving that a word is nontrivial?
