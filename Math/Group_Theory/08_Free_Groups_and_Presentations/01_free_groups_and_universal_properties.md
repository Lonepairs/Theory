---
title: free groups and universal properties
status: draft
prerequisites: group axioms, generated subgroups, homomorphisms, quotients
source: see 12_References/source_register.md
---

# free groups and universal properties

## Definition / Setup

Let $X$ be a set of symbols. Form the alphabet $X^{\pm1}=X\cup\{x^{-1}:x\in X\}$. A word is a finite string of letters from this alphabet. A word is reduced if it has no adjacent pair $xx^{-1}$ or $x^{-1}x$. Repeatedly deleting such pairs gives a unique reduced word.

The free group $F(X)$ is the set of reduced words, with multiplication given by concatenation followed by reduction. The empty word is the identity, and reversal with inverse letters gives the inverse word. The elements of $X$ generate $F(X)$ and satisfy no relations beyond the group axioms.

## Main results

**Universal property.** For every function $f:X\to G$ from the basis set into a group $G$, there is a unique homomorphism $\widehat f:F(X)\to G$ extending $f$. Explicitly, evaluate a reduced word by replacing each $x$ with $f(x)$ and each $x^{-1}$ with $f(x)^{-1}$.

This property characterizes $F(X)$ up to a unique isomorphism. If $|X|=n$, write $F_n$ for a free group of rank $n$. The free group on one generator is $F_1\cong\mathbb{Z}$; for $n\geq2$, $F_n$ is nonabelian. The free group is different from the free abelian group $\mathbb{Z}^n$, because words in different orders need not agree.

## Examples

1. In $F(a,b)$, the word $ab b^{-1}a^{-1}$ reduces to the empty word, while $ab$ and $ba$ are distinct reduced words. Thus $ab\neq ba$ in the free group.

2. Given $f(a)=(12)$ and $f(b)=(123)$ in $S_3$, the universal property gives a unique homomorphism $F(a,b)\to S_3$. The word $aba^{-1}$ evaluates to $(12)(123)(12)=(132)$.

3. For $X=\{a\}$, every reduced word is $a^n$ for a unique $n\in\mathbb{Z}$, and multiplication adds exponents. Hence $F(\{a\})\cong(\mathbb{Z},+)$.

4. If $X$ is empty, $F(X)$ is the trivial group. A map from the empty set into any group is unique, and the resulting homomorphism from the trivial group is unique.

## Common pitfalls

- A formal word in $F(X)$ is not the same thing as its image after choosing elements of a target group; different words can evaluate to the same target element.
- Reduction deletes only adjacent inverse pairs. One cannot commute letters while reducing a word in a nonabelian free group.
- The free group on $n$ generators is not $\mathbb{Z}_n$ and is not $\mathbb{Z}^n$ for $n\geq2$.

## Connections

The universal property is the group analogue of freely choosing generators before imposing relations. It underlies presentations, automata for reduced words, and constructions of homomorphisms in topology. In chemistry, mapping free generators to symmetry operations models all formal operation strings before the actual molecular relations identify some strings.

## Checkpoint

1. Reduce $a b a^{-1} b^{-1} b a b^{-1} a^{-1}$ in $F(a,b)$.
2. Construct the homomorphism $F(a,b)\to\mathbb{Z}_6$ sending $a\mapsto[2]$ and $b\mapsto[3]$, and evaluate $ab^{-1}a$.
3. Why is $F(a,b)$ nonabelian?
4. State the universal property in one sentence and explain why uniqueness matters.
