---
title: characters
status: draft
prerequisites: finite-group representations, conjugacy classes, inner products, maschkes theorem
source: see 12_References/source_register.md
---

# characters

## Definition / Setup

Let $G$ be finite and let $\rho:G\to\operatorname{GL}(V)$ be a finite-dimensional representation over $\mathbb{C}$. Its character is the class function

$$
\chi_\rho(g)=\operatorname{tr}(\rho(g)).
$$

It is constant on conjugacy classes because trace is invariant under similarity:

$$
\chi_\rho(xgx^{-1})=\operatorname{tr}(\rho(x)\rho(g)\rho(x)^{-1})=\chi_\rho(g).
$$

For complex-valued class functions define

$$
\langle\chi,\psi\rangle_G=\frac{1}{|G|}\sum_{g\in G}\chi(g)\overline{\psi(g)}.
$$

If $C_1,\ldots,C_k$ are the conjugacy classes and $c_i=|C_i|$, the same inner product is

$$
\langle\chi,\psi\rangle_G=\frac{1}{|G|}\sum_{i=1}^{k}c_i\chi(C_i)\overline{\psi(C_i)}.
$$

The trivial character is $1_G(g)=1$. The character of a direct sum is a sum, and the character of a tensor product is a pointwise product:

$$
\chi_{\rho\oplus\sigma}=\chi_\rho+\chi_\sigma,\qquad \chi_{\rho\otimes\sigma}=\chi_\rho\chi_\sigma.
$$

## Main results

For complex finite-group representations, characters determine representations up to equivalence. If $\chi$ and $\psi$ are irreducible characters, then

$$
\langle\chi,\psi\rangle_G=\begin{cases}1,&\chi=\psi,\\0,&\chi\neq\psi.\end{cases}
$$

The irreducible characters form an orthonormal basis of the space of complex class functions. In particular, the number of irreducible characters equals the number of conjugacy classes.

If $V$ decomposes as $V\cong\bigoplus_i m_iV_i$ with pairwise inequivalent irreducibles $V_i$, then

$$
\chi_V=\sum_i m_i\chi_i,\qquad m_i=\langle\chi_V,\chi_i\rangle_G.
$$

The degree is the value at the identity: $\chi_V(1)=\dim V$. For an irreducible complex representation of a finite group, $\dim V$ divides $|G|$ and $\dim V\leq\sqrt{|G|}$; the divisibility statement is a theorem for finite groups and should not be used without its hypotheses.

For a permutation representation on a finite set $X$, the character counts fixed points:

$$
\chi_X(g)=|\{x\in X:g\cdot x=x\}|.
$$

The regular representation has character $|G|$ at the identity and $0$ elsewhere. Its decomposition therefore contains each irreducible $V_i$ with multiplicity $\dim V_i$, giving the sum-of-squares formula

$$
|G|=\sum_i(\dim V_i)^2.
$$

## Examples

1. For $S_3$, use class representatives $1$, a transposition $t$, and a $3$-cycle $c$, with class sizes $1,3,2$. The irreducible character table is

$$
\begin{array}{c|ccc}
 &1&t&c\\\hline
\mathbf{1}&1&1&1\\
\operatorname{sgn}&1&-1&1\\
\operatorname{std}&2&0&-1
\end{array}
$$

The rows are orthonormal: for example,

$$
\langle\operatorname{std},\operatorname{std}\rangle_{S_3}=\frac{1}{6}(1\cdot4+3\cdot0+2\cdot1)=1.
$$

The degrees satisfy $1^2+1^2+2^2=6$. The permutation character on three points is $(3,1,0)$, and subtracting the trivial character gives $(2,0,-1)$, the standard character.

2. For $C_n=\langle r\rangle$, the $n$ irreducible characters are $\chi_j(r^m)=\zeta^{jm}$ with $\zeta=e^{2\pi i/n}$ and $0\leq j<n$. Orthogonality is the finite geometric sum

$$
\frac{1}{n}\sum_{m=0}^{n-1}\zeta^{(j-k)m}=\delta_{jk}.
$$

3. If $V$ has character $(3,1,0)$ for the $S_3$ classes above, then $\langle\chi_V,\mathbf{1}\rangle=1$ and $\langle\chi_V,\operatorname{std}\rangle=1$, so $V\cong\mathbf{1}\oplus\operatorname{std}$.

## Common pitfalls

- A character is a function on group elements, but only its values on conjugacy classes are independent.
- The conjugation formula uses complex conjugation in the inner product. Omitting it breaks orthogonality for non-real characters of cyclic groups.
- The degree is $\chi(1)$, not the average of character values.
- Character tables depend on the field and on a complete list of conjugacy classes; a partial table cannot determine all decompositions.
- The sum-of-squares formula applies to irreducible complex degrees of a finite group, not to arbitrary representations or infinite groups.

## Connections

Characters turn matrix equivalence into scalar class-function calculations. The conjugacy-class partition comes from the earlier conjugation action, while Maschke's theorem makes the multiplicity formula effective. Character values are also traces of symmetry operations on orbitals, vibrational modes, or quantum states, which is why later application notes use fixed-point counts and orthogonality.

## Checkpoint

1. Verify all three row norms and pairwise inner products in the $S_3$ table.
2. Decompose the permutation character $(3,1,0)$ of $S_3$ using inner products.
3. Prove that the regular character is zero away from the identity.
4. For $C_4$, write the four irreducible characters and check one nontrivial orthogonality sum.
