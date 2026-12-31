# Global bounds and explicit neighborhoods

This note gives two unconditional global Hessian estimates and explains how they enlarge the verified regions. Neither global interval excludes negative curvature.

Use the sextic $F$ in [the 64-variable definition](NON_SOS.md) and the sextic $G$ in [the 81-variable definition](../81/NON_SOS_81.md). For unit inputs and unit directions put
$$
 B_{64}(x,y)=\frac{D^2F(x)[y,y]}{30\cdot10^{12}},
 \qquad B_{81}(x,y)=\frac{D^2G(x)[y,y]}{30}.
$$

| Quantity | Global interval | Second interval used for variation |
|---|---:|---:|
| $B_{64}$ | $[-0.013,0.19]$ | $[-0.07,0.19]$ |
| $B_{81}$ | $[-0.00901,0.17001]$ | $[-0.02401,0.17001]$ |

Different matrices give the two endpoints of the global intervals. The second column of intervals is certified with a single matrix in each dimension. This distinction matters in the variation argument.

## 1. Spectral bounds in 64 variables

Write $z,w$ as in [the curvature proof](PROOF.md), now allowing unrestricted $x$. On the ordered monomials $v_{ijk}=z_i z_j w_k$ use an Hermitian coefficient matrix $A$. We express $B_{64}=v^*A v/10^{12}$. Indeed, in the ordered sextic formula, replacing the third and sixth factors by direction factors gives $D^2 F/30$. Complementing the indices of one triple accounts for conjugation. Entries are zero unless the two triples have equal bit sums in each column. Otherwise, the original entry is the corresponding integer coefficient of $F$.

The seven block types in [the non-SOS proof](NON_SOS.md) apply again. Simultaneous column complements reduce every sum to 0 or 1, with $k$ columns of sum 1. A triple is a word of length $k$ over three letters, and there are $64\binom6k$ blocks of the same type. Here only the first two factors of a triple may be interchanged. Interchanging letters 0 and 1 throughout the word gives the same monomial. Each representative has multiplicity $m_i=1$ or 2.

The Gram coefficients may be changed provided their totals are preserved in each monomial class. The classes are formed by the four base-slot permutations, the two direction-slot permutations, bit flips and bit permutations. The verifier enumerates 177 classes and works with a symmetric integer matrix $Q$ on representatives in each block. Expanded to the full block, an entry is repeated across the two corresponding sets of equivalent words. The number of occurrences of an upper triangular entry $(i,j)$ is
$$
 64\binom6k\, m_i m_j(2-\mathbf1_{i=j}).
$$
Both the original and new polynomials are invariant under bit permutations and bit flips. Hence equality of totals in these classes suffices, since the average of an individual monomial in a class has the same value for all members.

For each class distribute its signed total discrepancy uniformly over its entries. This is an exact adjustment. For each of the two supplied matrices the maximum adjustment is $1/3$ in absolute value. A full block has order at most 729, so the change in its operator norm is bounded by $729/3$. Since $\|v\|^2=8$ for unit $x,y$, the normalized spectral error is less than $10^{-6}$.

Let $D=\operatorname{diag}(m_i)$. On the constant vectors over each set of repeated indices the unadjusted matrix is orthogonally equivalent to $D^{1/2}QD^{1/2}$, and it vanishes on the orthogonal complement. A lower bound $l$ on the normalized matrix $8A/10^{12}$ follows by verifying
$$
 16Q+2(-l-10^{-6})10^{12}D^{-1}\succ0 .
$$
For the upper bound $u$ check $2(u-10^{-6})10^{12}D^{-1}-16Q\succ0$. These are integer matrices. The file [global_bounds.py](global_bounds.py) checks both inequalities for the second interval, and the sharper lower inequality for the first.

The verifier uses a numerical factorization only to suggest a rounded integer factor $L$. It verifies strict positive diagonal dominance of the exact symmetric residual $sM-LL^\mathsf T$ with $s$ a positive integer. Entries of $sM$ are bounded by $2^{58}$. The checked squared row norms below $2^{60}$ bound every partial dot product by Cauchy–Schwarz. The checked off-diagonal residual bound $2^{52}$ and row length at most 365 keep the row sums within signed 64-bit range. See [the exact checks](bounds_log.txt).

## 2. Spectral bounds in 81 variables

Use the matching tensors $D_w$ and the integer coefficients $c_i$ of [the 81-variable proof](../81/NON_SOS_81.md). Arrange the six slots as $x,x,y,x,x,y$. The fully symmetric tensor representing the sextic assigns to a tuple in orbit $i$ the coefficient $c_i/(10^{12}|O_i|)$. Contraction in these slots gives $B_{81}$. Regard the result as the quadratic form in $v=x\otimes x\otimes y$, which has norm one on the unit spheres.

The finer orbit list uses mode permutations, swaps of the first two slots within each half and interchange of the halves. This gives 494 classes. Allowing arbitrary permutations of the four base slots and the two direction slots gives 110 coarser classes. The matrices in [coeffs.json](../81/coeffs.json) specify coefficients on the finer classes in units of $10^{-14}$. The verifier adds a common rational correction to each tuple in a coarser class so that the coefficient sum there is exactly the original one. It checks the sums by integer arithmetic. Coarser class sums suffice because the tensor factors in the four base slots coincide, the two directions coincide, and the polynomials are mode averages.

Let $K$ be the resulting matrix on triples and $P$ the orthogonal projection onto the subspace symmetric in the first two slots. We have $K=PKP$ and $Pv=v$. For each interval $[l,u]$ the script checks
$$
 K-lP\succeq0,\qquad uP-K\succeq0.
$$
Here $P$ is half the sum of the identity and the simultaneous transposition of the first two slots in all four modes. Both are matching tensors.

The local trace, permutation and alternating permutation tests in the non-SOS proof apply to any such linear combination of matching tensors. They give 15 type multisets, with no need for full symmetry in all three slots. In each test the transposition exchanges letters 0 and 1 simultaneously on the row word. It adds a minus sign if the number of alternating types is odd. Since $K$ and $P$ are invariant under this transposition separately on rows and columns, equivalent rows agree up to this sign. A fixed word with a minus sign has zero row. Keep one representative of each nonzero class. The [integer verifier](../81/interval.py) clears positive denominators and checks positive pivots on all of these reduced symmetric matrices. See [the replay](../81/interval_log.txt).

## 3. A neighborhood estimate in all ambient directions

For either second interval, fix unit $y$ and let $a(x)$ be the corresponding unit row vector of monomials, viewed as a column. In 64 variables divide $v$ by $\sqrt8$, and in 81 variables take $v$ unchanged. Then
$$
 \langle a(x),a(x')\rangle=\langle x,x'\rangle^2
$$
for real unit inputs. In 64 variables this uses $\langle z(x),z(x')\rangle=2\langle x,x'\rangle$ after including the conjugate coordinates. The Hessian value is $a(x)^*Ma(x)$ for a single Hermitian matrix with spectrum in $[l,u]$ on the relevant space.

Subtract the scalar midpoint of the interval from $M$. The operator norm of the result is at most $(u-l)/2$. By taking the real part of the pairing between the sum and difference of the two vectors we get
$$
 |B(x,y)-B(x',y)|
 \le (u-l)\sqrt{1-\langle x,x'\rangle^4}
 \le \sqrt2 (u-l)\|x-x'\|.
$$
The last inequality follows from $1-t^4\le4(1-t)$ for $-1\le t\le1$.

For 64 variables the [restricted bound](PROOF.md) is $20998049/10^{11}$. For 81 variables the [restricted bound](../81/LARGE_81.md) uses $D^2G/6$ relative to the radial Hessian, giving $8308/(5\cdot10^9)$ for $B_{81}$ on unit inputs and directions. The exact checks compare the squares of these margins with $2(u-l)^2r^2$.

It follows that every nonzero base point has positive definite Hessian if its normalized vector lies within Euclidean distance $r$ of a unit point of the corresponding verified symmetry family, where

- $r=0.00057$ in 64 variables,
- $r=0.000006$ in 81 variables.

These are open neighborhoods in the respective unit spheres. Points outside them still require a separate argument.

