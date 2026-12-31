# Exact non-SOS certificate for an 81-variable sextic

This proof tests the non-SOS property only. Convexity requires a separate argument.

## Polynomial conventions

Let $V=(\mathbb R^3)^{\otimes4}$, with variable array $X=(x_{ijkl})_{0\le i,j,k,l<3}$. Number six tensor slots $0,\ldots,5$. List the 15 perfect matchings of the six slots in lexicographic order starting at index 0. Write the smaller endpoint first in each edge, and sort the edges within a matching.

A four-tuple $u\in\{0,\ldots,14\}^4$ defines $D_u\in V^{\otimes6}$. In each mode $h$, take the product of three Kronecker deltas equating indices along matching $u_h$ and multiply over all four modes. The contraction
$$
D_u[X^6]=\langle D_u,X^{\otimes6}\rangle
$$
uses the Frobenius inner product, so all equalized indices are summed from 0 to 2.

Use the simultaneous permutation of six slots and arbitrary permutation of the four modes. The lexicographically least representatives of the resulting 21 orbits, in order, are
$$
\begin{array}{lll}
(0,0,0,0)&(0,0,0,1)&(0,0,0,4)\\
(0,0,1,1)&(0,0,1,2)&(0,0,1,3)\\
(0,0,1,4)&(0,0,1,5)&(0,0,4,4)\\
(0,0,4,5)&(0,0,4,8)&(0,0,4,13)\\
(0,1,2,3)&(0,1,3,4)&(0,1,3,5)\\
(0,1,3,7)&(0,1,3,11)&(0,1,3,14)\\
(0,1,5,7)&(0,1,5,12)&(0,4,8,10).
\end{array}
$$
Read across rows. Write $r_i$ for the representative at position $i$, $[u]$ for the orbit index of $u$, and
$$
P_i(X)=\frac1{24}\sum_{\pi\in S_4}D_{\pi r_i}[X^6].
$$
In particular $P_0(X)=\|X\|^6$. The polynomial tested by the verifier is
$$
 F(X)=\frac1d\sum_{i=0}^{20}c_i P_i(X),
$$
where $c$ and $d$ are the integer coefficient array and positive denominator given by the constants `COEFFICIENTS` and `DENOMINATOR` in `non81.py`.

## The moment functional

Construct the integer matrix
$$
 A_{ij}=\sum_{[u]=j}\langle D_{r_i},D_u\rangle.
$$
Each summand equals $3^{k_1+k_2+k_3+k_4}$, where $k_h$ counts connected components in the union of the two matchings in mode $h$. Indeed every component allows one free index. The component count is 3 for equal matchings, 2 for distinct matchings sharing an edge, and 1 otherwise.

Let $t$ and $\delta$ be `TARGET` and `SHIFT` in the verifier. Define
$$
 y_i=\frac{t_i/t_0+\delta A_{i0}/A_{00}}{1+\delta}.
$$
Solve $A m=y$ by rational Gaussian elimination. The script rechecks the solution by clearing the common positive denominator and multiplying back. Set
$$
 T=\sum_u m_{[u]}D_u,\qquad L(\langle U,X^{\otimes6}\rangle)=\langle T,U\rangle .
$$
This defines a linear functional on all homogeneous sextics because $T$ is invariant under all six slot permutations, while a polynomial determines the symmetrization of any representing tensor. Invariance under mode permutations yields $L(P_i)=y_i$ and $L(F)=c^{\mathsf T}y/d$.

## Positive semidefiniteness on cubic squares

Group slots $0,1,2$ as row slots and slots $3,4,5$ as column slots. The resulting matrix of $T$ has quadratic form equal to $L(q^2)$ on each coefficient tensor of a cubic $q$, since squaring is tensor product followed by symmetrization. Permuting tensor factors groups the three slots within each mode. The matrix of $D_u$ then becomes the tensor product of four local matching maps.

For one mode, in $(\mathbb R^3)^{\otimes3}$, let $B_i(v)$ insert $v$ at slot $i\in\{0,1,2\}$ and the identity two-tensor in the remaining slots. Then $B_a^\mathsf{T}B_b=g(a,b)I$ with $g(a,a)=3$ and $g(a,b)=1$ otherwise. This positive definite Gram matrix makes the three images linearly independent as subspaces. Call their sum the trace space and its orthogonal complement $H$.

There are two local matching patterns, each preserving both spaces.

* Three crossing edges give the permutation taking column slot $j$ to row slot $p(j)$, counting each side from 0. Its entry between trace vectors indexed by $a,b$ is $g(a,p(b))I$.
* A single crossing edge from column slot $j$ to row slot $i$ gives $B_i B_j^\mathsf{T}$. Its entry on those trace vectors is $g(a,i)g(j,b)I$. It vanishes on $H$.

Thus the trace-space test, denoted $\mathrm{T}$, may discard the identity factors. On $H$, it suffices to test the three-dimensional permutation representation $\mathrm{P}$ and its sign twist $\mathrm{A}$. To see this, every orthogonal representation $\rho$ of $S_3$ embeds isometrically into a direct sum of copies of its left regular representation by
$$
 v\longmapsto \frac1{\sqrt6}\sum_{g\in S_3} e_g\otimes \rho(g^{-1})v .
$$
This intertwines $\rho$ with left translation on the first factor. The six-dimensional regular representation splits into copies of $\mathrm{P}$ and $\mathrm{A}$. For each $i$, take the two vectors
$$
 u_i=\frac1{\sqrt2}\sum_{g(0)=i}e_g,\qquad
 v_i=\frac1{\sqrt2}\sum_{g(0)=i}\operatorname{sgn}(g)e_g .
$$
Together they form an orthonormal basis. Left translation by $p$ sends $u_i$ to $u_{p(i)}$ and $v_i$ to $\operatorname{sgn}(p)v_{p(i)}$. Consequently a local permutation has entries $\mathbf 1_{a=p(b)}$ in $\mathrm{P}$ and $\operatorname{sgn}(p)\mathbf 1_{a=p(b)}$ in $\mathrm{A}$. A local map with one crossing has entries zero in both tests.

For each choice of the four local types from $\{\mathrm{P},\mathrm{A},\mathrm{T}\}$, sum the tensor products of these three-by-three local matrices with coefficients $m_{[u]}$. Nonnegativity of all these tests implies positive semidefiniteness of the original matrix by the preceding orthogonal decomposition, congruences on trace spaces and embeddings on the complements. Permutation of modes gives equivalent tests, so only 15 type multisets are required.

## Reduction and arithmetic check

Within one test, rows and columns are indexed by words in $\{0,1,2\}^4$. A permutation $p$ of the three row slots transforms a word by applying $p$ to every letter. The corresponding row is multiplied by $\operatorname{sgn}(p)^k$ where $k$ is the number of $\mathrm{A}$ types. The same holds independently on the column slots. This follows from the slot invariance of $T$ and the local transformation rules above. Thus indices within an orbit give signed copies of the same row and matching column. When $k$ is odd, words with all four letters equal give zero rows since they admit an odd stabilizer. Any other word uses at least two letters and has trivial stabilizer. There are 14 orbits in total, including one with all letters equal.

The verifier keeps one representative per orbit after removing forced zeros. This gives 15 rational symmetric blocks of order 13 or 14. It multiplies by a common positive denominator and checks strict positivity of every pivot using fraction-free symmetric elimination. All pass, so $L(q^2)\ge0$ for every real cubic form.

For the stated input the final value is
$$
 L(F)=-\frac{14064612243957141675673}{1411001411000000000000000000}<0.
$$
Hence $F$ is not a sum of squares. An SOS representation of a homogeneous sextic would necessarily use homogeneous cubics, since the lowest and highest nonzero homogeneous degrees in a sum of real polynomial squares cannot cancel.

