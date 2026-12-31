# An exact Hessian bound on a nine-dimensional family

This certificate concerns the sextic $F$ defined in the polynomial conventions of `NON_SOS_81.md`. It checks every direction $Y$ in the full 81-dimensional space, with the base point $X$ restricted as follows. It does not establish global convexity.

For arbitrary vectors $A,B,C\in\mathbb R^3$, let $V=V(A,B,C)$ have fourth-mode fibers
$$
 V_{000,:}=A,\qquad
 V_{p,:}=B\quad(p\in\operatorname{Perm}(0,1,1)),\qquad
 V_{p,:}=C\quad(p\in\operatorname{Perm}(0,2,2)),
$$
with all remaining coordinates zero. Write
$$
 h_G(X,Y)=\tfrac16 D^2G(X)[Y,Y],\qquad
 R(X)=\|X\|^6,\qquad \mu=\frac{8308}{10^9}.
$$

**Claim.** For all $A,B,C\in\mathbb R^3$ and every $Y\in\mathbb R^{81}$,
$$
 h_F(V,Y)\ \ge\ \mu h_R(V,Y),\qquad
 h_R(X,Y)=\|X\|^2\big(\|X\|^2\|Y\|^2+4\langle X,Y\rangle^2\big).
$$
The inequality is strict if both tensors are nonzero. It remains valid for any $X$ obtained from $V$ by mode permutations and independent orthogonal changes of coordinates in the four modes. Indeed each contraction uses only pairwise inner products within a mode, and the mode average is permutation invariant. Apply the inverse transformation to $Y$.

## Computing the coefficient matrices

By an orthogonal change of the fourth mode put
$$
 A=(z_0,0,0),\qquad B=(z_1,z_2,0),\qquad C=(z_3,z_4,z_5).
$$
Indeed one may take a line containing $A$, a plane containing that line and $B$, and an orthonormal basis adapted to them, even when some vectors vanish. The same change is applied to $Y$, which remains arbitrary. This reduces nine base coordinates to six real parameters.

Put $G=F-\mu R$. Let $d=10^{12}$, let $s_i$ denote the size of the orbit of matching tuple $r_i$, and set $L=\operatorname{lcm}_i s_i=8640$. Modify the integer coefficients of $F$ by replacing $c_0$ by $c_0-\mu d$, writing the result as $c'_i$. The first orbit represents $R$. Averaging over each full orbit gives the same polynomial as averaging over mode permutations alone, since the six arguments of a pure contraction coincide. The full average is symmetric in the six slots. Differentiating twice yields
$$
 dL\,h_G(X,Y)=
 \sum_u 5c'_{[u]}\frac{L}{s_{[u]}}D_u[X,X,X,X,Y,Y].
$$
The factor $5$ is $6\cdot5/6$.

The verifier expands this formula as $\sum_{\alpha}z^\alpha Y^\mathsf T H_\alpha Y$, with $|\alpha|=4$. It enumerates multisets of four of the 16 supported coordinates of the triangular form of $V$, accounting for order by their multinomial coefficients and including all signs. Given their four words, in each mode it tries every ordered pair of remaining indices and retains exactly the matchings compatible with all six indices. Taking Cartesian products gives all nonzero summands, with the last two words indexing the matrix entry. Mode symmetry allows the four lists of compatible matchings to be sorted when caching the sum. Every resulting $H_\alpha$ is checked for symmetry.

## Integer Gram identities

The verifier builds an integer matrix $Q$ whose columns come from orthogonalizing symmetric, alternating and pairwise sums and differences on orbits under permutations of the first three modes. It directly checks that its 81 columns are nonzero and mutually orthogonal, so $Y=Qv$ covers every direction. Put $C_\alpha=Q^\mathsf{T} H_\alpha Q$. Join indices if some $C_\alpha$ has a nonzero entry between them, and take the connected components $J$. The verifier checks that no coefficient couples different components.

For each $J$, form the vector $Z_J$ of $v_i z_p z_q$, ordered lexicographically by $i\in J$, $0\le p\le q<6$. The supplied integers give the lower triangles, row by row, of symmetric matrices $A_J$. The identities checked coefficient by coefficient are
$$
 Z_J^\mathsf{T} A_J Z_J =
 2\sum_{\alpha} z^\alpha\sum_{i,j\in J} v_i(C_\alpha)_{ij}v_j.
$$
For terms with $i\ne j$, the common factor of two from symmetry of both matrices is cancelled in the comparison. For $i=j$, distinct monomials of $Z_J$ contribute twice to the left side. Every degree-four exponent and every pair of direction coordinates is included, also when the target coefficient is zero.

There are 13 direction components. Three have nine coordinates each, eight have six each and two have three each. The 21 quadratic monomials per direction coordinate give Gram matrix orders $189,126,63$ respectively. In each such matrix the verifier splits the indices along connected components of the nonzero pattern, checking that all entries between components vanish. This leaves 52 diagonal blocks, of order at most 57. Exact fraction-free elimination verifies that every leading principal minor of each diagonal block is positive. By Sylvester's criterion each block is positive definite, so the same holds for each $A_J$. Summing and dividing by $2dL>0$ proves the claim. At nonzero $z$ and $v$ at least one $Z_J$ is nonzero.

## Sharpness and verification

Write $W(a,b,c)=V((a,0,0),(b,c,0),(b,-c,0))$. For $X=W(833339,-190441,121065)$ and $Y=W(-456570,-296934,209175)$, direct integer substitution in the same expansion gives
$$
 \frac{h_F(X,Y)}{h_R(X,Y)}
 =\frac{1936832164179467601804560125788334316498543}
 {233126464913233670222602905037716996000000000000}
 <0.0000083080751.
$$
Together with the lower bound this locates the minimum over the restricted family to within $7.51\cdot10^{-11}$. The pair also gives an upper bound on the unrestricted minimum.

Keep `large81.py`, `large_gram.json` and `non81.py` together and run `python large81.py` with Python 3.9 or later. The verification uses only Python integers and rational numbers from the standard library. The numerical procedure used to find the matrices is unnecessary for verification.



