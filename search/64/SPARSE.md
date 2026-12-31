# An exact Hessian bound for sparse base points

Let $F$ be the 64-variable polynomial in [the definition](NON_SOS.md). For any real base point $x$ with at most three nonzero complex coordinates $z_0,\ldots,z_{31}$, and **every** real $y\in\mathbb R^{64}$, the following holds.

$$
 \frac{D^2F(x)[y,y]}{30}\ge 10^8\|x\|^4\|y\|^2.
$$

## Reducing the number of base points

The phases of the coordinates transform by
$$
 z_j\longmapsto e^{\,\mathrm i\langle \theta,s(j)\rangle} z_j,\qquad
 s(j)_k=(-1)^{\operatorname{bit}_k(j)},\quad \theta\in\mathbb R^6.
$$
This respects complex conjugation, preserves the real Euclidean norm and preserves $F$ by column balance. For any three distinct labels below 32 their sign vectors are linearly independent. Their top-bit coordinates are all 1, so dependence would make three distinct vertices of the cube collinear. This cannot happen since a point strictly between two distinct unit-length vectors of the same norm has smaller norm. Thus one can prescribe all three phase changes at once. We can assume the three complex coordinates are real $a,b,c$, allowing any to vanish. The direction $y$ is transformed by the same orthogonal map.

Permuting bit positions and flipping any subset of bit positions preserves $F$. To classify a triple, put its labels in three rows, flip columns to put zero in the first row and count the columns of each of the four possible kinds. Minimize this count vector over row permutations. Equal minima give equivalent triples by sorting the columns. If a bit operation moves a label into the upper half, we can use its complementary label for the coordinate since the value is real. The script considers every three-element subset of the 32 lower labels and obtains ten representative triples. This covers the smaller supports by inserting zeros.

## Checking the matrix polynomials

The sextic expression sums over ordered balanced arrays with coefficients unchanged by permuting rows. Therefore $D^2F/30$ replaces its last two factors by the corresponding linear forms of $y$. To form the real matrix of this quadratic in $y$, the [script](sparse64.py) enumerates four base labels from the three chosen labels and their complements, with multinomial weights. In each bit position the number of ones required in the last two labels is fixed. Enumerate all choices satisfying those requirements.

Each resulting ordered pair $(i,j)$ contributes to the matrix of real parts with sign $+1$. It contributes to the matrix of imaginary parts with sign $+1$ if exactly one label is in the upper half, and $-1$ otherwise. Mixed terms vanish by global conjugation. The ordered labels give matrix entries directly, so storing the upper triangle requires no extra off-diagonal factor.

Subtract $10^8(a^2+b^2+c^2)^2 I_{64}$. Join two indices when the corresponding off-diagonal polynomial is nonzero. The largest connected block has order four. For every leading principal minor $p$ of every block, the script expands the determinant in integers and verifies that
$$
 (a^2+b^2+c^2)^k p(a,b,c)
$$
has only even powers, nonnegative coefficients and strictly positive coefficients for the three pure powers. The successful exponents $k$ are at most 24. Hence each minor is positive away from the origin. Sylvester's criterion gives positive definiteness there, and at the origin both sides vanish. All 640 minors are accounted for in [the log](exact_checks.txt).

This calculation does not bound the Hessian for unrestricted base points. The separate [exact evaluation check](evaluate64.py) compares this expansion to a direct enumeration of all sextic terms at one input and direction.

