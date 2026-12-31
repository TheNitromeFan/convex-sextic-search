# An obstruction to a first-order proof for the 64-variable sextic

For the [specified sextic](NON_SOS.md), write
$$
 H(x,y)=D^2F(x)[y,y]/30,\qquad r(x)=\sum_{i=0}^{63}x_i^2 .
$$
A bidegree lists the degree in the base variables first and in the directions second.

## Theorem

Let $\mathcal I$ consist of all polynomials of bidegree $(8,2)$ of the form
$$
 \sum_j A_j(x)\partial_{x_j}H(x,y)+
 \sum_j D_j(x,y)\partial_{y_j}H(x,y),
 \qquad
 \deg A_j=(5,0),\quad \deg D_j=(4,1).
$$
All coefficients are free.

1. For any $\epsilon>0$ and $P\in\mathcal I$, the form
   $P-\epsilon r(x)^4r(y)$ is not a sum of squares.
2. If $P\in\mathcal I$ is a sum of real squares, each summand before squaring is a constant real linear combination of the 64 components of $\nabla_yH$.

If $H$ were nonnegative with a zero on the two unit spheres, both gradients would vanish there. The identity excluded in part 1 would rule out such a zero. The theorem explains a limitation of that test. It supplies no zero of the gradients and leaves global convexity open.

Run `python -B -O verify.py` with NumPy, SciPy and a C++17 compiler named `g++`. The verifier uses [the integer moment data](z.txt).

## 1. The functional

We construct a functional $L$ on bidegree $(8,2)$ with the following properties.

- $L(\mathcal I)=0$.
- The matrix $M_{a,b}=L(m_a\overline{m_b})$ on distinct monomials $m_a=z_{a_1}z_{a_2}z_{a_3}z_{a_4}w_{a_5}$ is positive semidefinite. Its null space as a space of polynomials is exactly the complex span of the 64 direction derivatives.

The matrix is nonzero. Since $r(x)=\frac12\sum_j|z_j|^2$, the value of $L$ on $r(x)^4r(y)$ is a positive weighted sum of diagonal entries and is strictly positive. Consequently $L(P-\epsilon r(x)^4r(y))<0$. In any SOS equality of this bidegree the squared polynomials have bidegree $(4,1)$, by comparing lowest and highest degrees under independent scalings of $x$ and $y$. If the sum belongs to $\mathcal I$, each such polynomial has zero squared norm under $L$ and belongs to the stated span. Returning to real coordinates and taking real parts proves part 2.

## 2. The first-order equations

Work over the complex numbers with the invertible linear coordinates $z,w$ in the definition. The chain rule gives the same space $\mathcal I$ with derivatives taken in these coordinates. The symmetries are bit permutations, independent bit flips and the six bit circles. For a bit circle multiply each coordinate by $e^{i\theta}$ or $e^{-i\theta}$ according as the bit is zero or one, simultaneously for $z$ and $w$. This preserves the conjugation conventions and the balanced formula for $H$.

Take $L$ to vanish on unbalanced monomials and to be constant on balanced monomial orbits. For bidegree $(8,2)$, balanced means five ones in each bit. The 114,937 classes are specified in [the block calculation](BLOCKS.md). The proposed values form the vector $Z+\Delta$ with $Z$ the integer data. We will construct a rational correction of norm less than 23.

Each gradient term is a derivative times a monomial in five input slots. If the differentiated slot has label $p$, the five input slots must have $2+p_{\rm bit}$ ones in each bit for a balanced product. Indeed the other five slots in $H$ have $3-p_{\rm bit}$ ones. This uniquely determines $p$. If even one bit has a count outside $\{2,3\}$, the pairing is zero. Otherwise, complement bits of count three to get count two, making $p=0$ in the normalized array.

There are ten possible normalized columns on five inputs. Sort the six columns and identify lists under permutations of all five inputs for a base derivative or of just the first four for a direction derivative. This gives 76 and 287 classes, respectively. The [field enumerator](fields.py) scans sorted lists lexicographically with indices beginning at zero. By invariance of $L$ and $H$, the pairing with a derivative times one input monomial is constant within a class. Testing the sum over the class suffices without any symmetry restriction on $A_j,D_j$.

For each ten-row representative, choose the five undifferentiated slots of $H$ in all possible ways. These are three base and two direction slots in the first case, four base and one direction slot in the second. Assign the other five slots to the input monomial. When the balance test succeeds, reconstruct the missing label and add the corresponding integer $C_i$ to the input class. Multiply each row by the number of ordered arrays in its ten-row class. The transpose of the resulting matrix with 363 columns computes all the required pairings up to nonzero factors. Indeed every placement of the slots gives the same class sum over ordered arrays. Differentiation in a base or direction slot contributes a further common factor of four or two.

### The seven redundant equations

Euler's identities give
$$
 \sum_j z_j\partial_{z_j}H=4H,\qquad
 \sum_j w_j\partial_{w_j}H=2H .
$$
Multiply them by any invariant quartic in the base variables. There are seven basis quartics $Q_i$, obtained by summing over ordered balanced arrays of four slots. Each column specifies a pairing of the four rows up to complement. The sorted multiplicity triples, or partitions of six into at most three parts, index the seven classes. Permuting four rows realizes every permutation of the three pairings.

All direction equations together imply $L(HQ_i)=0$. For the base equations the fields $z_jQ_i$ correspond to counting the choices of a row equal to the missing label and checking the quartic type of the remaining four rows, with weight $1/5$ per choice. This comes from averaging the five placements of the distinguished $z_j$. In normalized columns the distinguished row is zero. The verifier checks by rational elimination that the seven relations have an invertible minor on base indices $26,43,9,49,54,48,24$. We may drop those seven equations. Denote the remaining matrix by $S$.

## 3. Exact correction

Divide every column of $S$ by the positive integer part of its Euclidean norm divided by $2^{23}$. Call the scaled matrix $B$. Round $B$ entrywise to the nearest integer, obtaining $A$. Only stored entries can change, and the verifier counts fewer than four million of them. Thus $\|B-A\|_{\rm op}\le\|B-A\|_F<1000$.

The [correction verifier](correction.py) checks
$$
 A^\mathsf TA-(2{,}050{,}000)^2 I\succ0
$$
using the integer residual test of [the block calculation](BLOCKS.md). Hence the smallest singular value of $B$ exceeds $2{,}049{,}000$. With $d=B^\mathsf T Z$, put
$$
 \Delta=-B(B^\mathsf TB)^{-1}d.
$$
This is rational, $B^\mathsf T(Z+\Delta)=0$, and
$\|\Delta\|_2^2\le\|d\|_2^2/(2{,}049{,}000)^2<23^2$.
The last inequality is checked with fractions. Thus all 363 equations hold exactly.

In forming the unweighted columns there are at most 112 contributions of magnitude below $10^{10}$ per entry. The ordered counts are applied using Python integers. Each column of $A$ has checked squared norm below $2^{48}$, bounding all absolute partial sums in the sparse integer Gram product by Cauchy–Schwarz.

## 4. Positivity with the forced kernel

There are 28 charge types. Except in the type where all six column sums are two, the verifier proves strict positivity on all distinct monomials. In that type it retains a subspace of codimension one, omitting coordinate 145 from the unique reduced block of order 287. This is the trivial representation of the group permuting the six bits. Its order is the number of word orbits under those permutations and the four base-slot permutations, the same 287 classes as for the direction fields. Its representation dimension is one, so only one test vector is omitted.

The test for $Z$ on the retained subspaces subtracts $10^6$ times the identity before the group reduction. The correction changes the operator norm by less than $42699\cdot23<10^6$. Thus the corrected form is strictly positive on each retained subspace.

Every exceptional charge block, including its bit flips, has a known nonzero vector in the radical. In fact the terms of $\partial_{w_p}H$ have column sums $3-p_{\rm bit}$, hence sums two or three. These 64 derivatives are nonzero and lie in distinct blocks. Nonvanishing follows by taking the term with three occurrences of $p$ and three of its complement, whose coefficient in the ordered formula is $C_0\ne0$. For every monomial $m$ of bidegree $(4,1)$ the product $\overline m\,\partial_{w_p}H$ is annihilated by Section 2. A Hermitian form positive definite on a subspace of codimension one and having a nonzero radical vector is positive semidefinite with exactly that one-dimensional radical. This proves the claims about $L$.


