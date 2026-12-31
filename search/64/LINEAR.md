# An obstruction for all symmetry-invariant spaces of linear direction maps

Let $H(x,y)=D^2F(x)[y,y]/30$ for the [specified sextic](NON_SOS.md). Use $V=(\mathbb R^2)^{\otimes6}$ as its 64-dimensional real coordinate space. The group $G=O(2)^6\rtimes S_6$ acts by orthogonal transformations in the factors and permutations of the factors.

**Theorem.** Let $W\subseteq\operatorname{End}_{\mathbb R}(V)$ be any real linear subspace closed under conjugation by $G$. Suppose $Wx=V$ for at least one $x$. For a basis $A_1,\dots,A_m$ of $W$ write $E(x)=[A_1x,\dots,A_mx]$. Then
$$
                  H(x,E(x)u)
$$
is not a sum of squares in $(x,u)$.

The rank hypothesis holds on a dense open set if it holds anywhere, by the nonvanishing of a maximal minor. Therefore nonnegativity of the displayed polynomial is equivalent to global convexity. The theorem rules out a particular class of SOS proofs of that nonnegativity. It does not determine the sign of $H$. No symmetry assumption on the proposed individual squares is needed.

## The real coordinates and the group

The link to the complex coordinates in the definition is
$$
 z_j=2^{-5/2}\sum_{a=0}^{63} i^{|a|}(-1)^{a\cdot j}X_a.
$$
Here $a$ is a six-bit tensor index, $|a|$ counts its ones, and $a\cdot j$ is the bitwise dot product. Character orthogonality gives $\sum_j|z_j|^2=2\|X\|^2$ and the complementary labels are conjugate. Thus this is a real isometry onto the original coordinate space. We write $x$ for the real tensor in these coordinates. A local rotation gives opposite unit phases on the two values of that bit, which cancel in every balanced sextuple. A local reflection interchanges the two bit labels. These operations and permutations preserve $F$.

Use the four real matrices
$$
 I,\qquad J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},
 \qquad X_1=\begin{pmatrix}0&1\\1&0\end{pmatrix},
 \qquad Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix}.
$$
Their sixfold tensor words form a basis of $\operatorname{End}(V)$. In each position, conjugation by $X_1$ and $Z$ gives the four distinct pairs of signs on the four matrices. The projections $(I\pm\operatorname{Ad}_{X_1})/2$ and $(I\pm\operatorname{Ad}_Z)/2$ thus isolate any individual word by successive application in each factor. Since $W$ is invariant, it is spanned by a subset of the words. Rotation by $\pi/4$ interchanges $X_1$ and $Z$ up to sign, and permutations move the factors. Hence the subset is a union of whole families labeled by $(i,j,t)$, the counts of $I,J$ and letters from $\{X_1,Z\}$. There are 28 families. A change of basis of $W$ only changes the free parameters linearly.

## Three exclusions

If $W$ contains any of the following families, a restriction of $u$ already contradicts an SOS assertion.

* $(6,0,0)$ gives $H(x,x)=F(x)$.
* $(5,1,0)$ includes a matrix $A$ generating a rotation of a single bit. Twice differentiating $F(\exp(tA)x)=F(x)$ at zero and using $A^2=-I$ gives $H(x,Ax)=F(x)/5$.
* $(0,0,6)$ gives the substitution $w_j=z_{\bar j}u_j$ of the [bit-flip obstruction](SUBSTITUTIONS.md). Indeed $Z$ flips a single label bit and $X_1$ flips it with the additional factor $i(-1)^{j_b}$ at bit $b$. The 64 products of these factors are the 64 sign characters multiplied by powers of $i$. They are independent and obey the conjugation convention, forming a real basis of the permitted parameter space.

The first two exclusions use the [integer non-SOS certificate](exact.py).

## Reducing the remaining 25 families

Put $P=J^{\otimes6}$, a symmetric orthogonal involution with both signs of eigenvalue. Generically $x$ and $Px$ are linearly independent. For a word of type $(i,j,t)$, its transpose has sign $(-1)^j$, and the transpose of $PA$ has sign $(-1)^{j+t}$ relative to $PA$. Thus $Ax$ is orthogonal to $x$ if $j$ is odd, and orthogonal to $Px$ if $j+t$ is odd.

Any generically spanning union needs at least 64 words, at least one word with $j$ even, at least one with $j+t$ even, and at least two satisfying at least one of the two parity conditions. Indeed words satisfying neither condition have images in a space of dimension 62. The [finite verifier](verify_family.py) lists the inclusion-minimal unions satisfying the four counts. At a set that passes it stops extending that set, and checks minimality by deleting each member in turn. This is exhaustive because all four conditions are monotone. There are 137 minimal unions.

Every possible $W$ remaining contains one of these unions, so it suffices to rule out the 137. Extra parameters can be set to zero.

## A denominator lemma

For the word basis let $E(x)$ be the matrix of evaluations for one such union. We will show that it has generic rank 64 and that every common polynomial divisor of its maximal minors has degree at most two.

To see why this would finish the proof, suppose
$$
 H(x,E(x)u)=\sum_\nu (b_\nu(x)u)^2
$$
with polynomial row vectors $b_\nu$. Linearity of the summands in $u$ follows by comparing the lowest and highest powers under scaling of $u$. For real $x$ of full rank the right side vanishes on $\ker E(x)$, so each $b_\nu(x)$ belongs to the row space of $E(x)$. Thus $b_\nu(x)=a_\nu(x)E(x)$ with unique rational rows $a_\nu$. Indeed for any nonsingular column selection $I$ the formula is
$$
 a_\nu=(b_\nu)_I E_I^{-1}.
$$
These identities on dense open sets hold as rational identities. By the adjugate formula, every reduced denominator divides each nonzero maximal minor. Their least common multiple $d$ also divides each, and is homogeneous because it divides a nonzero homogeneous polynomial. If the claimed degree bound holds then $\deg d\le2$. Surjectivity on the full-rank set now gives the polynomial identity
$$
 d(x)^2 H(x,y)=\sum_\nu (d(x)a_\nu(x)y)^2.
$$
This contradicts the [exact obstruction to all base multipliers of degree at most four](obstruction/OBSTRUCTION.md).

## Proving the degree bound

All entries of $E$ are integer linear forms. For every minimal union the verifier chooses integer vectors $x_0,x_1$ and an integer matrix $Z_0$ with 67 columns. Consider the pencil
$$
      E(x_0+t x_1) Z_0.
$$
The verifier computes modulo the prime $p=65521$. The coefficient of $t$ has full row rank, as checked by elimination. Thus some maximal minor has degree 64 with leading coefficient nonzero modulo $p$. This also verifies generic rank over the reals.

By Cauchy–Binet, a common homogeneous divisor $d$ of the original maximal minors gives a divisor $d(x_0+t x_1)$ of every pencil minor. Its degree remains $\deg d$, since $d(x_1)=0$ would force every leading determinant to vanish. The monic greatest common divisor of the pencil minors over $\mathbb Q[t]$ has the same degree over $\mathbb R[t]$, by the Bézout identity. Its primitive integer associate divides each integer minor by Gauss's lemma. Its leading coefficient is nonzero modulo $p$ because it divides the leading coefficient of the degree-64 minor just identified. Thus the degree of the common divisor after reduction modulo $p$ bounds $\deg d$ from above.

Over the finite field, constant invertible row operations make 64 selected columns of the leading matrix the identity. Subtract constant combinations of these columns from the other three to clear their linear terms. The resulting pencil is
$$
                 [\,tI+F_0\ \ H_0\,].
$$
Such operations preserve the ideal of maximal minors. Define
$$
 r_0=\operatorname{rank}[\,H_0,F_0H_0,\dots,F_0^{63}H_0\,].
$$
Each column in this last matrix lies in the polynomial column module of the pencil. This follows inductively from $F_0v=(tI+F_0)v-tv$. Choose $r_0$ independent such constant columns and extend them to a constant basis with columns $v_1,\dots,v_{64-r_0}$. Keep the chosen columns and use $(tI+F_0)v_i$ instead of the added ones. The determinant of these 64 columns has degree $64-r_0$, with nonzero leading coefficient equal to the basis determinant. By Cauchy–Binet it is divisible by the greatest common divisor of the pencil minors. The verifier finds $r_0=64$ in 111 cases and $r_0=62$ in 26. This proves the required bound and the theorem.

## Arithmetic and replay

The word indexed by bit masks $a,b$ sends basis vector $e_k$ to $(-1)^{k\cdot b}e_{k\oplus a}$. Both masks set in one bit give $J$ there. This yields the signs and indices used by the verifier. Seeded generators select integer test inputs only. The rank checks are deterministic for those inputs, and no probability estimate is used. Primality is checked by trial division. The longest product sums have at most 4,096 terms, each bounded by $(p-1)^2$, so signed 64-bit arithmetic suffices.

Run the [family verifier](verify_family.py), the [substitution verifier](verify_sub.py), the [original non-SOS verifier](exact.py) and the [multiplier verifier](obstruction/verify.py). The multiplier check requires a C++17 compiler as described in its proof.

