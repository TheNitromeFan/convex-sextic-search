# An exact obstruction for every quartic multiplier in the base variables

Let $F$ be the [64-variable sextic](NON_SOS.md) and put
$H(x,y)=D^2F(x)[y,y]/30$. The normalization here omits the positive
factor $10^{-12}$ used in the curvature bounds.

**Theorem.** No nonzero real polynomial $q(x)$ of degree at most four
makes $q(x)H(x,y)$ a sum of squares.

The theorem concerns a method of proving convexity. It does not decide
whether $H$ takes a negative value. Run `python -O verify.py` with
64-bit Python, NumPy and a C++17 compiler named `g++`. The script compiles
a helper in a temporary directory. See [the recorded replay](checks.txt).

## 1. Why seven equations suffice

Write $z_j=z_j(x)$ as in the definition and $w_j=z_j(y)$. Conjugating
a variable complements its six bits. Replace the last two of the six
ordered factors in $F$ by $w$ to obtain $H$.

The balanced-column rule gives invariance under a circle for each bit.
For that bit, multiply both $z_j$ and $w_j$ by $e^{i\theta}$ if it is zero
and by $e^{-i\theta}$ otherwise. Conjugate pairs are preserved, so this
is a real orthogonal transformation. There is also invariance under
permutations and independent flips of the bits.

If $qH$ is SOS, its highest total degree part is SOS and nonzero.
The degree $d$ of $q$ must be even. Replace $q$ by its highest part
times $(\sum x_i^2)^{(4-d)/2}$. This reduces the claim to degree four.
Averaging the SOS over the symmetries just described gives another SOS,
by averaging its Gram matrix. It is nonzero, since it averages a nonzero
nonnegative polynomial and includes a neighborhood of the identity.
The result is $\bar q H$ with $\bar q$ invariant.

Averaging over the six circles kills every monomial except those with
two ones per column among its four rows. Up to complement, each such column
specifies one of three partitions of the rows into two pairs. Row permutations
realize all permutations of these three types. The sorted multiplicities of
the types therefore classify the orbits. They are the seven partitions of 6
into at most three parts, padded with zeros. Write $Q_j$ for the sum over
**ordered** arrays of type $j$. These span the invariant quartics.

We will give a functional $L$ on bidegree $(8,2)$ that vanishes on all
seven $Q_j H$ and is **strictly** positive on every nonzero real square
of bidegree $(4,1)$ before squaring. Every summand in an SOS of bidegree
$(8,2)$ must have bidegree $(4,1)$ before squaring. This follows by considering
the highest and lowest powers under separate real scalings of $x$ and $y$.
Their coefficients are sums of squares and cannot cancel. This proves
the theorem once we verify the functional.

## 2. Encoding the moment values

Represent a monomial by eight base rows followed by two direction rows.
Set its value to zero unless each of the six columns has weight five.
For a balanced monomial we use the orbit under permutations of the eight
base rows, interchange of the two direction rows, and the bit symmetries.
All values are real. Total bit flip implements conjugation.

The helper [canonical.cpp](canonical.cpp) complements each column to set
its first direction bit to zero. It stores the eight base bits in positions
0 through 7, and the second direction bit in position 8. Interchanging
directions and normalizing again complements the eight base bits exactly
in columns whose bit 8 is one. Try both orders of the directions.

For a fixed column order, sorting the eight base rows lexicographically
with ones first minimizes the sequence of column integers. Lower bit
positions correspond to earlier rows. After a prefix, the only freedom
is inside classes of rows tied on the prefix. The routine `canon` tries
every remaining column attaining the least possible next integer, sorting
within the current ties, then recurses. Identical columns need only be
tried once. This computes the least six-column code, packed in base 512.
In particular it represents a member of the orbit and is constant on that
orbit. The six bits of the original variable labels are the six column
positions, independent of the nine bits in each column code.

The 114,937 entries of [z.txt](z.txt), in order of first encounter in
the block enumeration below, define an integer vector $Z$. The final
functional uses $Z+\Delta$ with $\|\Delta\|_2<20$. We first prove a
margin for $Z$, then construct $\Delta$ exactly.

## 3. Moment matrices

Use distinct monomials $m=z_{a_1}\cdots z_{a_4}w_b$. The moment matrix
has entries $L(m\overline{m'})$. A nonzero entry requires the two
five-row arrays to have equal column sums in all six positions.
By complementing and permuting bits, it suffices to consider $k$ sums
equal to two, followed by $l$ equal to one and the rest zero. There are
28 cases. A word consists of six five-bit columns with these weights.
Permuting the first four rows leaves $m$ unchanged. Retain the resulting
distinct monomials, at most 42,699 in any block.

For each of these matrices $M$ built with $Z$ the verifier checks
$$
 M-10^6 I\succ0 .
$$
The correction changes each entry by less than 20, so its operator norm
is at most $42699\cdot20<10^6$. Thus the corrected matrix remains positive
definite. The $z_j$ and likewise the $w_j$ are complex linear bases, so positivity
of these matrices on distinct monomials gives the required strict positivity.

## 4. How to check the large blocks

Here are details of the finite group reduction in [blocks.py](blocks.py).
For fixed $k,l$ the group $G=S_k\times S_l$ permutes columns of the two
nonconstant weights. A permutation acts by reindexing an array, so
$g\cdot v=v[g]$, with group product chosen to compose these actions.
The routine `rows` takes one representative $a_i$ per orbit of distinct
monomials and computes its stabilizer $H_i$. It sorts columns of each
weight separately and compares under all 24 base-row permutations.
The orbit is identified with $G/H_i$. Denote the entries of the shifted
matrix by
$$
 K_{ij}(g)= (M-10^6 I)_{a_i,\,g\cdot a_j}.
$$
These are constant on $H_i g H_j$. Subtract the shift only when $i=j$
and $g\in H_i$.

For a real orthogonal irreducible representation $\rho$ of $G$, take
vectors $u_{ip}$ in its space. The reduced matrix is
$$
 A_{ip,jq}=\sum_{g\in G} K_{ij}(g)
 \langle u_{ip},\rho(g)u_{jq}\rangle.
$$
To see why, let $P_i$ average $\rho$ over $H_i$. For an orthonormal
basis vector $e_r$, use the function supported on orbit $i$ with value
$\langle e_r,\rho(g)P_i u_{ip}\rangle$ at $g\cdot a_i$.
Schur orthogonality makes pairings under the shifted matrix vanish
between different irreducibles or different $r$. For equal indices the
pairing is
$$
 \frac{|G|}{(\dim\rho)|H_i||H_j|}\,A_{ip,jq}.
$$
Indeed, replace both coset sums by group sums divided by stabilizer
sizes, put the second group element equal to the first times $g$, and
average over the first. The projectors may be dropped in $A$ by double
coset invariance. The positive factors give a diagonal congruence and
a positive scalar.

We use the standard real Specht modules of symmetric groups, and tensor
products for the two factors. For each partition the orthogonal ambient
permutation space has row tabloids as an orthonormal basis. Each standard
tableau contributes its polytabloid, the alternating sum of its tabloid
over the column permutations. These span the corresponding irreducible
Specht module by the standard basis theorem. If $U$ lists them, the code
computes $U^\mathsf{T}\rho(g)U$ in this ambient permutation space with
integers. A floating pivot routine chooses subsets of columns for each
$i$. Correctness of that choice is verified without numerical rank
assumptions. Positive definiteness of $A$ proves that the resulting
functions are independent, and the script checks that the sum of
$(\dim\rho)\operatorname{order}(A)$ equals the number of distinct
monomials. Thus these functions form a basis. There are 130 nonempty
reduced matrices, the largest of order 1,182.

## 5. Exact positivity and counting

Each matrix coefficient before summing over $G$ has magnitude at most
$|G|\le720$. The absolute sum of all contributions to any reduced entry
is at most $720^2(2\cdot10^{12}+10^6)<2^{60}$.
The script scales each integer matrix by a positive integer to keep
all entries below $2^{60}$ in magnitude. It uses a numerical factorization
to suggest an integer matrix $D$, and checks that the exact residual after
subtracting $DD^\mathsf T$ is strictly diagonally dominant with positive
diagonal. Checked squared row norms below $2^{61}$ bound every partial
dot product by Cauchy–Schwarz. Residual entries off the diagonal below
$2^{52}$ in magnitude permit signed 64-bit row sums since the order is at
most 1,182. Thus no accuracy assumption about the factorization is needed.

The verifier also counts the number $N_\alpha$ of ordered balanced arrays
in each class. If $m_i$ is the number of ordered four-base-row arrangements
of $a_i$, put $w_i=m_i |G|/|H_i|$. For a double coset of size $s$, the
count for the pair of orbits is $w_i w_j s/|G|$. This is the fraction
$s/|G|$ of the independent ordered pairs, by uniformity of their relative
group element. Double the count for distinct orbits when only one triangle
is visited. The other choices of column sums have multiplicity
$64\cdot6!/(k!l!(6-k-l)!)$. The grand total is $\binom{10}{5}^6=252^6$.

## 6. Making the seven pairings zero

For the representative of class $\alpha$, try all 70 choices of four of
the eight base rows. A choice contributes if those four rows are balanced.
Its partition type gives $j$, and the six remaining rows have a sextic
coefficient $C_i$. Add $N_\alpha C_i$ to $T_{j\alpha}$.
This sums all placements of the quartic. Each fixed placement gives the
same polynomial, hence the pairing of a vector $v$ with $Q_jH$ is
$(Tv)_j/70$.

Using unbounded integers and rational elimination, [correction.py](correction.py)
forms $G_0=TT^\mathsf T$ and $d=TZ$, solves $G_0 u=d$ and checks that equation.
Put $\Delta=-T^\mathsf T u$. Then $T(Z+\Delta)=0$ and
$$
 \|\Delta\|_2^2=u^\mathsf T G_0 u=u^\mathsf T d<2 .
$$
This is within the margin from Section 3. The corrected functional
therefore proves the stated obstruction. It leaves open the sign of
the Hessian on actual vectors.

