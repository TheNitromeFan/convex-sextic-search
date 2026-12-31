# An exact obstruction to the quadratic multiplier

Let $F$ be the 64-variable sextic defined in `../NON_SOS.md`. This certificate proves
$$
 \|x\|^2 D^2 F(x)[y,y]\quad\text{is not a sum of squares.}
$$
In fact, no nonzero real polynomial multiplier of degree at most two in
$x,y$ makes this directional second derivative SOS. This rules out a particular way of proving convexity.
It gives **no conclusion** about whether $F$ is convex.

The command `python -O verify_obstruction.py` uses NumPy, the two parent files
`exact.py` and `data.py`, and the witnesses `z.txt` and `zy.txt`. Each successful run checks
an integer certificate. Floating-point calculations suggest integer factors whose
validity the script checks separately.

## Functional

Use the linear forms $z_j=z_j(x)$ of the parent definition and $w_j=z_j(y)$.
We define a linear functional $T$ on forms of bidegree $(6,2)$ in $x,y$.
The slot order for a monomial is
$$
 z_{a_1}z_{a_2}z_{a_3}w_{a_4}
 z_{a_5}z_{a_6}z_{a_7}w_{a_8}.
$$
Write the eight labels as rows of an eight-by-six binary matrix. Unless
each column has weight four, assign zero to the monomial. Otherwise, complement
each column starting with 1 and rank the resulting column from 0 through 34
in increasing lexicographic order. Write the six ranks in nondecreasing order
$j_0,\ldots,j_5$ and form their index
$$
 I=\sum_{r=0}^5 \binom{j_r+r}{r+1}.
$$
This is the combinatorial number system on six-element subsets of
$\{0,\ldots,39\}$, with subset entries $j_r+r$. Repeat the procedure for
all permutations of the six $x$ slots and the two $y$ slots, and retain the
least $I$. The script enumerates all $\binom{40}{6}=3838380$ multiset
indices and groups them by this equivalence, yielding 4237 classes. The
corresponding integer in `z.txt`, in order of increasing least index, is the
value of $T$.

This definition is invariant under permutations of the factors. Conjugating a
monomial complements all columns, so the functional takes real values on real
forms.

## Negative pairing

Every ordered tuple in the definition of $F$ occurs with coefficient
independent of its six row positions. Consequently $D^2F(x)[y,y]/30$
is obtained by replacing the last two factors of each ordered term by the
corresponding $w$ factors. Multiply by
$\sum_{j=0}^{63} z_j z_{63-j}=2\|x\|^2$. The script groups ordered sextic
tuples by sorted normalized columns $s$ as in the parent proof, with
multiplicity $64\cdot 6!/\prod_i m_i(s)!$. This is valid because all
column permutations and bit complements merely permute the 64 choices of
the new label $j$. For a sextic column $v_0,\ldots,v_5$, the octic
column becomes
$(v_0,v_1,v_2,v_4,v_3,b,1-b,v_5)$, where $b$ is the corresponding bit
of $j$. Direct integer summation yields
$$
 T\left(\frac{\|x\|^2 D^2F(x)[y,y]}{15}\right)
 =-47397992555692611734272.
$$

## Positivity on squares

A sum of real squares of bidegree $(6,2)$ must use polynomials of bidegree
$(3,1)$. To see this, compare lowest and highest homogeneous components first
in $x$ and then in $y$. In each comparison the extremal components occur as
sums of squares, so they cannot cancel.

Consider the matrix $T(m_a\overline{m_b})$ on ordered monomials
$m_a=z_{a_1}z_{a_2}z_{a_3}w_{a_4}$. It suffices to show this matrix is
positive semidefinite. For each bit, both four-row columns must have the
same weight for a nonzero entry, since conjugation complements the second
one. Thus the matrix splits by the six weights. Simultaneous complementation
of a column in both halves allows each weight to be taken in
$\{0,1,2\}$.

For weight 0 use the single column 0000. For weight 1 use the four unit
columns. For weight 2, the six columns are three pairs $c,\bar c$,
where $c$ is one of 0110, 1010, 1100. Change the coordinate basis in this
local six-dimensional space to the sums and differences of the two basis
vectors in each pair, divided by $\sqrt 2$. On the entire index space take
the tensor product of these local basis changes over the six bits.
Simultaneous complementation in each weight-2 position preserves the matrix,
so opposite signs never couple. Within the same sign, the two choices for
the first half give equal contributions after simultaneous complementation.
This cancels the factor $1/2$ from the two basis vectors. Equivalently,
keep $c$ in the first half and sum over both choices in the second half,
multiplying its flipped choice by the sign. This is the signed sum in
`block`.

Each bit now has one of four types, namely weight 2 with positive sign,
weight 2 with negative sign, weight 1, or weight 0. Permuting the six bits
gives equivalent blocks, so only $\binom{9}{6}=84$ types of block need
checking. Simultaneously permuting the first three slots within a half
merely permutes three $z$ factors. In the local basis this permutes the
first three states of every nontrivial type by the same permutation,
leaving all signs unchanged. Removing these duplicate rows and columns
gives blocks of order at most 715.

For each integer block $M$, the verifier chooses a positive integer $s$
and an integer matrix $L$, and computes the exact residual
$E=sM-LL^T$. It checks
$$
 E_{ii}>\sum_{j\ne i}|E_{ij}|\qquad\text{for every }i.
$$
Thus $E$ is positive definite by symmetric diagonal dominance, and so is
$M$. Duplicating rows with their corresponding columns preserves positive
semidefiniteness. This proves $T(|q|^2)\ge 0$ for every complex polynomial of
bidegree $(3,1)$. Together with the negative pairing this proves the claim.

For arithmetic safety, every witness value has magnitude below $10^{12}$.
The block entries and the inner sums in the pairing use at most 64 signed
terms. The outer pairing uses Python integers. The entries of $sM$ are
bounded by $2^{60}$. Squared row norms of $L$ are checked with Python
integers to be below $2^{61}$, so Cauchy-Schwarz bounds every partial sum
in the signed 64-bit matrix product by the same quantity. Before summation
the verifier checks that off-diagonal residual magnitudes are below $2^{50}$,
with fewer than 2048 entries per row. These bounds exclude signed 64-bit
overflow.

## All quadratic multipliers in x

For each bit position the transformation that multiplies $z_j$ by
$\mathrm i$ when that bit of $j$ is 0 and by $-\mathrm i$ when it is
1 preserves conjugacy and hence defines a real orthogonal map. It preserves
$F$ because each column has equal numbers of zeros and ones. The maps
that flip any subset of bits of all labels also preserve conjugacy and
$F$, by the orbit definition. Simultaneously applying each such map to
$x,y$ preserves $D^2F(x)[y,y]$.

Suppose $q(x)D^2F(x)[y,y]$ is SOS for a nonzero real quadratic form $q$.
Average this SOS over all powers of each of the six phase maps, then over
all bit flips. On the quadratic factor the phase averages kill every
monomial $z_jz_k$ unless the labels are complementary in every bit. The
bit flips permute the remaining complementary pairs transitively. Thus the
average is $\lambda\|x\|^2 D^2F(x)[y,y]$ for a real constant $\lambda$.
It is SOS, and it cannot vanish identically because it is an average of
nonnegative polynomials including the original nonzero polynomial. At
$x=y=e_0$, the second derivative is $30 F(e_0)=30\cdot20 C_0>0$.
Consequently $\lambda>0$, contrary to the certificate above.

## The multiplier in the direction variable

The second part of the verifier uses `zy.txt` to prove
$$
 \|y\|^2 D^2 F(x)[y,y]\quad\text{is not SOS}.
$$
Here the slot order is $x,x,y,y,x,x,y,y$, with four slots of each kind,
and $T'$ is defined exactly as $T$ using the corresponding permutation
groups. There are 9404 classes, and the extension of a sextic column is
$(v_0,v_1,v_4,b,v_2,v_3,v_5,1-b)$. This places the extra complementary
pair in the $y$ slots. The integer pairing is
$$
 T'\left(\frac{\|y\|^2 D^2F(x)[y,y]}{15}\right)
 = -47397974757032532486656.
$$

The degree comparison now requires positivity on squares of forms of
bidegree $(2,2)$. The same bitwise block reduction applies to the ordered
monomials $z_{a_1}z_{a_2}w_{a_3}w_{a_4}$. The only change to the block
calculation is the removal of repeated coordinates. Either or both of the two
$x$ slots and the two $y$ slots may be swapped within one half.

- On the weight-1 columns, each swap acts on the corresponding pair of states.
- For weight 2, swapping the two $x$ slots interchanges the first two
  representative columns 0110 and 1010, fixing 1100. Swapping the two $y$
  slots sends the first two columns to the complements of each other and
  fixes 1100. Consequently this latter swap introduces a minus sign on
  either of the first two states exactly in a weight-2 negative-sign position.
- Weight 0 is unchanged.

The total sign is the product over all six positions. If a row maps to its
own negative it vanishes and may be removed. All other rows are equal, up to
sign, to the least indexed row in their orbit. Duplicating rows and columns
with consistent signs preserves positive semidefiniteness. The script verifies
all 84 resulting integer blocks, now of order at most 1056.

## Consequence for every multiplier of degree at most two

Suppose a nonzero homogeneous quadratic polynomial $q(x,y)$ makes
$q(x,y)D^2F(x)[y,y]$ SOS. First average the SOS under $y\mapsto-y$,
so the mixed part of $q$ drops out. Next apply the phase averages and bit
flips described above, simultaneously in $x,y$. The resulting SOS is
$$
 (\lambda\|x\|^2+\mu\|y\|^2)D^2F(x)[y,y].
$$
It is nonzero because the original nonzero polynomial is one of the
nonnegative polynomials averaged. The terms of lowest and highest degree
in $y$ in an SOS are themselves SOS, by comparison of the lowest and
highest components of the squared polynomials. Thus each nonzero summand
of this displayed expression is SOS. Its coefficient must be positive by
evaluation at $x=y=e_0$, contradicting one of the two certificates.

For an inhomogeneous quadratic multiplier, the highest total degree
component of the putative SOS gives the same contradiction. A nonzero
linear multiplier is impossible by odd total degree. A nonzero constant
multiplier making the product SOS would still do so after multiplication
by $\|x\|^2$. Thus there is no nonzero polynomial multiplier of total
degree at most two in $x,y$ making this directional second derivative SOS.
