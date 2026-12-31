# A 64-variable sextic candidate

**Status.** A negative moment certificate proves this sextic is not a sum of squares.
Its convexity remains open. The local minimization script tests for violations and
cannot prove convexity.

## Definition

Use real variables $x_0,\ldots,x_{63}$. For $0\le j<32$ put
$$
 z_j=x_j+\mathrm{i}x_{j+32}, \qquad z_{63-j}=x_j-\mathrm{i}x_{j+32}.
$$
The 64 forms $z_j$ are a basis over $\mathbb C$ of the complexified space of
linear forms.

Write the six integers of an **ordered** tuple
$v=(v_1,\ldots,v_6)\in\{0,\ldots,63\}^6$ as rows in a six-by-six binary array.
Include $v$ only when each bit column contains exactly three ones. Such a tuple
is called balanced.

For a balanced tuple define an index $i(v)$ as follows.

1. Complement each column whose first bit is 1. Assign each column its zero-based
   lexicographic rank among the ten six-bit columns beginning with 0 and having
   three ones. Sort the resulting six ranks in increasing order, allowing ties.
2. Repeat step 1 for every permutation of the six rows. Use the lexicographically
   least sorted list as the representative of the tuple.
3. List the distinct representatives in lexicographic order, using all balanced
   tuples. There are 27. Let $i(v)$ be the zero-based position of this tuple's
   representative.

With the integer array C in `data.py` define
$$
 F(x)=\sum_{v\ \text{balanced}} C_{i(v)}\,z_{v_1}\cdots z_{v_6}.
$$
All ordered tuples are counted, including all permutations of each monomial.
Complementing every bit changes each label $j$ to $63-j$, giving the complex
conjugate of the monomial with the same coefficient. Hence $F$ is a real
homogeneous sextic.

## A certificate that F is not a sum of squares

Use the integer array Y in `data.py` to define a complex linear functional on
sextics by
$$
 L(z_{v_1}\cdots z_{v_6}) =
 \begin{cases} Y_{i(v)} & v\ \text{balanced},\\
 0 & \text{otherwise}.
 \end{cases}
$$
The change to $z$ is invertible and the rule is independent of row order, so
this specifies a functional on a monomial basis. The rule is conjugation invariant
on monomials, so the functional takes real values on real forms.

For a sorted list $s$ of six ranks, let $m_j(s)$ be the multiplicity of rank
$j$. Each such list describes precisely
$$
 2^6 \frac{6!}{\prod_{j=0}^9 m_j(s)!}
$$
ordered tuples before taking the quotient by row permutations. This counts
independent complement choices and distinct column orders. The verifier groups
the $\binom{15}{6}=5005$ lists by representative and sums these counts in
each class to obtain $N_i$. The total is $20^6$, as it must be for six
independently balanced columns. Exact integer arithmetic gives
$$
 L(F)=\sum_{i=0}^{26} N_i C_iY_i = -925751038691450475520.
$$

It remains to prove that $L$ is nonnegative on squares of real homogeneous
cubics. Use the matrix with entries $L(m_u\overline{m_v})$, where
$m_u=z_{u_1}z_{u_2}z_{u_3}$ for an ordered triple of labels $u$. Repeated
cubic monomials cause no difficulty. For each triple, record the six column sums
in its three-row binary array. A matrix entry vanishes unless the two triples have
equal column sums in every position. Indeed, conjugating the second triple
complements each of its bits, and the combined column must have three ones.
The matrix therefore splits into blocks indexed by six numbers in
$\{0,1,2,3\}$.

The values within a block are invariant under simultaneous column permutations
and independent column complements applied to the two triples. Thus, up to
reindexing, it suffices to treat the seven blocks with $k$ column sums equal to
1 and the remaining $6-k$ equal to 0, for $k=0,\ldots,6$. A triple is
specified by a word $a\in\{0,1,2\}^k$, the position of the unique one in each of
the first $k$ columns. To compute the entry for words $a,b$, the combined
array has first $k$ columns
$(e_{a_j},\mathbf{1}-e_{b_j})$ and remaining columns $(000111)^T$, using
zero-based three-dimensional unit vectors.

Permuting the three letters of a word simply permutes factors of the cubic.
Consequently each word may be replaced by the word that names letters in order
of first appearance. The resulting seven reduced matrices have orders
$1,1,2,5,14,41,122$. Duplicating rows and corresponding columns preserves
positive semidefiniteness.

The verifier checks positive definiteness of each reduced matrix by integer
elimination. At pivot $p$, it replaces each upper-triangular trailing entry
$a_{ij}$ by $(p a_{ij}-a_{ki}a_{kj})/d$, where $k$ is the pivot index
and $d$ is the preceding pivot, initially 1. Each division is checked to be
exact. All pivots are strictly positive. Each update gives a positive multiple
of the Schur complement, proving positive definiteness by induction.

This establishes $L(|q|^2)\ge 0$ for each complex homogeneous cubic $q$,
in particular $L(q^2)\ge 0$ for real cubics. A sum of squares equal to a
homogeneous sextic must use only homogeneous cubics, since the lowest and
highest nonzero degrees in a sum of real squares are twice the lowest and
highest degrees in the summands. The negative value $L(F)$ proves the claim.

## Running the checks

The command `python -O exact.py` uses only the Python standard library and
`data.py`. It verifies the non-SOS claim with integer arithmetic.

The separate command `python probe.py 180 --seed 127` requires NumPy, SciPy
and a C++17 compiler named `g++`, with MinGW on Windows. It compiles `tc.cpp`
into a temporary shared library. It then uses dense and structured starting
points for numerical local minimizations of
$$
 \frac{D^2 F(x)[y,y]}{48\cdot 10^{12}},\qquad
 \|x\|=\|y\|=1.
$$
The kernel stores 50,304 monomial representatives after combining repeated
terms and conjugate pairs. It extracts the coefficient of $t^2$ from
$F(x+ty)$, which is half the directional second derivative. It also
differentiates this coefficient to supply the local optimizer with gradients.
The script checks the class counts and tests the derivative implementation
at fixed inputs. The search is for a counterexample to convexity. Positive
sampled minima do not provide a lower bound for the global minimum.
