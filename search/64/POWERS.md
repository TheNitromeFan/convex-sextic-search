# Why taking complex roots of the base does not yield an SOS proof

Let $B=D^2F(x)[y,y]/(30\cdot10^{12})$ for [this sextic](NON_SOS.md).
For each of the 32 independent complex coordinates put
$$
 z_j=v_j^{d_j},\qquad z_{63-j}=\overline{v_j}^{\,d_j},
 \qquad 0\le j<32 ,
$$
where each $d_j$ is a positive integer. The $v_j$ have independent real and imaginary parts and the direction $y$ remains a free real vector. The substitution is onto, so it preserves the question of nonnegativity.

**Result.** For every such choice of exponents the resulting real polynomial fails to be a sum of squares. The proof below uses a linear functional on a torus. This functional does not give a real pair with negative curvature.

## One Fourier test covers every choice of exponents

Suppose there is an SOS. Give the two real parts of each complex variable (its real and imaginary coordinates) weight $1/d_j$. Give the direction variables weight zero in this grading. Every nonzero summand before squaring must have weight two. Indeed, the highest and lowest weighted components in a sum of real squares cannot cancel, since at each extreme they form a sum of squares. The same argument in the direction grading gives degree one in $y$.

Restrict to $|v_j|=1$ for all $j$. A summand now has Fourier modes $v^n$ with integral $n$ satisfying $\sum_j |n_j|/d_j\le 2$, and its coefficients are linear in $y$. Write the square as a squared modulus. Averaging over independent choices of the roots keeps $B$ unchanged and separates each summand into squared moduli by the residues $n_j\bmod d_j$. Within one residue group write
$$
 n_j/d_j=f_j+k_j,\qquad -1/2\le f_j\le1/2,\qquad k_j\in\mathbb Z
$$
using one fixed choice for ties. The common phase $\prod_j v_j^{d_j f_j}$ drops from the squared modulus, so the remaining modes are $z^k$. Averaging also under simultaneous negation of all $z_j$ separates these groups by the parity of $\sum k_j$, since $B$ has degree four in the base.

For a nonempty group, $\|f\|_1\le \|f+k\|_1\le 2$. If $\|f\|_1<2$ then $\|k\|_1<4$. If $\|f\|_1=2$, every $k_j$ must give a nearest integer choice, so the support lies in at most four coordinates where $|f_j|=1/2$. For four ties the choices are corners of a unit four-dimensional cube. Translate all $k$ in the group by subtracting a corner of the opposite parity. Every resulting distance is odd and at most three. This translation preserves squared moduli. With at most three ties no translation is needed.

We have therefore reduced to groups of uniform parity at distances at most three. In an even group multiply all terms by $z_0$ to reach odd distances at most three. Replace negative powers by conjugates and pad degree one to degree three using $z_0z_{63}=1$. Thus an SOS would give, on the torus $|z_j|=1$, an identity
$$
 B(x,y)=\sum_\ell |P_\ell(z,w)|^2
$$
in which each $P_\ell$ is cubic in the 64 labels $z$ and linear in the direction labels $w$. The latter span all linear forms in $y$ over $\mathbb C$.

## The exact functional

Use eight slots in order $z,z,z,w,z,z,z,w$. A column lists the bits in these slots at one of the six bit positions. Assign zero to every monomial with an unbalanced column, that is, a column with a number of ones different from four. For balanced arrays, use the 4,237 classes from [the octic expansion](LOWER.md). The equivalences are permutations of the six base slots and two direction slots separately, permutations of the bit columns, and complementing any whole column. The file [powers.json.gz](powers.json.gz) supplies a representative and an integer value $Z$ for each class. Each representative consists of six indices into the lexicographically ordered list of balanced columns beginning in zero, indexed from zero.

In a base slot pair with complementary labels the product equals one. The [verifier](power_verify.py) checks that replacing any such pair by **any** of the 32 pairs preserves $Z$. It suffices to do this on the representatives because the symmetries permute both slot pairs and the set of replacements. Unbalanced monomials remain unbalanced under replacement. This proves consistency on the torus, since equality of two base Fourier monomials means their labels agree after cancellation and reordering. The direction labels are independent as polynomial variables over $\mathbb C$ by the invertible complex change of coordinates. Extend the assignment complex linearly. Conjugation preserves the assigned values by simultaneous complementation of all columns.

Let $Y$ be integration over independent uniform phases in all 32 base coordinates and, independently, all 32 direction coordinates. Its entries are one when every label pair cancels separately in each species, and zero otherwise. Set
$$
 s=60000,\qquad \Lambda=Z+6sY.
$$
On padding the four base factors of $B$ by one complementary pair, direct integer summation gives
$$
 \Lambda(10^{12} B)=-249104598624870738944 .
$$
The verifier counts all $20^6$ ordered terms. A multiset of six normalized columns of multiplicities $m_i$ has weight $64\cdot 6!/\prod_i m_i!$. A fixed padded pair is valid since the result is independent of the inserted pair.

## Positivity on all the required squares

Index a matrix $G_Z$ by **ordered** monomials $M=z_a z_b z_c w_d$ and put $Z(M\overline{M'})$ in its entries. In each column of a row record its charge, the number of zeros minus the number of ones. The two rows must have the same six charges for a nonzero entry. Flipping bits and permuting columns identifies blocks whose charges have the same multiset of absolute values.

Take all charges nonnegative. A charge four column is all zero. A charge two column has a single one. A charge zero column has two ones and can be written uniquely as a representative with last bit zero or its complement. In each such column transform these two choices to their normalized sum and difference. This is an orthogonal basis change. Invariance under complementing that whole column forces entries between sums and differences to vanish. Denote the sum and difference choices by types 0 and 1, and charges two and four by types 2 and 3. Permuting columns reduces verification to the 84 nondecreasing lists of six types, covering the full ordered matrix.

For one list, let $D$ be the type 0 and 1 positions and let $A$ record the representative columns. The transformed row is
$$
 U_A=2^{-|D|/2}\sum_{E\subseteq D}(-1)^{\#\{j\in E:t_j=1\}}M(A^E)
$$
where $A^E$ complements columns in $E$. In $Z(U_A\overline{U_{A'}})$ only the symmetric difference of the two subsets matters. The $2^{|D|}$ repetitions cancel the normalization. For each difference $E$ use the columns of $A$ followed by the complemented columns of $A'$ except in $E$, with the displayed sign.

Permuting the three base slots gives identical rows. The script retains one per orbit and calls the resulting matrix $K$. It proves $K+sI\succ0$ for each list. Restoring repetitions replaces $K$ by $P K P^\mathsf T$ where $P$ duplicates each row at most six times. Thus $G_Z\succeq-6sI$ after undoing all orthogonal basis changes.

In the original ordered basis, $G_Y$ has an all-ones block for every group with the same base frequency and same direction label, and has zeros between different groups. Its nonzero eigenvalues are positive integers. The cancellation check shows that $G_Z$ vanishes on $\ker G_Y$, spanned by differences of identical functions on the torus. On its orthogonal complement $G_Y\succeq I$. Consequently $G_\Lambda\succeq0$, contradicting the negative value on $B$ if the asserted SOS existed.

## Arithmetic audit

Run `python -B -O power_verify.py` with NumPy. For $A=K+sI$ the verifier proposes an integer factor $L$ by numerical Cholesky and rounding. It accepts only if $2^{21}A-LL^\mathsf T$ has positive diagonal strictly dominating each absolute off-diagonal row sum. Each $K$ entry adds at most 64 signed integers of absolute value below $2^{28}$. The scaled $A$ entries have magnitude below $2^{56}$. The code checks the squared row norms of $L$ with Python integers to be below $2^{60}$. Cauchy–Schwarz then bounds even the absolute partial sums for its matrix product by $2^{60}$. Off-diagonal residuals are checked below $2^{52}$ before summing at most 715 terms in signed 64-bit arithmetic. The final pairing uses arbitrary precision integers.
