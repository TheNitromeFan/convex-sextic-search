# Two relations among the six bits

Use the [64-variable sextic](NON_SOS.md) and write $B(x,y)=D^2F(x)[y,y]/(30\cdot10^{12})$. For each of the six bit positions, record its value on every label $j$ in the support $\{j:z_j\ne0\}$. Identify two such columns if they are identical or complementary.

**Theorem.** If the six columns have at most four distinct classes, then for every $y$,
$$
 B(x,y)\ \ge\ \frac{499}{10^6}\|x\|^4\|y\|^2.
$$
This covers every base vector supported on at most three complementary pairs of labels. Indeed, picking one label per pair determines the entire column by complementation. Binary columns of length at most three have at most four classes modulo complementation. The theorem also covers vectors with more than three pairs.

## Form of the restricted Hessian

By bit permutations and flips, the support lies among labels of one of the following two shapes, listed from the least significant bit. The four symbols $a,b,c,d$ are arbitrary bits.
$$
 (a,b,c,d,d,d),\qquad (a,b,c,d,d,c).
$$
To see this, choose three positions from any class of size at least three, or choose two disjoint pairs if every class has size at most two. Flip bits as needed to replace each selected relation by equality. Both shapes give 16-dimensional real subspaces, because complementation preserves the set of 16 labels. Denote the base coordinates on these labels by $Z_j$ for $0\le j<16$, with $Z_{15-j}=\overline{Z_j}$ and $r(Z)=\frac12\sum|Z_j|^2=\|x\|^2$.

For the direction split the labels into four disjoint sectors by replacing the fifth and sixth bits of the indicated shape by their exclusive OR with $e,f$, respectively, where $(e,f)\in\{0,1\}^2$. Each sector is closed under complementation. There are no mixed terms between different sectors. In each pair of bit positions equal on the base support, the counts of ones from the four base slots coincide. Balance therefore requires equal counts from the two direction slots too. If one direction label has unequal bits at those positions, the other must have the reversed unequal bits. If the first has equal bits, the second must have equal bits. Consequently both direction labels have the same sector. Denote the coordinates in a single sector by $W_j$ with $W_{15-j}=\overline{W_j}$.

For the first shape, all of $(e,f)=(1,0),(0,1),(1,1)$ give equivalent tests. In each such sector exactly one of the last three bits differs from the other two. Permute these three positions to put the exceptional bit last. The permutation fixes all base labels and preserves the norm of the direction. Thus only two cases are needed for the first shape and four for the second.

## The six exact tests

Take an ordered array of six rows on four bits, with four base rows and two direction rows. Its four columns must be balanced. After complementing columns beginning with one, call the columns $v_0,v_1,v_2,v_3$. Put $T_e(v)=(v_0,v_1,v_2,v_3,v_4\mathbin{\mathrm{xor}}e,v_5\mathbin{\mathrm{xor}}e)$ when $v$ here denotes a single six-entry column. Append the two columns $T_e(v_3),T_f(v_k)$ using the following list in order,
$$
 (k,e,f)=(3,0,0),(3,0,1),(2,0,0),(2,0,1),(2,1,0),(2,1,1).
$$
If either appended column fails balance the contribution is zero. Otherwise the coefficient of the ordered array is $C_i/10^{12}$ for the original class $i$ of the six columns. Indeed, the four base rows and last two direction rows in this extension are precisely their ambient labels. Complementing a column commutes with toggling the two direction bits. The Hessian divided by 30 uses any two designated rows as the direction rows by permutation symmetry.

For each test let $B_j$ be the resulting polynomial. The integer verifier checks
$$
 J_j=r(Z)B_j-\frac{1}{2000}r(Z)^3r(W).
$$
It forms its coefficients in the basis of class averages of balanced eight-row monomials on four bits, in the row order $Z,Z,Z,W,Z,Z,Z,W$. There are 1098 classes for the six base-row permutations, the two direction-row permutations, independent bit flips, and interchanging the **first two bits only**. The final two bits stay distinguished. For the ordered counts, each normalized four-column list with first two columns sorted contributes 16 arrangements if those two agree, 32 otherwise. In $r(Z)B_j$ the complementary pair filling slots 5 and 6 (numbered from zero) has weight $1/2$. The radial term has the last four slots complementary to the first four with weight $1/16$ before multiplying by $-1/2000$.

## Nonnegative polynomial and residual

The [one-bit proof](PRODUCT.md) constructs a nonnegative polynomial from integer matrices by averaging squared moduli. Here use four bits and average over the flips and the permutation of just the first two bits. Include all 160 types $t$ with entries in $\{0,1,2,3\}$ and $t_0\le t_1$, leaving $t_2,t_3$ unrestricted. For each type use the same four-row representative arrays $A$ as in that proof, with a column for each of the four bits. In particular columns of types 0 and 1 have two ones in the three base rows and zero in the direction row, type 2 has a single one, and type 3 is all zero. Simultaneous permutations of the three base rows give equivalent representatives.

Writing $M(A)=Z_{a_0}Z_{a_1}Z_{a_2}W_{a_3}$ for its row labels, $D=\{i:t_i<2\}$, and $A^E$ for complementing the columns in $E$, define
$$
 U_A=2^{-|D|/2}\sum_{E\subseteq D}(-1)^{|\{i\in E:t_i=1\}|}M(A^E).
$$
For matrix $L$ at type $t$, sum the group averages of $2^{-88}|\sum_A L_{Ah}U_A|^2$ over columns $h$ and then sum over types. In expanding the averages, only the symmetric difference of the two complemented subsets matters, cancelling the factor $2^{-|D|}$. Conjugating the second row block complements its labels. The verifier uses Python integers for the Gram products and accumulated coefficients, and rational arithmetic for the residual. The sum of the absolute differences from $J_j$ in the class averages is below $10^{-6}$ for every test. Each class average has modulus at most one on the unit spheres. This proves the claimed lower bound in each sector; adding the orthogonal sectors and applying homogeneity proves the theorem.

Run `python -B -O verify_ties.py` with NumPy and the six `tie*.json.gz` archives and `data.py` alongside the verifier. This does not settle the cases with five or six column classes.
