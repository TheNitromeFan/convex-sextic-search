# A 32-dimensional family supported by one relation between bits

For the [64-variable sextic](NON_SOS.md), write $B(x,y)=D^2F(x)[y,y]/(30\cdot10^{12})$.

**Theorem.** Suppose two distinct bits $p,q$ are equal on every label in the support of $z(x)$, or are different on every such label. Then for every $y$,
$$
 B(x,y)\ge\frac{9}{10^6}\|x\|^4\|y\|^2.
$$
Consequently no nonpositive minimum on the unit spheres has a base point of this type.

## 1. Reducing the directions

Flipping a bit and permuting bits are symmetries, so suppose the two last bits agree. Split the directions into the equal-bit and different-bit sectors. Since the four base slots have equal counts of ones in those bits, so do the remaining two slots of any balanced ordered term. If one direction label has different bits there, the other must have the reversed unequal bits. Thus the cross term vanishes. The different-bit sector has the stronger lower bound $478/10^6$ by [the opposite-sector calculation](TANGENT.md).

We prove the equal-bit bound using the degree-ten certificate [align10.npz](align10.npz). Identify each allowed label with its first five bits. Use the 32 complex coordinates $Z_i,W_i$ of $x,y$ in this sector, with $Z_{31-i}=\overline{Z_i}$ and the analogous relation for $W$. Put $r=\frac12\sum_i |Z_i|^2=\|x\|^2$ and $s=\frac12\sum_i|W_i|^2=\|y\|^2$. The coefficient of the ordered sextic with four base and two direction slots is $C_j/10^{12}$ if all five columns are balanced. Obtain its class $j$ by duplicating the fifth column, as the original sixth bit equals the fifth. All other coefficients vanish.

## 2. Exact expansion of the target

The target is
$$
 J=r^2 B(x,y)-\frac{10}{10^6}r^4s .
$$
Use ordered arrays with eight $Z$ and two $W$ rows on five bits. A balanced column now contains five ones. The group permits independent bit flips, permutations of the first four bits, and separate permutations of the eight and the two rows. Group by these symmetries and let $E_i$ be the mean monomial in a class of size $N_i$. Such a mean is real by total complementation.

To encode an ordered array, flip the first direction label to zero by bitwise exclusive OR with that label. Sort the base labels, obtaining a list $X$ of length eight. Let $b$ be the other direction label after normalization. At this stage the choices within a class are precisely the first-four-bit permutations of $(X,b)$ and of $(X\mathbin{\mathrm{xor}} b,b)$, sorting the first component each time. The second possibility normalizes the other direction slot first.

The [verifier](verify_align.py) reads 32,712 representatives, checks balance, and builds this list of up to 48 distinct encodings per representative. The [C++ helper](align.cpp) checks that no encoding belongs to two different representatives. Each distinct encoding accounts for
$$
 32\cdot 8!/\prod_j m_j!
$$
ordered arrays, where $m_j$ are the multiplicities of the labels of $X$. Indeed one chooses the original first direction label and then orders the base slots. This gives $N_i$. The sum is checked to equal $\binom{10}{5}^5=252^5$, so all balanced arrays are covered.

For $r^2 B$, select two disjoint unordered pairs among the eight base slots, with no order on the two pairs. There are 210 choices. Retain a choice when both pairs have complementary labels, then take the original $C_j$ of the four remaining base labels and the two direction labels as described above. Sum the retained values and divide by $4\cdot210\cdot10^{12}$. This is the symmetrized ordered coefficient, since the two inserted complementary pairs have weight $1/4$.

For $r^4s$, require $b=31$ and $m_j=m_{31-j}$ for every $j$. Otherwise the coefficient is zero. Of the 105 perfect matchings on eight base slots, precisely $\prod_{j<16}m_j!$ match complementary labels under those conditions. Divide this count by $32\cdot105$ for the ordered coefficient. The verifier checks that all ordered coefficients for $r^4s$ sum to $16^5$. Multiplying each ordered coefficient by $N_i$ gives its coefficient in the class means.


## 3. An exact nonnegative polynomial

Each of the 110 blocks in the archive provides an array of five-label rows, a sparse integer matrix $U$ with these rows, and a square integer matrix $L$ of size $d$, the column count of $U$. A five-label row $(i,j,k,\ell,p)$ stands for the monomial
$$
 Z_i Z_j Z_k Z_\ell W_p .
$$
Write $m$ for the vector of row monomials and $v=U^\mathsf{T}m$. The sparse representation lists the row indices and values column by column. The verifier checks all dimensions, indices and labels. It also verifies that in any fixed bit every row in a block has the same count of ones. Hence every product of a row with a conjugated row is balanced.

Take the entrywise floor in
$$
 G=\left\lfloor LL^\mathsf{T}/2^{26}\right\rfloor+dI_d .
$$
This matrix is positive semidefinite. Indeed $LL^\mathsf{T}/2^{26}$ is positive semidefinite, and its difference from the entrywise floor is symmetric with entries in $[0,1)$, so its operator norm is at most $d$. The sum $S$ of the group averages of
$$
 2^{-114}\,v^*Gv
$$
over all blocks is thus nonnegative on the real input space.

The verifier computes the coefficients of $S$ in the class means. A product between two row monomials uses the first row and the bitwise complement of the second row, representing conjugation. As exchanging them just conjugates this term and total bit flip preserves each class, use the lower triangle of $G$ and count its off-diagonal entries twice. The resulting products of matrix entries and sparse coefficients are added to their classes. No assumption that the matrices form a complete basis or arise from any particular solver is needed.

## 4. Error bound and integer arithmetic

Write $J-S=\sum_i \delta_i E_i$. In the ordered coefficient array every entry of class $i$ may be set to $\delta_i/N_i$. The sum of squared absolute values of *all* ordered products with eight base and two direction slots, even including unbalanced products, equals
$$
 \left(\sum_j|Z_j|^2\right)^8\left(\sum_j|W_j|^2\right)^2
 =2^{10}r^8s^2 .
$$
By Cauchy–Schwarz,
$$
 |J-S|\le 32\,r^4s\sqrt{\sum_i\delta_i^2/N_i}.
$$
The verifier checks $1024\sum_i\delta_i^2/N_i<10^{-12}$ by rational arithmetic. The displayed residual factor is below $8.5\cdot10^{-9}$. The claimed lower bound follows by adding the target margin and dividing by $r^2$ for nonzero $x$. At zero it is automatic.

For the Gram computation split $L=2^{21}A+D$ by Euclidean division. With $C'=AD^\mathsf{T}+DA^\mathsf{T}$ the exact floor is
$$
 2^{16}AA^\mathsf{T}+\lfloor C'/32\rfloor+
 \left\lfloor\frac{2^{21}(C'\bmod32)+DD^\mathsf{T}}{2^{26}}\right\rfloor.
$$
All these operations use signed 64-bit integers. The checks $d\le1500$ and $-2^{38}\le L_{ij}<2^{38}$ imply $|A_{ij}|\le2^{17}$ and $0\le D_{ij}<2^{21}$. Thus even absolute partial sums are bounded by $1500\cdot2^{50}$ for the scaled first product, $3000\cdot2^{38}$ for the cross terms before division, and $1500\cdot2^{42}$ for the final matrix product. The original sextic sums use at most 210 coefficients each of modulus below $10^{10}$. The C++ helper uses signed 128-bit arithmetic with overflow checks for products and accumulation. The final coefficient comparisons use Python integers and fractions. Only the printed residual is approximate.

Run `python -B -O verify_align.py` with NumPy, a 64-bit C++17 compiler named `g++` supporting 128-bit integers, and the files `align.cpp`, `align10.npz`, `product_verify.py` and `data.py`. The different-bit sector also requires the check in [TANGENT.md](TANGENT.md).


