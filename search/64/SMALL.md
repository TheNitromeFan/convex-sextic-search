# Small supports that generate the entire lattice

Let $B=D^2F(x)[y,y]/(30\cdot10^{12})$ in the [original coordinates](NON_SOS.md), and $r(x)=\|x\|^2$. Let $U$ consist of the indices $0\le j<32$ with $z_j(x)\ne0$. Suppose the active signs generate the equal-parity lattice in [the classification](FINITE_SECTIONS.md). If $|U|\le8$, then
$$
 B(x,y)\ge (99/10^6) r(x)^2 r(y)\quad\text{for every }y.
$$

## Exhaustion

By the [basis exchange calculation](EXCHANGE.md), the support contains six signs of absolute determinant 32. We represent a complementary pair by its member in $0,\ldots,31$. Changing the member negates its sign vector. Bit flips move any one pair to label zero. For a six-set containing zero, subtract its all-ones row from the other rows, then expand in the last column. Its absolute sign determinant equals 32 times the absolute determinant of the five remaining binary rows on the first five bits.

The [verifier](verify_small.py) enumerates all $\binom{31}{5}$ choices, skipping images of previously seen sets. The image calculation permutes the six bits and chooses each pair in turn as the origin by exclusive OR. This gives exactly the normalized images because flipping all the bits is immaterial to complementary pairs. Retain the 39 classes with binary determinant $\pm1$. Add one unused pair to each representative in every possible way, again identifying normalized images. This covers the seven-pair case in 203 classes. Apply the same extension once more to the seven-pair representatives. This gives 678 classes of eight pairs. Each eight-set with a lattice basis occurs because deleting a label outside the basis leaves a seven-set containing that basis.

## Exact test for one support

Use $X=U\cup\{63-j:j\in U\}$ as the allowed base labels, listing $U$ first and then their complements in the corresponding order. Form rows $(a,b,c)$ representing $M_i=z_a z_b w_c$, with $a,b\in X$ in nondecreasing order in this listing and $c$ arbitrary. Group rows by the six counts of ones in their three slots. A row times the conjugate of another gives a balanced sextic term precisely when the counts agree. Complementing all labels sends each count $l$ to $3-l$. Keep the member of each complementary block pair whose last count is 0 or 1.

Within a block, order rows as in the verifier and use triangular entries $i\ge j$. The balanced ordered array consists of the two base labels of row $i$, the complementary base labels of row $j$, and the corresponding direction labels with the second complemented. Its key sorts the four base labels and two direction labels separately, identifying an array with its simultaneous complement. Put $f_i=1$ for a repeated base label in row $i$ and $f_i=2$ otherwise. The entry represents
$$
 2 f_i f_j(1+\mathbf1_{i\ne j})
$$
ordered arrays with this key. Indeed the leading two restores the discarded complementary block, each $f$ orders its base pair, and the last factor restores the upper triangle. These operations exhaust every ordered balanced array once by placing its slots in the indicated two rows. Let $N_k$ be the sum of these multiplicities at key $k$.

Take the target $P=B-10^{-4}r(x)^2r(y)$. Its coefficient at key $k$, expressed in real parts of the monomials, is
$$
 \frac{N_k}{24\cdot10^{12}}
 \bigl(24C_{\mathrm{class}(k)}-10^8 d_k\bigr),
$$
where $d_k$ vanishes unless the two direction slots are complementary and the base labels cancel in pairs. When they do, $d_k$ is one if the four base labels are distinct, and two otherwise. Indeed the symmetric radial coefficient averages the three matchings of four base slots with weight $1/8$. Exactly $d_k$ of the matchings cancel.

For each block the program seeks an integer matrix $L$ whose rows correspond to its monomials. The candidate sum is
$$
 Q=2^{-80}\sum_{\mathrm{blocks}}\sum_h\left|\sum_i L_{ih} M_i\right|^2 .
$$
Its coefficient at key $k$ is the sum of $2^{-80}(LL^\mathsf T)_{ij}(1+\mathbf1_{i\ne j})$ over triangular entries with this key. No further factors appear, since the integer matrices already include the scaling used in the search.

The verifier uses floating point only to propose $L$. It recomputes all products and coefficient differences by integer arithmetic. All six-label keys use at most 36 bits, $N_k\le 4!\,2!\,2=96$, and the directly tabulated $24C_i-10^8d_k$ fit in 64 bits. Matrix products and final comparisons use Python integers. The sum of absolute differences is checked below $10^{-6}$ in every case. On unit inputs the real parts have absolute value at most one and $Q\ge0$. This gives the claimed bound, including zero inputs by homogeneity.

Run `python -B -O verify_small.py` with NumPy. The numerical search for the factors takes place during verification. The acceptance test is independent of the quality of the numerical method. See the [six- and seven-coordinate run](small-replay.txt). Then run `python -B -O verify_eight.py` for the [eight-coordinate cases](verify_eight.py). The [eight-coordinate log](eight-replay.txt) lists the serial number, the orbit index, the residual and the eight labels per row. All 678 checks passed. The largest residual was below $10^{-8}$.
