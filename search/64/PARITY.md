# A 32-dimensional family of base points supported on one parity

Use the [integer sextic](NON_SOS.md) and $B(x,y)=D^2F(x)[y,y]/(30\cdot10^{12})$. Suppose all labels $j$ for which $z_j(x)\ne0$ have the same Hamming-weight parity. Then
$$
 B(x,y)\ge \frac{9}{10^6}\|x\|^4\|y\|^2
 \qquad\text{for all }y.
$$

## Separating the direction sectors

Each of the two parities defines a real 32-dimensional subspace because complementation on six bits preserves parity. Flipping one bit in both arguments preserves $B$ and exchanges the subspaces. It therefore suffices to consider an even base. The directional Hessian uses four base labels and two direction labels. Every contributing array has $6\cdot3=18$ ones in total, so the two direction labels have the same parity. Their two sectors give orthogonal summands and no cross term.

Represent a base label by its first five bits $j$, writing $\pi(j)$ for their binary sum modulo two. Its sixth bit is $\pi(j)$. In direction sector $\epsilon\in\{0,1\}$ use the same five-bit indexing and sixth bit $\pi(j)\mathbin{\mathrm{xor}}\epsilon$. The complex coordinates $Z_j,W_j$ obey the ordinary five-bit conjugation rule, since $\pi(31-j)=1-\pi(j)$. The squared norms are
$$
 r=\frac12\sum_{j=0}^{31}|Z_j|^2,\qquad s=\frac12\sum_{j=0}^{31}|W_j|^2 .
$$

## Integer certificates

The certificates for [even directions](parity0.npz) and [odd directions](parity1.npz) use the degree-ten construction of [ALIGNED.md](ALIGNED.md). We specify the change in coefficients here.

First take the five balanced columns $v_0,\ldots,v_4$ of the ordered sextic, with four base slots followed by two direction slots. Normalize each column by complementing it if its first entry is one. The sixth normalized column is
$$
 v_5=v_0\mathbin{\mathrm{xor}}v_1\mathbin{\mathrm{xor}}v_2
 \mathbin{\mathrm{xor}}v_3\mathbin{\mathrm{xor}}v_4
 \mathbin{\mathrm{xor}}(0,0,0,0,\epsilon,\epsilon).
$$
Indeed complementing any of the first five columns just complements the resulting sixth column. This formula has first entry zero after the normalization. If $v_5$ is unbalanced, the term contributes zero. Otherwise use $C_i/10^{12}$ for the original six-column class $i$. The class and its coefficient are invariant under all five-bit flips and permutations of the first four bits. Each flip on five-bit labels also flips the sixth ambient bit, which preserves parity in both sectors.

The [verifier](verify_parity.py) and [integer helper](parity.cpp) perform the following steps separately for each sector.

* Use 32,712 classes of balanced ten-row arrays on five bits, as in [ALIGNED.md](ALIGNED.md). For the coefficients of $r^2 B$ average over the 210 possible choices of two disjoint complementary pairs among the eight base slots. For each successful choice the remaining four base and two direction slots use the sixth-column rule above. Each term has the factor $1/(4\cdot210\cdot10^{12})$ multiplying its integer coefficient. Subtract $(10/10^6)r^4s$ using the unchanged radial expansion.
* Form the nonnegative polynomial $S$ from the matrices of the indicated sector. Each block contributes a group average of $2^{-114}v^*Gv$, with the compressed monomial vector $v$ given by its sparse integer matrix and $G=\lfloor LL^\mathsf{T}/2^{26}\rfloor+dI_d$ for the stored $d$-row matrix $L$. Any number of these blocks may be added, since each contribution is nonnegative. The same-label-count check, integer bounds and guarded products are as in the aligned verifier.
* For class-mean discrepancies $\delta_i$ and ordered counts $N_i$, check $1024\sum_i\delta_i^2/N_i<10^{-12}$ using exact fractions. This bounds the absolute residual by $10^{-6}r^4s$ by Cauchy–Schwarz on the ordered products. No assumption of independent phases is required.

This gives the stated lower bound in each direction sector by division by $r^2$ when $r>0$. The zero case is immediate, and adding the two bounds proves the result.

Run `python -B -O verify_parity.py` with 64-bit Python, NumPy, a C++17 compiler named `g++` supporting 128-bit integers, the two archives, `parity.cpp`, `product_verify.py` and `data.py` in the verifier directory.
