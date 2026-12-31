# One or two active complex coordinates in the direction

For the [specified sextic](NON_SOS.md) write $B(x,y)=D^2F(x)[y,y]/(30\cdot10^{12})$. Let $x,y$ be unit real vectors. A direction coordinate means one of $w_j=y_j+\mathrm i y_{32+j}$ with $0\le j<32$. Two independent indices are assigned the smaller Hamming distance between their two pairs of complementary six-bit labels. Distance zero denotes just one coordinate.

| Direction distance type | Lower bound for $10^6 B$ if supported there | Strict lower bound for the squared mass outside those coordinates at a nonpositive minimizing pair, in millionths |
|---:|---:|---:|
| 0 | 1999 | 14377 |
| 1 | 1499 | 10780 |
| 2 | 299 | 2150 |
| 3 | 999 | 7180 |

The first bound in each row holds for all unit bases. By flipping and permuting bits, the allowed direction indices have representatives $0$ and $2^d-1$ for type $d$. For $d=0$ these are the same. Use [the cubic square construction](SMALL.md) with all 64 labels allowed in the base slots and just the indicated labels and their complements in the direction slots. For a target margin of $a$ millionths, replace the radial factor $10^8$ in that proof by $a\cdot10^6$. The [verifier](verify_two.py) uses $a=2000,1500,300,1000$ respectively. The sum of absolute differences in the coefficients is checked below one millionth using integer arithmetic. This proves the first column of bounds.

For the last column suppose $(x,y)$ minimizes $B$ with $m\le0$. Write $C=D^2F(x)/(30\cdot10^{12})$. Then $Cy=my$ and $C\preceq U I$ by [the sharp upper bound](SHARP.md). Let $s$ be the squared mass of $y$ outside the indicated coordinate subspace. If $s=1$ the claim is immediate. Otherwise let $v$ be the normalized projection into it. Since $|\langle v,y\rangle|^2=1-s$, decomposing $v$ along $y$ and its orthogonal complement gives
$$
 (a-1)/10^6\le v^\mathsf T C v\le (1-s)m+sU\le sU.
$$
The verifier checks that $U$ times each entry in the last column is strictly smaller than the corresponding entry in the middle column.

Run `python -B -O verify_two.py` with NumPy. See the [recorded run](two-replay.txt).
