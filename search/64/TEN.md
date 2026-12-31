# Global curvature bound from the degree-ten polynomial

For the [specified 64-variable sextic](NON_SOS.md), write $B=D^2F(x)[y,y]/(30\cdot10^{12})$, $r=\|x\|^2$, $s=\|y\|^2$. We prove
$$
 B > -0.003033\quad (r=s=1).
$$
There are no assumptions on the supports, relative angle or stationarity. This is a bound on the negative part. It does not decide the sign.

Run the following command from this directory with NumPy, 64-bit Python and a C++17 compiler named `g++`.

~~~sh
python -B -O tencheck.py ten.bin.gz 46 .003032 .003033 1
~~~

The [verifier](tencheck.py) uses the [certificate](ten.bin.gz) and the routines in [obstruction](obstruction/OBSTRUCTION.md). See the [recorded run](ten-replay.txt). The earlier obstruction concerns the unshifted product. We use a positive radial correction.

## Target

Set $\rho=0.003032$. Expand
$$
 T=r^2 B+\rho r^4 s
$$
as a sum over ordered arrays of eight base labels and two direction labels. A column is balanced when it has five ones. For each balanced array let $a$ be its coefficient per ordered array after averaging over the order of base and direction rows, and all bit permutations and flips. Other coefficients vanish. Write $w$ for the direction coordinates in the complex basis of the definition.

For a four-element subset $u$ of the eight base positions let $h(u)$ count the three possible pairings that join complementary labels in both pairs. Put $v=u^c$ within the eight positions. The coefficient of $r^2$ on $u$ is $h(u)/12$ because $r=\tfrac12\sum_j z_j z_{63-j}$ and we average over three pairings. The second derivative normalized by 30 replaces two sextic slots by direction slots. Thus
$$
 a=\frac1{70}\sum_{|u|=4}\left[
  \frac{h(u) C_{i(v,w,w)}}{12\cdot10^{12}}
  +\rho\frac{h(u) h(v)\,\delta_w}{288}
 \right],
$$
where $\delta_w$ tests that the two direction labels are complementary. The first term only needs the original six-row class when $h(u)>0$, in which case the remaining columns are balanced. The second denominator is $12^2\cdot2$. The script counts the 114,937 classes, checks the total $252^6$ and checks the separate coefficient sums at constant complex coordinates.

## A nonnegative comparison polynomial

In sector $(k,l)$ use distinct monomials $m_i$ of four base labels and one direction label with column sums two in the first $k$ positions, one in the next $l$ and zero elsewhere. Write $p_i$ for the number of orderings of the four base labels. There are
$$
 b_{kl}=64\frac{6!}{k!\,l!\,(6-k-l)!}
$$
equivalent column sums, allowing complementary sums. The certificate gives real symmetric integer matrices $K^{kl}$. Form
$$
 S=2^{-46}\sum_{k+l\le6} b_{kl}\,\mathbb E_\sigma
 \sum_{i,j} p_i p_j K^{kl}_{ij}\,m_i(\sigma x,\sigma y)\overline{m_j(\sigma x,\sigma y)} .
$$
Here $\sigma$ is uniform over bit flips and permutations. Each sector matrix is positive definite by the checks below. Thus $S\ge0$.

The decompressed file contains little-endian signed 64-bit integers. Loop by increasing $k$ then $l$, using the order of the stabilizer groups of monomial orbits returned by `rows`. For each lower-triangular pair of such groups, the order is first representative, second representative, then double coset by least permutation index. These are the entries $K_{ij}(g)$ from Section 4 of the [group calculation](obstruction/OBSTRUCTION.md), with no diagonal shift. Check transpose and inversion on diagonal blocks. Other blocks use transposed entries. The same group calculation proves positivity for any such kernel. It applies to $K$ before the diagonal scaling by $p_i$.

Within each sector $G=S_k\times S_l$ permutes labels. For irreducible orthogonal representations $\pi$ of $G$ the script checks matrices
$$
 \left[\sum_{g\in G} K_{ij}(g)
   \langle u_{ia},\pi(g)u_{jb}\rangle\right]_{ia,jb}
$$
using integer Specht module coefficients. Orthogonality and the checked dimension count give a basis on the distinct monomials as proved in the group calculation. All 130 nonempty reduced matrices pass, the largest of order 1,182. Each kernel entry has absolute value at most $2\cdot10^{12}$. Section 5 there gives the integer size bounds and strict diagonal dominance check after subtracting an integer Gram matrix. No numerical rank or eigenvalue test is used as a proof.

## Error bound

Write $N_\alpha$ for each ordered class count. In the expansion of $S$ each conjugated monomial has complementary labels. Summing weights without $K$ or $2^{-46}$ gives exactly $N_\alpha$, since each ordered balanced array arises from the two ordered halves with equal sums before conjugation. For orbit representatives $i,j$ with stabilizers $H_i,H_j$ and double coset of size $h$, the count is
$$
 b_{kl}\,p_i p_j \frac{|G|}{|H_i|}\frac{|G|}{|H_j|}\frac h{|G|}.
$$
The last factor is the probability of that double coset under independent uniform orbit choices. Count both orders for off-diagonal groups. Weighting these counts by $K_{ij}(g)$ gives the integer total $c_\alpha$. Symmetry averaging and commutation of factors distribute this total uniformly over the ordered class.

On the unit spheres the sum of squared absolute monomials over all ordered arrays, even unbalanced ones, is $(\sum|z_i|^2)^8(\sum|w_i|^2)^2=2^{10}$. Therefore Cauchy–Schwarz gives
$$
 |T-S|^2 \le 32^2\sum_\alpha
 \frac{(N_\alpha a_\alpha-2^{-46}c_\alpha)^2}{N_\alpha}<10^{-12}.
$$
The final inequality uses exact integers, rounding each quotient upward after squaring and clearing a common denominator. Thus $B=T-\rho\ge -|T-S|-\rho>-0.003033$.

