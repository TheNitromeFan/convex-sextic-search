# An angle-dependent upper bound on the Hessian

Let $f=F/10^{12}$ for the [specified sextic](NON_SOS.md), $C(x)=D^2f(x)/30$ and $B(x,y)=y^\mathsf T C(x)y$. Put $r=\|x\|^2$, $s=\|y\|^2$, $d=x^\mathsf T y$, and
$$
 U=\frac{889863609913}{6400000000000},\qquad A=\frac1{20}.
$$
For every real pair,
$$
 \boxed{\ B(x,y)\le A r^2s+(U-A)r d^2.\ }
$$
In particular for unit $x$, at most one eigenvalue of $C(x)$ exceeds $1/20$, since the bound holds on the whole orthogonal complement of $x$. The coefficient at parallel unit vectors is attained by the [scalar maximizer](SHARP.md). The proof does not assert optimality of $A$.

## The 177 coefficients

Use four base labels and two direction labels in that order. For each balanced column, complement it if it begins with 1 and use its rank among the ten columns starting with 0. Sort the six ranks and identify lists under permutations of the four base slots and two direction slots separately. This gives 177 classes. Their ordered sizes $N_k$ count each list of multiplicities $m_i$ with weight $64\cdot 6!/\prod_i m_i!$, restoring bit flips and column order. Use as the polynomial of a class its mean monomial in the complex labels. Complementing all bits conjugates a monomial, so the means are real.

For a representative array of class $k$ let $c$ be its integer coefficient from the 27 classes of the original sextic. Count the twelve ways to select two distinct ordered base slots $i,j$. Only keep a choice if the remaining two base slots are complementary. Of the kept choices let $R_k$ count the ones where $i,j$ are complementary and the direction labels are complementary. Let $S_k$ count the ones where $i$ complements the first direction label and $j$ complements the second.

The coefficient of the class mean in $Ar^2s+(U-A)rd^2-B$ is
$$
 N_k\left(\frac{A R_k+(U-A) S_k}{96}-\frac{c}{10^{12}}\right).
$$
Indeed each of the products of three inner products carries a factor $1/8$ from conjugate labels. Averaging over the twelve choices gives the factor $1/96$ and symmetrizes the slots. These pairings produce only balanced terms. The formula for $B$ follows by polarization of the ordered sextic.

## Gram matrices

Consider rows $z_i z_j w_l$, where $z$ and $w$ are the complex coordinates of $x$ and $y$. In a row times a conjugated row, the six labels are balanced if the two rows have equal column sums. Normalize such sums by permutations and flips of bits so the first $k$ sums are one and the remaining sums zero. For each of these $k$ bits a letter in $\{0,1,2\}$ specifies which slot in a row carries the one. Keep the lexicographically first of a word and the word swapping letters zero and one. Those words give the same monomial because both slots are base labels. Use the resulting $(3^k+1)/2$ monomials as a column $v_k$.

The [certificate](tilt.json.gz) supplies $D>0$ and seven symmetric integer matrices $G_k$. If $\mathcal A$ averages over all bit permutations and flips acting on both arguments, the identity checked is
$$
 Ar^2s+(U-A)rd^2-B(x,y)
 =D^{-1}\sum_{k=0}^6\mathcal A(v_k^*G_k v_k).
$$
The average of each product of row monomials is precisely its class mean, since slot permutations do not change that product. To assign the class of an entry, combine each column of one word with the complemented column of the other, then order the two base slots of each word first and the two direction slots last. Add the integer matrix entry once per ordered pair of words. All orbit weights are already in $G_k$. The verifier matches all 177 sums exactly to the target multiplied by $D$.

Each $G_k$ kills the constant vector. Delete its last row and column to obtain $H$. For nonempty $H$, the verifier uses a numerical factorization only to propose integers $W$, then checks that $2^{92} H-D WW^\mathsf T$ has strictly positive diagonal exceeding the sums of the absolute off-diagonal entries in the corresponding rows. The check uses unbounded integers. This proves $H\succ0$. Subtracting the last coordinate from all coordinates of a vector preserves the quadratic form of $G_k$, proving $G_k\succeq0$ including the order-one case. This establishes the inequality.

## Distance of a hypothetical minimum from a positive subspace

Suppose a unit pair $x,y$ realizes the global minimum $m\le0$. Let $E$ be any nonzero real subspace such that $B(u,y)\ge h>0$ for every unit $u\in E$, and let $\rho=\operatorname{dist}(x,E)^2$. Then
$$
 \rho\ \ge\ \min\{1/4,\ h/(2(U+A))\}.
$$
Only $0<\rho<1/4$ needs proof. The normalized orthogonal projection of $x$ on $E$ can be written as $x\cos t+v\sin t$ with $v\perp x$ unit and $\sin^2 t=\rho$.

For $p(t)=B(x\cos t+v\sin t,y)$ there exists a symmetric two-by-two matrix $Q$ such that
$$
 p(t)-m=\sin^2t\;(\cos t,\sin t)Q(\cos t,\sin t)^\mathsf T .
$$
Indeed homogenize the left side as a binary quartic by replacing $m$ with $m(\cos^2 t+\sin^2 t)^2$. The pure cosine term vanishes at the minimum and the term linear in sine vanishes by stationarity. The matrix $Q$ is positive semidefinite by global minimality and continuity.

Evaluate at $t=\pi/4,-\pi/4$. The two inputs are orthonormal. The new upper bound and Bessel's inequality give
$$
 2m+\tfrac12\operatorname{tr}Q
 =p(\pi/4)+p(-\pi/4)
 \le 2A+(U-A)\le U+A .
$$
The largest eigenvalue of $Q$ is at most its trace. At the projection,
$$
 h\le p(t)\le m+\rho\,\operatorname{tr}Q
 \le 2(U+A)\rho+(1-4\rho)m\le 2(U+A)\rho .
$$
In particular $h=9/10^6$ implies $\rho>23/10^6$, and $h=99/10^6$ implies $\rho>261/10^6$.

## Projection onto nonpositive eigenvectors

For unit $x$ set $a=f(x)$ and let $P$ be the spectral projector of $C(x)$ for eigenvalues at most zero. If $Px\ne0$, put $y=Px/\|Px\|$, $d=x^\mathsf T y$ and $b=B(x,y)\le0$. Since $P$ commutes with $C(x)$, one has $x^\mathsf T C(x)y=bd$. Apply Cauchy–Schwarz to $x,y$ for the positive semidefinite matrix $AI+(U-A)xx^\mathsf T-C(x)$. This gives
$$
 (U-b)^2d^2\le(U-a)(A-b+(U-A)d^2).
$$
Since $a>0$ by [scalar positivity](POSITIVE.md), the denominator below is positive. We obtain an additional estimate to use with the [angle bound](ANGLE.md),
$$
 \|Px\|^2\le\frac{(U-a)(A-b)}{(U-b)^2-(U-a)(U-A)} .
$$

Run `python -B -O verify_tilt.py` with NumPy, [exact.py](exact.py), [data.py](data.py) and [the certificate](tilt.json.gz) in this directory. See the [verifier](verify_tilt.py) and [replay](tilt-replay.txt).

The optional [counting audit](audit_tilt.py) expands the two inner product expressions directly from three independent labels. It fixes the first bit in each column by complementing if needed, then restores the 64 orientations and the factor 1/8. It also counts all ordered pairs of cubic words before the row reductions. Run `python -B -O audit_tilt.py` to compare all of these counts class by class.
