# Why the restriction does not give a smaller non-SOS sextic

Write $p=F|_E$ in the 16 real coordinates of the [curvature proof](PROOF.md). The proof there shows that $p$ is convex. The two computations in [restriction.py](restriction.py) establish distinct statements.

1. $p$ is a sum of squares of real cubics.
2. The directional Hessian of $p$ is not a sum of squares in its two arguments. Thus $p$ is not SOS-convex.

The second statement concerns the Hessian on $E\times E$. No unrestricted convexity conclusion follows.

## The form itself

Use the same variables $Z_i$, counts $g_i$ and finite symmetries as in the curvature proof. Use rows $v=Z_i Z_j Z_k$, $i\le j\le k$, with weights $m=g_ig_jg_k\,6/\prod n_a!$ where the $n_a$ are multiplicities. Group rows by the two total weights. A flip maps a total $t$ to $9-t$. A representative thus has $0\le a\le b\le4$. Its orbit size $\mu$ equals 4 when $a=b$ and 8 otherwise.

Take the 15 integer matrices in [scalar.json](scalar.json). Each defines a nonnegative sum of squares of cubics by averaging $2^{-80}\|A^\mathsf T v\|^2$ over flips and interchange, where $v$ now denotes the column of rows of that block. A complex absolute square is the sum of the squares of its real and imaginary parts. Denote the sum over all 15 blocks by $S$.

Expand the following identity in averaged monomial classes as in the curvature proof.
$$
 p/10^{12}=S+\|x\|^6/1000+\sum_\alpha e_\alpha E_\alpha .
$$
In this case the full weighted diagonal is $8\|x\|^6$. This accounts for the divisor 8000 in the code. Write $d_\alpha=\sum\mu m_i m_j$ over all representative block entries with class $\alpha$, including both orders.

To see that the residual can be absorbed **as squares**, take all blocks, including those equivalent under symmetries, and scale their rows by $\sqrt{m_i}$. On each pair of scaled rows in the same block assign the real symmetric matrix entry
$$
 B_{ij}=\frac{e_\alpha\sqrt{m_i m_j}}{d_\alpha}.
$$
Other entries are zero. This Gram matrix represents the residual exactly. Indeed its coefficients before averaging add to $e_\alpha$ on each class, and the construction is invariant. Its squared Frobenius norm is $\sum_\alpha e_\alpha^2/d_\alpha$. The verifier checks that this norm squared is strictly smaller than $1/8000^2$. Therefore $B+I/8000$ is positive definite by the operator norm bound. It accounts for both the residual and $\|x\|^6/1000$. This proves the first assertion.

## The Hessian of the restriction

For the second check, introduce $W_i$ satisfying the same conjugation rule as $Z_i$. Labels are ordinary independent complex coordinates on complexification of the real space. For monomials of bidegree $(4,2)$ sort the four base labels and the two direction labels separately, and use the least tuple under the same flips and interchange. If the two total weights of all six labels are not both 9, assign the value zero. Otherwise assign the integer from the array named Z in [scalar.json](scalar.json), ordered by lexicographic class representative. This defines a real functional because simultaneous complementation is conjugation. All balanced monomials occur among products of the rows below and their conjugates by splitting the base labels two and two and the direction labels one and one.

An SOS decomposition would have summands of bidegree $(2,1)$ before squaring, by comparing the highest and lowest degrees in each set of variables. Use rows $Z_i Z_j W_k$ with $i\le j$. Products of one row with the conjugate of another have functional value zero unless the two total weights agree between the rows. The same weight symmetries reduce the test to 15 matrices. The verifier checks positive definiteness of every representative by integer elimination with positive pivots. Thus the functional is nonnegative on every square of bidegree $(2,1)$ forms.

The coefficient of $t^2$ in $p(x+ty)$ is $D^2p(x)[y,y]/2$. The script enumerates the 15 choices of its two direction slots for each sextic term, and the functional evaluates to
$$
 -1725100184550566640.
$$
This proves strict separation. See the [replay](restriction_log.txt) and [negative control](audit_log.txt).

