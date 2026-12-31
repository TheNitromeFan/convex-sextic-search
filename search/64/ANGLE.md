# A necessary angle bound for negative curvature

Let $F$ be the previous [64-variable sextic](NON_SOS.md). Use
$f=10^{-12}F$, $M(x)=D^2 f(x)/30$,
$B(x,y)=y^\mathsf T M(x)y$ and $D(x,y)=Df(x)[y]/6=x^\mathsf T M(x)y$.
The last identity is Euler's identity. Write $r=x^\mathsf T x$,
$s=y^\mathsf T y$ and $d=x^\mathsf T y$. Set
$$
t=0.15,\quad a=23.7116623414060,\quad b=25.1916125733624,
\quad T=t+10^{-6}.
$$
These decimals are exact rationals.

**Theorem.** For each unit $x$, let $P$ be the orthogonal projector
onto the sum of eigenspaces of $M(x)$ with eigenvalues $\le0$. Then
$$
\|Px\|^2 \le T = 0.150001.
$$
In particular, if the global minimum of $B$ on the unit spheres is
nonpositive, any minimizing pair has $|x^\mathsf T y|<0.388$.

## Polynomial inequality

The [integer verifier](verify_co.py) proves, for all $x,y$,
$$
 T r^3 s -r^2d^2+a\,r B(x,y)+b\,d D(x,y) \ge 0.
$$
Its target before adding the error allowance is
$J=t r^3 s-r^2d^2+a\,r B+b\,dD$. Use the slot order
$z,z,z,w,z,z,z,w$ of the [octic bound](LOWER.md).
The contribution $rB$ uses precisely that proof's placement of the
extra complementary pair. For $dD$ the original six-bit column $v$
becomes
$$
(v_0,v_1,v_2,i,v_3,v_4,1-i,v_5),\qquad i\in\{0,1\}.
$$
This multiplies the derivative, represented with the last original slot
as direction, by $\frac12\sum w_j z_{63-j}=d$.
Each ordered array carries $C_i/(2\cdot10^{12})$ before applying $a$ or
$b$, where the index on $C$ denotes the class of the original sextic
array. For $r^3s$ the last four entries are the complements of the first
four. For $r^2d^2$ interchange the final two entries, producing two
base-direction pairs. Each contributes weight $1/16$ before applying the
scalar coefficients.

The file [correlation.json.gz](correlation.json.gz) encodes $10^6 t$,
$10^{13}a$, $10^{13}b$ and 84 integer matrices in the sum-of-squares
construction of [LOWER.md](LOWER.md). The verifier expands the same
nonnegative bit-averaged polynomial $S$ with these matrices and checks
that the sum of the absolute coefficients of $J-S$ in the class means is
below $10^{-6}$. Splitting each matrix as $L=2^{24}A+E$ with entries of
$E$ between $0$ and $2^{24}-1$, the checked bound $|L_{ij}|<2^{50}$
implies $|A_{ij}|\le2^{26}$. At most 715 terms enter each dot product.
Hence $AA^\mathsf T$ has partial sums bounded by $715\cdot2^{52}<2^{62}$,
and the two cross terms together are bounded by $1430\cdot2^{50}<2^{61}$.
The remaining arithmetic uses Python integers and fractions. Since each
class mean is at most one in modulus for unit inputs, the allowance
$10^{-6}r^3 s$ suffices by homogeneity. Run `python -B -O verify_co.py`
with NumPy, `product_verify.py` and `data.py` from the same directory.

## Using the spectral projector

If $Px\ne0$, choose $y=Px/\|Px\|$ and put $d=\|Px\|$. Then
$D(x,y)=dB(x,y)$ since the subspace and its orthogonal complement
are invariant under $M(x)$. Thus
$$
0\le T-d^2+(a+bd^2)B(x,y)\le T-d^2
$$
as $a,b>0$ and $B(x,y)\le0$. The result follows, including the trivial
case $Px=0$. For a fixed $x$, every direction attaining a nonpositive
minimum on the sphere lies in the range of $P$. Cauchy–Schwarz then gives
the stated angle bound. For an individual unit eigenvector of negative
eigenvalue $\lambda$, the sharper bound is
$d^2\le (T+a\lambda)/(1-b\lambda)$.

The argument does not exclude nonpositive eigenvalues on the remaining
range of angles.

