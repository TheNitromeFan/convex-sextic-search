# A positive local minimum for the 64-variable sextic

This is a local result. It gives no lower bound on the global minimum. The
integer data in [center.json](center.json) refine the pair of
[witness.py](witness.py). The exact test
is [local64.py](local64.py). Run it with 64-bit Python and NumPy.

Use $B=D^2 F(x)[y,y]/(30\cdot10^{12})$, $R=\|x\|^4\|y\|^2$, and let $T$
be the symmetric real six-linear polarization of $F/10^{12}$. Thus
$B(x,y)=T(x,x,x,x,y,y)$. The center is $p=(U,V)/D$, with
$a=U^\top U$, $b=V^\top V$, and $\beta=B(p)/R(p)$. We will show that
$B$ on the two unit spheres has a local minimum with value in
$[\beta-2\cdot10^{-20},\beta]$.

## Integer derivatives

Write $K=30\cdot10^{12}D^4$. The verifier computes
$N=K\nabla^2 B(p)$. In each ordered sextic term put two slots aside for
derivatives and multiply the remaining four complex entries of $U+tV$.
Equivalently, process the sorted term with its permutation multiplicity,
take all 15 unordered pairs of derivative slots and add both orientations.
For each pair, pull the complex bilinear coefficient back to real
coordinates. If the two linear entries are $x_i+e\,\mathrm i x_{i+32}$
and $x_j+f\,\mathrm i x_{j+32}$ and the coefficient is $c+\mathrm i d$,
the four real coefficients are $c,-fd,-ed,-efc$. Conjugate terms cancel
the imaginary part. Summation gives the Hessian of $F$ at $U+tV$. Twice
its coefficient matrices of degrees $2,1,0$ respectively are the $xx,xy,yy$
blocks of $N$. Indeed the coefficients have factors $30\binom4j$,
and the corresponding derivatives of $B$ have factors $12,8,2$.

Let $t_0=V^\top N_{yy}V$. Then
$$
\beta=\frac{t_0}{60\cdot 10^{12}a^2b}.
$$
Define $G=B-\beta R$. By the separate Euler identities, its gradient
at $p$ is
$$
\frac1{DK}
\left(\tfrac12 N_{xy}V-\frac{2t_0}a U,\quad
N_{yy}V-\frac{t_0}b V\right).
$$
The verifier checks its norm is below $10^{-12}$.

## Restrict to a transverse affine space

There are eight infinitesimal symmetries of $B/R$ used here. Two are
independent scalings of the base and direction, and the others rotate
the complex labels $z_j,w_j$ simultaneously at angular speed
$(-1)^{j_i}$ for bit $i$, preserving the balanced sextic. Let $Z$ have
as its rows the eight infinitesimal vectors at $(U,V)$. Work on the
affine space $p+\ker Z$. Restricted to its tangent space the Hessian
of $G$ at $p$ has quadratic form given by
$$
C=\frac1K\left(N-t_0\operatorname{diag}(2 I/a,I/b)\right).
$$
The other terms in the Hessian of the radial factor vanish because
the two radial vectors are normal to the slice.

The verifier checks $ZZ^\top/D^2>10^{-5}I$ by exact fraction-free
elimination. It also checks
$C+Z^\top Z/D^2>10^{-3}I$. For this test a numerical Cholesky factor
is rounded to a rational matrix with denominator $2^{37}$. The exact
remainder after subtracting its Gram matrix and $10^{-3}I$ is strictly
diagonally dominant with positive diagonal. Thus the restricted Hessian
has lower bound $10^{-3}$ independently of the numerical factorization.

## The boundary and the symmetry directions

The operator bound $|T(v_1,\ldots,v_6)|\le40\prod_j\|v_j\|$ follows
by flattening the ordered array of coefficients into triples versus
triples. For each fixed triple each column admits at most three choices
for the other triple. The real symmetric coefficient matrix has every
absolute row sum bounded by $3^6\max_i|C_i|/10^{12}$. The change to
complex labels has norm $\sqrt2$, contributing a factor $8$. The
verifier checks the resulting bound. The product of three real inner
products representing $R$ has multilinear norm at most one.

Each of the two central vectors has norm between $0.999$ and $1.001$.
For an increment $h$ of norm $r\le10^{-8}$, the terms of order three
and higher in $G(p+h)$ are therefore bounded in modulus by
$$
41\sum_{j=3}^6\binom6j 1.001^{6-j}r^j\le1000r^3.
$$
On the slice $G(p+h)\ge-10^{-12}r+0.0005r^2-1000r^3$. This is strictly
positive at $r=10^{-8}$. At the center $G(p)=0$, so $B/R$ attains a
minimum in the interior of this slice ball. Everywhere in the ball
$R>0.99$ and $G\ge-10^{-20}$, giving the asserted interval.

At every point in this ball the eight infinitesimal vectors still
span a complement to the slice. In fact, their row matrix differs from
$Z/D$ in Frobenius norm by at most $\sqrt8\,10^{-8}$, and
$\|Z/D\|_F<4$. Multiplication against $Z^\top/D$ therefore changes
the central Gram matrix by operator norm less than $10^{-5}$. The
inverse function theorem applied to the eight group parameters and
the affine slice shows that the interior minimum is a local minimum
in the full space. Normalize the two vectors separately to transfer
the conclusion to the product of unit spheres.
