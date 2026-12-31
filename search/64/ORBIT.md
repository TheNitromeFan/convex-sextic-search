# No nonpositive global minimum in the radial and rotation directions

Write $f=F/10^{12}$ for the [specified sextic](NON_SOS.md), let $T$ be its symmetric six-linear polarization and put
$$
 C(x)=D^2 f(x)/30,\qquad B(x,y)=y^\mathsf T C(x)y=T(x^4,y^2).
$$
Repeated arguments here are indicated by exponents. Define $J_i$ on the complex labels by multiplication by $\mathrm i(-1)^{j_i}$ at label $j$. These are real skew-symmetric operators because the speed changes sign on conjugate labels. Every real linear combination $J$ of the six operators generates orthogonal transformations $e^{tJ}$ preserving $f$. This follows term by term from the balance of the six columns.

**Theorem.** If $m=\min_{\|x\|=\|y\|=1} B(x,y)\le0$, every pair attaining $m$ satisfies
$$
 y\notin \operatorname{span}_{\mathbb R}\{x,J_1x,\ldots,J_6x\}.
$$
This rules out such a pair as a global minimizer. The assertion alone does not bound the curvature of every pair in the indicated span.

## A stationarity identity

Take a minimizing pair and abbreviate $C=C(x)$. Then $C-mI\succeq0$, $Cy=my$ and
$$
 T(x^3,y^2,v)=m\langle x,v\rangle
$$
for all $v$. The last equation follows by stationarity in the base, using homogeneity to compute the multiplier. Invariance gives $\langle Cx,Jx\rangle=0$ and
$$
 4T(x^3,Jx,y,v)=\langle (JC-CJ)y,v\rangle
               =-\langle(C-mI)Jy,v\rangle .
$$
Indeed $C(e^{tJ}x)=e^{tJ}C(x)e^{-tJ}$ and one differentiates at zero.

Suppose $y=a x+Jx$. Pair $Cy=my$ with $x$ to get $a(f(x)-m)=0$. By [strict positivity](POSITIVE.md), $a=0$. Thus $Jx=y$ and the two stationarity identities give
$$
 (C-mI)Jy=-4m x.
$$
Taking the inner product with $Jy$ gives $4m$ on the right, since $\langle x,Jy\rangle=-\|y\|^2=-1$. The left is nonnegative, excluding $m<0$.

## The zero case

If $m=0$, homogeneity gives a positive semidefinite Hessian everywhere, so $f$ is convex. Since $Cy=0$ and $y=Jx$, differentiating $\nabla f(e^{tJ}x)=e^{tJ}\nabla f(x)$ gives
$$
 J\nabla f(x)=30 C Jx=0.
$$
Take $z=e^{tJ}x\ne x$ with small $t$, possible because $Jx\ne0$. Then $f(z)=f(x)$ and $\langle\nabla f(x),z-x\rangle=0$. The supporting affine function at $x$ and convexity along the segment force $f$ to equal $f(x)$ everywhere on $[x,z]$. The polynomial $f(x+s(z-x))$ would be constant, but its leading coefficient is $f(z-x)>0$. This contradiction finishes the proof.

The only input requiring a computational certificate here is scalar positivity, checked by [verify_positive.py](verify_positive.py).
