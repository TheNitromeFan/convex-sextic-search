# Scalar and rotation bounds from two-dimensional restrictions

Let $f=F/10^{12}$ for the [specified sextic](NON_SOS.md), $T$ its symmetric six-linear polarization, $C(x)=D^2 f(x)/30$, $B(x,y)=T(x^4y^2)$ and $g(x)=C(x)x$. Take
$$
 L=0.0229759624,\qquad U=889863609913/6400000000000,\qquad M=0.003033.
$$
On unit vectors $L<f\le U$ by [the sharp minimum](MINIMUM.md) and [the sharp upper bound](SHARP.md). Put $\mu=\max(0,-\min B)$ with the minimum on unit pairs. By [the degree-ten estimate](TEN.md), $0\le\mu\le M$. All decimals are exact.

## Restrictions on the scalar value

For every unit pair with $b=B(x,y)\le0$ and $d=|\langle x,y\rangle|$,
$$
 f(x)>0.024977+0.016700d^2-0.94143 b.
$$
For a unit pair attaining a nonpositive global minimum,
$$
\begin{aligned}
 f(x)>{}&0.025568+0.041337d+0.020805d^2+0.003490d^3\\
        &+\mu(0.9834+1.8854d+0.1006d^2+0.0656d^3).
\end{aligned}
$$
These estimates apply without restrictions on support or symmetry.

Replace $y$ by $-y$ if needed so $\langle x,y\rangle=d$. For positive parameters $z,s,t$ put
$$
 q=8s-6s^2-1,\quad H=15t^4/(qz^4),\quad J=(2s-4s^2)z^5.
$$
Use the following two sets of parameters, both with $q,H,J>0$.

| Case | $z$ | $s$ | $t$ | $\nu$ | $\eta$ |
|---|---|---|---|---|---|
| Unrestricted | $1.24$ | $0.36$ | $0.24$ | $M$ | $0$ |
| Global minimum | $1.22$ | $0.33$ | $0.27$ | $\mu$ | $6t^5/(HJ)$ |

Write $a_j=T(x^{6-j}y^j)$ and let $\varepsilon$ be a sign with expectation $\eta\in[0,1]$. For $X=x+\varepsilon z y$ and $Y=x-\varepsilon sz y$ we have $B(X,Y)+\nu\|X\|^4\|Y\|^2\ge0$. The coefficient of $a_j$ in $B(X,Y)$ is the coefficient of $u^j$ in $(1+\varepsilon z u)^4(1-\varepsilon s z u)^2$. In particular the coefficients of $a_4,a_5$ are $-qz^4,-\varepsilon J$. The norm factor equals $(1+z^2+2\varepsilon z d)^2(1+s^2z^2-2\varepsilon szd)$.

In the unrestricted case use the strict inequality
$$
 L\,\mathbb E\|x+\varepsilon t y\|^6
 <\mathbb E f(x+\varepsilon t y)
   +H\mathbb E\big[B(X,Y)+\nu\|X\|^4\|Y\|^2\big].
$$
All odd $j$ disappear and the coefficient of $a_4$ cancels. Replace $a_6$ on the right by $U$, since its coefficient $t^6+Hs^2z^6$ is positive. Solve for $a_0$ by dividing by $1+H$. Rounding the coefficients of $1,d^2,-b$ down gives the first bound.

In the minimum case stationarity gives $T(x^3y^2v)=-\mu\langle x,v\rangle$ and $T(x^4yv)=-\mu\langle y,v\rangle$ for every $v$, by differentiating on each unit sphere and using homogeneity. Thus $a_1=a_3=-\mu d$ and $a_2=-\mu$. Use instead
$$
 L\|x+t y\|^6
 <f(x+t y)+H\mathbb E\big[B(X,Y)+\nu\|X\|^4\|Y\|^2\big].
$$
The sign average applies only to the bracket. This time both $a_4$ and $a_5$ cancel by the choices of $H,\eta$. Substitute the stationary values, use $a_6\le U$ and divide by $1+H$ as before. Rounding the coefficients of $1,d,d^2,d^3$ and their products with $\mu$ down gives the second bound.

## A uniform bound for the gradient

For any unit $x$ write $a=f(x)$. Then
$$
 \|g(x)-ax\| < \min\{0.69a,\ 0.64a+0.64\mu\}.
$$
Here is a small linear certificate. Take any unit $w\perp x$ and choose $r=0.69$ or $0.64$. Set
$$
 v=\frac{x-rw}{\sqrt{1+r^2}},\qquad e=\frac{rx+w}{\sqrt{1+r^2}} .
$$
These vectors are orthonormal. In the seven coordinates $p_j=T(v^{6-j}e^j)$ for $0\le j\le6$, the desired linear functional is
$$
 T((v+r e)^5 e)=(1+r^2)^{5/2}(ra+\langle g(x),w\rangle).
$$
Its coefficients are those of $u(1+r u)^5$. For each row in the next table write $X=Av+Be$ and $Y=Cv+De$ using its integer arguments in order. The row types are the following linear lower bounds.

* $L(A,B)$ uses $f(X)\ge L(A^2+B^2)^3$.
* $U(A,B)$ uses $-f(X)\ge-U(A^2+B^2)^3$.
* $P(A,B,C,D)$ uses $B(X,Y)\ge-\mu(A^2+B^2)^2(C^2+D^2)$, where $B(X,Y)$ denotes the curvature.

| $r=0.69$ | $r=0.64$ |
|---|---|
| $U(1,0)$ | $L(1,1)$ |
| $L(1,1)$ | $U(10,-1)$ |
| $U(-1,20)$ | $L(24,23)$ |
| $L(23,24)$ | $P(1,3,24,1)$ |
| $U(24,-1)$ | $U(-1,12)$ |
| $P(7,22,24,1)$ | $P(13,4,1,16)$ |
| $P(23,8,0,1)$ | $U(19,-2)$ |

The row coefficients are those of $(A+Bu)^6$, its negative, or $(A+Bu)^4(C+Du)^2$ respectively. Express the desired functional as a linear combination of the seven rows in its column. The [exact verifier](verify_binary.py) solves both systems and checks every weight is positive and each resulting polynomial has the required seven coefficients. Writing the resulting right side as $\alpha+\beta\mu$, the checks give $\beta<0$ in both cases. For $r=0.69$ they give $\alpha+\beta M>0.000047$. For $r=0.64$ they give $\alpha>0.00060$ and $|\beta|<1.574$. Since $1.574-0.00060/M<0.64(1+r^2)^{5/2}$, this implies $\alpha+\beta\mu>-0.64(1+r^2)^{5/2}\mu$ throughout the interval. Taking $w$ opposite the tangential component of $g$ proves the gradient bound, with the zero component immediate.

## Consequences for the rotation spaces

Let $W_v$ be the span of the six bit-rotation directions $J_i v$ of [REVERSE.md](REVERSE.md). For unit $x$ and a unit eigenvector $y$ of $C(x)$ with eigenvalue $\lambda\le0$,
$$
 \operatorname{dist}(x,W_x+W_y)>0.8230,\qquad
 \operatorname{dist}(x,\mathbb R y+W_y)>0.8230.
$$
If $\lambda$ is a nonpositive global minimum of $B$, both lower bounds increase to $0.8422$. In this last case, if $\lambda=0$, the $0.8422$ estimate also holds for the sum $\mathbb R y+W_x+W_y$.

Indeed $\langle g(x),y\rangle=\lambda\langle x,y\rangle$ and $\langle g(x),Jx\rangle=0$ for every linear combination $J$ of the bit generators. Differentiating gradient equivariance gives $Jg(x)=5C(x)Jx$, hence $\langle g(x),Jy\rangle=5\lambda\langle x,Jy\rangle$. For either space $V$ let $u$ be the projection of $x$ on $V$, and $p=\|u\|$. These identities give $\langle g(x),u\rangle\le\lambda p^2$, with the second space using $y\perp W_y$. When $\lambda=0$ the same is true for the combined space. For $p>0$, subtracting $ax$ and using $\|u-p^2 x\|=p\sqrt{1-p^2}$ gives
$$
 (a-\lambda)p\le\|g(x)-ax\|\sqrt{1-p^2}.
$$
The first gradient bound yields $\sqrt{1-p^2}>1/\sqrt{1+0.69^2}$. When $\lambda=-\mu$ the second bound yields $\sqrt{1-p^2}>1/\sqrt{1+0.64^2}$. This proves the claims.

Run `python -B -O verify_binary.py` with Python 3.8 or later for the rational calculations here. The three input estimates are certified separately in the linked proofs. The exclusions leave the global sign of $B$ unresolved.


