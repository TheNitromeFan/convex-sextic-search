# Separation of the base from rotation directions

Let $f=F/10^{12}$ for the [specified sextic](NON_SOS.md), $C(x)=D^2f(x)/30$, and $B(x,y)=y^\mathsf T C(x)y$. Let $J_i$ multiply label $j$ by $\mathrm i(-1)^{\operatorname{bit}_i(j)}$ in complex coordinates. These are real skew-symmetric operators. For $J$ in their real span, $e^{tJ}$ preserves $f$ by column balance. Write $W_v=\operatorname{span}_{\mathbb R}\{J_i v:1\le i\le6\}$.

Suppose unit vectors $x,y$ attain the global minimum $m\le0$ of $B$ on the two unit spheres. Then
$$
 \operatorname{dist}(x,W_x+W_y)>0.71,\qquad
 \operatorname{dist}(x,\mathbb R y+W_y)>0.71 .
$$
When $m=0$, the same holds for $\mathbb R y+W_x+W_y$. These estimates concern the base $x$. The [other separation result](SEPARATION.md) concerns the direction $y$.

For the first estimate one can replace $W_y$ by the sum of $W_v$ over the entire $m$-eigenspace of $C(x)$. At $m=0$ the estimate also holds after adding this whole eigenspace. Even when $x$ is arbitrary, both original distances exceed $0.63$ for each unit eigenvector $y$ of $C(x)$ with eigenvalue at most zero.

## Identities and a trigonometric bound

Use the scalar estimates $L<f(x)\le U$ on the unit sphere, with
$$
 L=0.017847,\qquad U=889863609913/6400000000000 .
$$
The lower value follows by subtracting the exact residual in [POSITIVE.md](POSITIVE.md) from $0.019143088889$. The upper value is in [SHARP.md](SHARP.md).

In this section take any unit $x$ and let $m\le0$ be any eigenvalue of $C(x)$ with unit eigenvector $y$. Put $a=f(x)$, $g=\nabla f(x)/6=C(x)x$ and $d=\langle x,y\rangle$. Then $\langle g,y\rangle=md$. Invariance gives $\langle g,Jx\rangle=0$. Differentiating gradient equivariance along $e^{tJ}x$ gives $Jg=5C(x)Jx$. Hence
$$
 \langle g,Jy\rangle=5m\langle x,Jy\rangle .
$$

Here is a bound using only these identities and the scalar range. For every unit $v\perp x$, the trigonometric polynomial $p(t)=f(x\cos t+v\sin t)$ has degree at most six, takes values in $[L,U]$ and satisfies $p(0)=a$. We claim
$$
 |p'(0)|\le 6\sqrt{(a-L)(U-a)} .
$$
If this fails, reverse $v$ if necessary so that $p'(0)$ is positive. Choose a sinusoid $q(t)=(L+U)/2+R\cos(6t+\phi)$ with $R$ slightly larger than $(U-L)/2$, $q(0)=a$ and $0<q'(0)<p'(0)$. This is possible by the formula $q'(0)=6\sqrt{R^2-(a-(L+U)/2)^2}$. At the twelve successive extrema of $q$ on the circle, $p-q$ has alternating strict signs. Each of the twelve intervening arcs has a zero. On the increasing arc of $q$ containing zero, $p-q$ crosses zero with positive slope at zero, although its endpoint signs go from positive to negative. That arc therefore contains at least three zeros. This exceeds twelve, the maximum for a nonzero trigonometric polynomial of degree six, as seen by multiplying by $e^{6\mathrm i t}$ and counting roots in $e^{\mathrm i t}$. Thus
$$
 \|g-a x\|^2\le (a-L)(U-a).
$$

For either space $V$ in the theorem set $u=\operatorname{proj}_V x$ and $s=\|u\|^2$. For $V=W_x+W_y$ we have $\langle g,u\rangle=5ms$. For $V=\mathbb R y+W_y$ we have $\langle g,u\rangle=m d^2+5m(s-d^2)\le ms$ since $y\perp W_y$. Taking $k=5m$ and $k=m$ respectively, apply Cauchy–Schwarz to $g-a x$ and $u-sx$. It gives
$$
 (a-k)^2s\le (a-L)(U-a)(1-s),\qquad
 \sqrt s\le\frac{U-L}{U+L-2k}.
$$
For the second inequality use $(U-k)(a-L)+(L-k)(U-a)=(U-L)(a-k)$ and the arithmetic-geometric mean inequality. These bounds retain the dependence on $a,m$ and already imply both distances exceed $0.63$.

The equality for $W_x+W_y$ holds for every vector of that space in the form $\langle g-5mx,v\rangle=0$. This also holds on the sum over all $y$ in the $m$-eigenspace, by linearity. For $m=0$ the entire eigenspace is orthogonal to $g$ as well. Thus the projection arguments apply to the enlarged spaces.

## Strengthening the distance at a global minimum

Now take $m\le0$ to be the global minimum on the two spheres.

By homogeneity $C(z)\succeq m\|z\|^4 I$ for all $z$. Thus $G(z)=f(z)-5m\|z\|^6$ is convex, since
$$
 D^2G(z)/30=C(z)-m\|z\|^4 I-4m\|z\|^2zz^\mathsf T\succeq0 .
$$
The supporting inequality at $x$ gives
$$
 (U-5m)\|x-u\|^6\ \ge\ G(x-u)\ \ge\ a-5m-6\langle g-5mx,u\rangle .
$$
For $V=W_x+W_y$ the last inner product vanishes. For $V=\mathbb R y+W_y$ it equals $-4md^2$. By the [angle bound](ANGLE.md), $d^2\le0.150001$, so $5-24d^2>5L/U$. In both cases the right side exceeds $(U-5m)L/U$. This proves $\|x-u\|>(L/U)^{1/6}>0.71$. At $m=0$ the inner product vanishes on the sum of both spaces, proving the remaining assertion.

Run `python -B -O check_all.py` for the scalar bounds, then `python -B -O verify_co.py` for the angle estimate and `python -B -O verify_reverse.py` for the rational comparisons above. See the [constant checks](reverse-replay.txt).
