# Quantitative separation from the rotation directions

Use $f,C(x),B,J_i$ as in [the rotation argument](ORBIT.md). Write $W_x=\operatorname{span}_{\mathbb R}\{J_i x:1\le i\le6\}$. At any minimizing unit pair with $m=B(x,y)\le0$,
$$
 \operatorname{dist}(y,W_x)>10^{-6},\qquad
 \operatorname{dist}(y,\mathbb R x+W_x)>10^{-7}.
$$
The constants hold even if the dimension of $W_x$ drops. This uses the six families from [the support calculation](PLANES.md) and the opposite-sector bound from [the two-bit calculation](TANGENT.md).

## A convex auxiliary polynomial

Define
$$
 g(u)=f(u)-5m\|u\|^6,\qquad h(u)=\nabla g(u)/6,\qquad A=C(x)-m I .
$$
For every $u$, $C(u)\succeq m\|u\|^4I$ by the definition of $m$. Hence
$$
 D^2g(u)/30=C(u)-m\|u\|^4I-4m\|u\|^2uu^\mathsf T\succeq0.
$$
For any $J=\sum_i\theta_iJ_i$, equivariance of the gradient under $e^{tJ}$ and $Jx\perp x$ give
$$
 J h(x)=D h(x)[Jx]=5A Jx .
$$
Also $Ay=0$, $x^\mathsf T A Jx=0$ and $x^\mathsf T A x=f(x)-m>0.017$ by [scalar positivity](POSITIVE.md). The [upper bound](SHARP.md) and [lower bound](STATBOUND.md) imply $\|A\|\le U-m<0.144$.

## Gradients transverse to sign sections

For a subspace $S\subset\mathbb R^6$ spanned by sign vectors, let $E$ be the coordinate subspace on labels with $\sigma_j\in S$. It is the fixed space of all bit rotations with parameters in $S^\perp$. Thus $h(a)\in E$ for $a\in E$. For every $a\in E$ and $b\perp E$,
$$
 B(a,b)\ge H\|a\|^4\|b\|^2,\qquad H=99/10^6 .
$$
For $\dim S\le4$ and the six rank-five types this follows from [the support bounds](PLANES.md). For a rank-five tie, $b$ belongs to the opposite sector, for which the bound is stronger. In dimension six there is nothing to show.

Write $x=a+b$ using this orthogonal splitting, and $s=\|b\|^2$. Consider the globally nonnegative quartic $q(t)=D^2 g(a+t b)[b,b]$. Its constant coefficient satisfies $q(0)\ge30H(1-s)^2s$ and its fourth coefficient is $30g(b)\ge30(0.017)s^3$.

For any quartic nonnegative on the real line,
$$
 \int_0^1 q(t)\,dt\ge q(0)/9,\qquad
 \int_0^1 q(t)\,dt\ge [t^4]q/180.
$$
Indeed it is a sum of squares of polynomials of degree at most two. This follows by pairing conjugate roots, using even multiplicities of real roots and taking the squared modulus of a complex polynomial. For $p=u+v(2t-1)+w(6t^2-6t+1)$ the integral of $p^2$ is $u^2+v^2/3+w^2/5$. This dominates $(u-v+w)^2/9$ by Cauchy–Schwarz and $36w^2/180$ directly.

Since $6\langle h(x),b\rangle=\int_0^1q(t)\,dt$, we get
$$
 \langle h(x),b\rangle\ \ge\
 s\max\{5H(1-s)^2/9,\ 0.017s^2/36\}
 \ \ge\ c s,\qquad c=3/10^5.
$$
Use the first term for $s\le0.26$ and the second otherwise. It follows that $\|\operatorname{proj}_{E^\perp} h(x)\|\ge c\|\operatorname{proj}_{E^\perp}x\|$.

## From sections to all angular velocities

Let $d_j=|\theta\cdot\sigma_j|$. For $t>0$ take $S$ spanned by all signs with $d_j<t/36$. Every sign in this span has $d_j<t$. To see this choose $k\le6$ independent spanning signs and solve on $k$ independent columns. Cramer's rule expresses a sign in the span as a linear combination with coefficients of magnitude at most six. Each nonzero determinant of order $k$ in the calculation is a multiple of $2^{k-1}$ by row subtraction, and has magnitude at most $k^{k/2}$ by Hadamard's inequality. For $1\le k\le6$ the integer part of $k^{k/2}/2^{k-1}$ is at most six. The empty span contains no signs.

In the independent complex coordinates this gives
$$
 \sum_{j<32:\,d_j\ge t/36}|z_j(h(x))|^2
 \ \ge\ c^2\sum_{j<32:\,d_j\ge t}|z_j(x)|^2
$$
by using the preceding projection inequality between the two sums. Integrate with weight $2t\,dt$ for $t>0$ to get $36^2\|Jh(x)\|^2\ge c^2\|Jx\|^2$. Hence
$$
 \|A v\|\ge (c/180)\|v\| \qquad(v\in W_x).
$$

## Distances

If $v$ is the projection of $y$ on $W_x$ and $e=y-v$, then $Av=-Ae$. For $\|e\|\le10^{-6}$ one has $\|v\|>0.99$, contradicting $0.99c/180>0.144\cdot10^{-6}$.

For the second bound write $y=a x+v+e$ by orthogonal projection on the radial and angular spaces. Taking the inner product of $Ay=0$ with $x$ gives $|a|\le(0.144/0.017)\|e\|<9\|e\|$ when $e\ne0$, and $a=0$ if $e=0$. If $\|e\|\le10^{-7}$ then $\|v\|>0.99$ and $\|A v\|\le0.144\cdot10\|e\|$, again impossible.
