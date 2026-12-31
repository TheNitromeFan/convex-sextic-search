# A binary test for a hypothetical nonpositive minimum

Let $f=F/10^{12}$ be the [specified sextic](NON_SOS.md), with symmetric six-linear form $T$. Write $T(u^jv^{6-j})$ for repeated arguments. Thus $B(x,y)=T(x^4 y^2)$. We use the certified scalar estimates
$$
 L < f(x)\le U\quad (\|x\|=1),\qquad
 L=0.017,\quad U=889863609913/6400000000000
$$
from [scalar positivity](POSITIVE.md) and [the sharp upper bound](SHARP.md).

## A necessary system with two vector variables

If some nonzero $x,y$ have $B(x,y)\le0$, then in their real span there are two independent vectors $u,v$ with the following properties. Write
$$
 a=T(u^6),\quad b=T(v^6),\quad
 p=T(u^4v^2),\quad r=T(u^2v^4),\quad h=T(u^3v^3).
$$
Then
$$
\begin{aligned}
 \|u\|^2+\|v\|^2&=2,\\
 \big((\|u\|^2-\|v\|^2)/2\big)^2+\langle u,v\rangle^2 &<0.389^2,\\
 a+p &= b+r,\\
 T(u^5v)&=T(uv^5)=-h,\\
 a+b &\ge5(p+r),\\
 p+r &\le\sqrt{(p-r)^2+4h^2}.
\end{aligned}
$$
Equivalently the last condition says the symmetric matrix with diagonal $p,r$ and off-diagonal $h$ has a nonpositive eigenvalue. Excluding all such pairs would prove positive curvature. A solution of this system alone would not establish a counterexample.

### Choosing the frame

The given $x,y$ must be independent since $f$ is strictly positive away from zero. Among bases $u,v$ in their plane with unit area, minimize the mean $A$ of
$$
 \phi(\theta)=f(u\cos\theta+v\sin\theta).
$$
The scalar lower bound and Jensen's inequality give $A\ge L((\|u\|^2+\|v\|^2)/2)^3$. Hence the minimum is attained. Extend $T$ complex multilinearly and put $z=u-\mathrm i v$. Define
$$
 \alpha=T(z^3\bar z^3),\quad\beta=T(z^4\bar z^2),\quad
 \gamma=T(z^5\bar z),\quad\delta=T(z^6).
$$
Expanding the powers gives
$$
 \phi(\theta)=\frac{5\alpha}{16}+
 \Re\left(\frac{15\beta}{32}e^{2\mathrm i\theta}
  +\frac{3\gamma}{16}e^{4\mathrm i\theta}
  +\frac{\delta}{32}e^{6\mathrm i\theta}\right).
$$
In particular $A=5\alpha/16$. Replacing $z$ by $(z+t\bar z)/\sqrt{1-|t|^2}$ for small complex $t$ preserves real area. Indeed its real $2\times2$ coefficient matrix has determinant one. The first variation of $\alpha$ is $3(t\bar\beta+\bar t\beta)$. Thus $\beta=0$. Multiply $z$ by a unit complex number so that $\gamma$ is real and nonnegative. Finally rescale both vectors together to make the sum of squared norms two.

Now $\Re\beta=a+p-r-b$, $\Im\beta=-2(T(u^5v)+2h+T(uv^5))$ and $\Im\gamma=4(T(uv^5)-T(u^5v))$. These give the three asserted sextic equalities. They also give
$$
 \alpha=a+b+3(p+r),\quad\gamma=a+b-5(p+r)\ge0,
 \qquad\delta=16(r-p)+32\mathrm i h.
$$

### Controlling the Gram matrix

The squared norm of $u\cos\theta+v\sin\theta$ has the form $1+\eta\cos(2(\theta-\theta_0))$, where $\eta\ge0$ and
$$
 \eta^2=((\|u\|^2-\|v\|^2)/2)^2+\langle u,v\rangle^2.
$$
Since the second harmonic vanishes, the sum of $\phi$ at $\theta_0\pm\pi/12$ equals the sum at $\theta_0+\pi/2\pm\pi/12$. The fourth harmonic is unchanged by the shift $\pi/2$, and the sixth harmonic cancels within each pair. The respective squared radii are $1+\sqrt3\eta/2$ and $1-\sqrt3\eta/2$. Hence
$$
 L(1+\sqrt3\eta/2)^3<U(1-\sqrt3\eta/2)^3,
$$
which gives $\eta<0.389$. In fact [the exact scalar residual](POSITIVE.md) gives $L=0.017847$ as well, since $0.019143088889$ minus the displayed residual exceeds this value. Using it gives $\eta<0.381$.

### A positive decomposition for suitable harmonic coefficients

For a homogeneous binary sextic with circle values $g(\theta)$, the Hessian at radius one divided by 30 in the radial and tangent orthonormal basis is
$$
 \begin{pmatrix}
 g & g'/6\\
 g'/6 & (g''+6g)/30
 \end{pmatrix}.
$$
Its determinant times 180 is $36g^2+6gg''-5(g')^2$. Consider $g=c+\cos(k\theta+\psi)$ and denote the cosine by $s$. For $(k,c)=(4,5/3)$ the determinant times 180 is $20(1-s)^2$. For $(k,c)=(6,5)$ it is $720(1-s)$. In both cases $g>0$, so these binary sextics are convex. Homogeneity handles every radius.

Consequently a positive definite Hessian away from zero follows if
$$
 \frac{5\alpha}{16}>\frac53\,\frac{3|\gamma|}{16}+5\,\frac{|\delta|}{32}.
$$
Indeed the two harmonic terms together with the indicated constant shares yield convex sextics. The remaining strictly positive constant on the circle contributes a strictly positive multiple of the cube of the squared Euclidean norm. Positive definiteness on the plane is unchanged by the invertible choice of basis. Therefore the hypothesized nonpositive pair forces $\alpha\le|\gamma|+|\delta|/2$. Substituting the expressions above proves the final condition.

## Additional inequalities at an actual minimizing pair

Here the letters $x,y$ refer to the original unit minimizing pair, not the new frame. Write $m=B(x,y)\le0$, $d=\langle x,y\rangle$, $a_0=f(x)$, $b_0=f(y)$, $c=B(y,x)$ and $e=T(x y^5)$. Stationarity on the two spheres gives $T(x^5y)=T(x^3y^3)=md$. Thus the seven coefficients in the binomial basis of $f(sx+ty)$ are
$$
 (a_0,md,m,md,c,e,b_0).
$$
For every real $t$ the definition of the minimum gives
$$
 B(x+t y,x-t y/3)\ge m\|x+t y\|^4\|x-t y/3\|^2.
$$
Taking $t=\pm\sqrt3$ and using both inequalities gives
$$
 a_0+3b_0-9c-(11-16d^2)m\ \ge\
 2\sqrt3\,|e+m d(3-4d^2)|.
$$
Applying the scalar lower bound at $x\pm y$ gives
$$
 a_0+b_0+15(c+m)-8L(1+3d^2)>
 |8Ld(3+d^2)-26md-6e|.
$$
Add $5/3$ of the first inequality to the second, eliminate $e$ by the triangle inequality and use $m\le0$. This yields the necessary relation
$$
 \tfrac83 a_0+6 b_0-\tfrac{10}3(1-8d^2)m
 >
 8L(1+3d^2)+\tfrac{40}{3\sqrt3}|d|[L(3+d^2)-m(1+3d^2)] .
$$

There is also a cubic constraint. Put $\kappa=1+4(1-d^2)(1+|d|)$, and
$$
 A_0=a_0-\kappa m,\quad B_0=b_0-\kappa m,\quad
 C_0=c-m,\quad E_0=e-md .
$$
Then $C_0\ge0$ by minimality, and
$$
 12 C_0^3\le A_0 B_0^2.
$$
To prove it take the binary sextic $S$ with binomial coefficients $(\kappa,d,1,d,1,d,\kappa)$. Its Hessian at $(s,t)$ divided by 30 dominates $\|s x+t y\|^4$ times the Gram matrix of $x,y$. In fact the difference is
$$
 4(1-d^2)
 \begin{pmatrix}
 (1+|d|)s^4+s^2t^2 & st(s^2+dst+t^2)\\
 st(s^2+dst+t^2)&s^2t^2+(1+|d|)t^4
 \end{pmatrix}.
$$
The inner determinant is $|d|s^2t^2(s-\operatorname{sgn}(d)t)^2(s^2+t^2)$. Since $m\le0$, the binary sextic $f(s x+t y)-m S(s,t)$ is convex. Its binomial coefficients are $(A_0,0,0,0,C_0,E_0,B_0)$. Average it with its reflection $t\mapsto-t$ to remove $E_0$. At $(1,t)$ the Hessian determinant of this average divided by $30^2 t^2$ is
$$
 6 A_0 C_0+A_0 B_0 t^2-10 C_0^2 t^4+B_0 C_0 t^6\ge0 .
$$
For $C_0>0$ take $t^4=3 A_0/C_0$ and rearrange. The case $C_0=0$ is immediate.
