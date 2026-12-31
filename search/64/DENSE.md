# Excluding low and high values of the sextic

Let $f=F/10^{12}$ be the [64-variable sextic](NON_SOS.md) in normalized units, $C(x)=D^2f(x)/30$ and $B(x,y)=y^\mathsf TC(x)y$. For every unit $x$, if any unit $y$ satisfies $b=B(x,y)\le0$, then
$$
 0.018869+0.006519(x^\mathsf T y)^2-0.57b < f(x) < 0.120001 .
$$
Both exclusions hold without any stationarity assumption on the base point, including points with full coordinate support. At a base point above the upper cutoff we also have
$$
 \lambda_{\min}(C(x)) > \frac{f(x)-0.120001}{20}.
$$
The [stationary point bound](CRITICAL.md) is stronger for pairs satisfying both gradient equations.

## The lower cutoff from the scalar inequalities

Put $d=x^\mathsf T y$ and $t=38/1000$. The exact [scalar residual](POSITIVE.md) gives $f(v)\ge L\|v\|^6$ with
$$
 L=\frac{19143088889}{10^{12}}-
 \frac{1566449169705715320021813384258253}{1208925819614629174706176000000000000}.
$$
Write $U=889863609913/6400000000000$ and $A=1/20$. The [angle upper bound](TILT.md) gives $f(y)=B(y,y)\le U$ and $B(y,x)\le A+(U-A)d^2$. By symmetry of the polarized sextic,
$$
 \begin{aligned}
 L((1+t)^3+12d^2t(1+t))
 &\le \frac{f(x+\sqrt t\,y)+f(x-\sqrt t\,y)}2\\
 &=f(x)+15bt+15B(y,x)t^2+f(y)t^3.
 \end{aligned}
$$
Consequently
$$
 f(x)\ge L(1+t)^3-15At^2-Ut^3+
 (12Lt(1+t)-15(U-A)t^2)d^2-15bt .
$$
The rational constant term exceeds $0.018869$ and the coefficient of $d^2$ exceeds $0.006519$. This also proves the displayed lower estimate for $b>0$.

## The upper cutoff from the direction equation alone

For fixed unit $x$ choose a unit eigenvector $v$ of $C(x)$ at its least eigenvalue $\lambda$. Put $r=\|x\|^2$, $s=\|v\|^2$, and $R=r^2s$. At this pair
$$
 D_v B=\lambda D_v R.
$$
Repeat the direction contractions of [the derivative argument](STATBOUND.md). Explicitly, for $\alpha\in\{0,1,2\}^6$, form three copies $A',B',C'$ of a six-bit label $j$ and in bit $i$ flip that bit in precisely the copy numbered $\alpha_i$, counting from zero. In the conjugate coordinates $z,w$ of $x,v$ define the real vector field $(U_\alpha)_j=z_{A'} z_{B'} w_{C'}$. Complementing $j$ complements all three labels. Put
$$
 T=\frac12\sum_\alpha p_\alpha D_v B[U_\alpha],\qquad
 D=\frac12\sum_\alpha p_\alpha D_v R[U_\alpha].
$$
Then $T=\lambda D$.

The [certificate](dense.json.gz) contains $10^6 t_0$ with $t_0=0.120$, an integer list $q$ indexed by triples $(a,b',c)$ of sum six in lexicographic order, a second list of 28 zeros, and 84 integer matrices. Use $p_\alpha=q_{ab'c}/(2\cdot10^{16})$ when the word has letter counts $a,b',c$. The zero list confirms that the base gradient has weight zero.

On the two spheres $D$ is the quadratic form in $z\otimes w$ from section 2 of [STATBOUND.md](STATBOUND.md), divided by $4\cdot10^{16}$. The eigenvalues before division are
$$
 \sum_{c=0}^u\sum_{i=0}^{\min(m,c)}(-1)^i
 \binom mi\binom{u-m}{c-i}q_{u-c,6-u,c},
 \qquad 0\le m\le u\le6.
$$
The verifier checks that they lie in $[0,20\cdot10^{16}/32]$. Since $\|z\otimes w\|^2=4$, this gives $0\le32D\le20$.

The polynomial checked against an octic Gram sum is
$$
 J=t_0 r^3s-s f(x)+32 T .
$$
For $s f(x)$ the eight-slot order is $z,z,z,w,z,z,z,w$. Each normalized sextic column $h$ is extended to $(h_0,h_1,h_2,e,h_3,h_4,h_5,1-e)$ with $e\in\{0,1\}$, giving weight $1/2$ per ordered array from the new complementary pair. For $r^3s$ the last four rows complement the first four with weight $1/16$. For $T$ the field replaces the last direction slot of the polarized sextic exactly as in [STATBOUND.md](STATBOUND.md).

The 84 matrices give the nonnegative sum of squares in [the octic construction](LOWER.md). The verifier expands it and compares the result with $J$ in the 4,237 class means, using exact arithmetic and the integer bounds in [STATBOUND.md](STATBOUND.md). The sum of absolute discrepancies is below $10^{-6}$ and each mean has modulus at most one on the two unit spheres. Thus $J>-10^{-6}$ there, which gives
$$
 f(x)<0.120001+32\lambda D.
$$
If any direction has $b\le0$ then $\lambda\le0$, proving the upper cutoff. If $f(x)\ge0.120001$ then $\lambda>0$ and the upper bound on $32D$ gives the claimed curvature estimate.

Run `python -B -O verify_dense.py` with NumPy, `data.py`, `product_verify.py` and `dense.json.gz` in the same directory. For the lower cutoff also replay [scalar positivity](POSITIVE.md) and [the angle bound](TILT.md).
