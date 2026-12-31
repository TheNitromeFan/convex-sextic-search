# A necessary scalar bound at a nonpositive stationary point

Use the [64-variable sextic](NON_SOS.md), $f=F/10^{12}$ and $B(x,y)=D^2f(x)[y,y]/30$. On the two unit spheres, suppose $B(x,y)\le0$ and both first-order stationarity equations hold. Then
$$
 f(x)<0.118001.
$$
In particular a nonpositive global minimum would have to occur in this region. This restricts the base value more than the unconditional [sharp maximum](SHARP.md). It does not exclude negative curvature below this threshold.

## The contractions

Let $r=\|x\|^2$, $s=\|y\|^2$, and $R=r^2s$. Use the two families of real polynomial vector fields in [the stationary lower bound](STATBOUND.md). Explicitly, for a word $\alpha\in\{0,1,2\}^6$ form three copies $A,B',C'$ of a label $j$. In every bit $i$ flip that bit in exactly the copy $\alpha_i$, numbering the copies from zero. In the conjugate coordinates of the definition, let
$$
 (U_\alpha)_j=z_A z_{B'} w_{C'},\qquad
 (V_\alpha)_j=z_A z_{B'} z_{C'} .
$$
These are real vector fields, since complementing the input index complements all three labels. Set $T_\alpha^Y=D_y B[U_\alpha]/2$ and $T_\alpha^X=D_x B[V_\alpha]/4$. Use $D_\alpha^Y,D_\alpha^X$ for the same operations on $R$.

The [certificate](critical.json.gz) stores $10^6t$ for $t=0.118$, two lists $q^Y,q^X$ of 28 integers, and 84 integer matrices. In each list the triples $(a,b,c)$ of nonnegative integers with sum six occur in lexicographic order. For a word with counts $a,b,c$ of the three letters, use weight $p_\alpha^j=q_{abc}^j/(2\cdot10^{16})$. Sum with those weights in each mode and add the modes, obtaining $T,D$ from the two contraction families.

Stationarity and homogeneity imply $\nabla_x B=\lambda\nabla_x R$ and $\nabla_y B=\lambda\nabla_y R$ at the pair, where $\lambda=B(x,y)$. Thus $T=\lambda D$. The sign test of [STATBOUND.md](STATBOUND.md) applies with positive semidefinite matrices. Namely, in each mode and for $0\le m\le u\le6$ the [verifier](verify_critical.py) checks
$$
 \sum_{c=0}^u\sum_{i=0}^{\min(m,c)}(-1)^i
 \binom mi\binom{u-m}{c-i}q_{u-c,6-u,c}^j\ge0.
$$
These are the eigenvalues on the cube character basis of the tensor-square matrix in that proof. Hence $D\ge0$. We allow zero eigenvalues here. It follows that $T\le0$ at the pair.

## A polynomial bound

The target whose class coefficients are computed by the verifier is
$$
 J=t r^3s-s f(x)+32 T.
$$
The contractions and their slot weights are those of [STATBOUND.md](STATBOUND.md), now with no term in $D$. In the eight-slot order $z,z,z,w,z,z,z,w$, each normalized sextic column $v$ contributes to $s f$ via
$$
 (v_0,v_1,v_2,b,v_3,v_4,v_5,1-b),\quad b\in\{0,1\}.
$$
The inserted direction indices are complementary and give weight $1/2$ per ordered array. For $r^3s$ the last four rows are complementary to the first four with weight $1/16$.

The 84 matrices give a nonnegative polynomial $S$ under the [octic construction](LOWER.md). The verifier computes the exact discrepancies in the basis of the 4,237 class means with integer Gram products and rational arithmetic. The same bounds on integer partial sums as in [STATBOUND.md](STATBOUND.md) are used. Each mean has modulus at most one on the two unit spheres. The sum of the absolute discrepancies is below $10^{-6}$, so $J>-10^{-6}$ there. Consequently at the stationary pair
$$
 f(x)<t+10^{-6}+32T\le t+10^{-6}.
$$
Run `python -B -O verify_critical.py` with NumPy, `data.py`, `product_verify.py` and `critical.json.gz` in one directory.
