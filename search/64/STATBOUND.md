# A global lower bound from the two first derivatives

Let $F$ be the [64-variable sextic](NON_SOS.md) and write
$$
 B(x,y)=\frac{D^2F(x)[y,y]}{30\cdot 10^{12}},\qquad
 r=\|x\|^2,\quad s=\|y\|^2,\quad R=r^2s.
$$
For all nonzero $x,y$ the following strict bound holds,
$$
 B(x,y)>-\frac{4120}{10^6}R(x,y).
$$
This improves the lower endpoint for the minimum on the two unit spheres. The bound still allows negative curvature.

## 1. Necessary equations at a minimum

By compactness let $\lambda$ be the minimum of $B$ on the product of unit spheres and let $(x,y)$ attain it. The gradients of $B$ in the two factors are parallel to $x$ and $y$. Euler's identity separately in each factor fixes the multipliers to $4\lambda,2\lambda$. Consequently
$$
 \nabla_x B=\lambda\nabla_x R,\qquad
 \nabla_y B=\lambda\nabla_y R.
$$
We use polynomial contractions of these equations. Write $z,w$ for the 64 complex coordinates of $x,y$ subject to $z_{\bar j}=\overline{z_j}$ and $w_{\bar j}=\overline{w_j}$, with $\bar j=63-j$. In particular $\langle x,y\rangle=\tfrac12\sum_j z_j w_{\bar j}$.

Fix a word $\alpha\in\{0,1,2\}^6$. Given an input label $h$ with six bits, define labels $A,B',C'$ by copying $h$ three times and in each bit $i$ flipping that bit in precisely the copy numbered $\alpha_i$, counting the copies from zero. Define two real vector fields by specifying their complex coordinates at label $h$,
$$
 U_\alpha(h)=z_A z_{B'} w_{C'},\qquad
 V_\alpha(h)=z_A z_{B'} z_{C'} .
$$
Complementing $h$ complements all three labels, so these fields obey the required conjugation convention. Set
$$
 T_\alpha^Y=\tfrac12 D_y B[U_\alpha],\qquad
 T_\alpha^X=\tfrac14 D_x B[V_\alpha].
$$
Define $D_\alpha^Y,D_\alpha^X$ by the same operations on $R$. At the minimizing point $T_\alpha^j=\lambda D_\alpha^j$ for both modes.

## 2. Weights and the sign of the multiplier

The file [statbound.json.gz](statbound.json.gz) contains the integer 4120, two lists $q^Y,q^X$ of 28 integers each, and 84 matrices. For either list the indices $(a,b,c)$ enumerate nonnegative triples of sum 6 in increasing lexicographic order. For a word $\alpha$ use its counts of letters 0,1,2 for $a,b,c$ and put $p_\alpha^j=q_{abc}^j/(2\cdot10^{16})$. Define
$$
 T=\sum_{j,\alpha}p_\alpha^j T_\alpha^j,\qquad
 D=\sum_{j,\alpha}p_\alpha^j D_\alpha^j.
$$
We prove $D>0$ whenever $x,y$ are both nonzero. In mode $Y$ remove the factor $r^2$ from $D_\alpha^Y$ and set $v=w$. In mode $X$ remove the factor $rs$ from $D_\alpha^X$ and set $v=z$. In either case the remaining expression is
$$
 \frac12\sum_{d=0}^{63} z_A z_{B'} v_{C'} v_d,\qquad
 (A,B',C')\text{ computed from }h=\bar d .
$$
Thus the weighted sum in either mode after removing the factor equals
$$
 \frac{1}{4\cdot10^{16}}\sum_{A,C',J,K}
 Q_{(A,C'),(J,K)}\, z_A v_{C'}\overline{z_J v_K}.
$$
Here $(J,K)=(\overline{B'},\bar d)$ with bars on labels indicating bit complements. The following description gives every nonzero entry uniquely. In a bit, if $A_i=C'_i$ then the pair is unchanged on the right and $\alpha_i=1$. If $A_i\ne C'_i$, the pair on the right is either unchanged with $\alpha_i=0$, or swapped with $\alpha_i=2$. Put the entry equal to $q_{abc}^j$ according to the counts of these cases. All other entries vanish. This follows by inserting the three possible flips in the displayed sum.

The matrix splits into blocks by the bitwise sums of the two labels. With $u$ positions having sum 1 the block is indexed by $\{0,1\}^u$. At Hamming distance $c$ its entries are $q_{u-c,6-u,c}^j$. The sign characters of this cube form an orthogonal eigenbasis. For a character supported on $m$ bits, its eigenvalue is
$$
 \sum_{c=0}^u\sum_{i=0}^{\min(m,c)}
 (-1)^i\binom{m}{i}\binom{u-m}{c-i}q_{u-c,6-u,c}^j,
$$
with impossible binomial coefficients set to zero. Indeed $i$ counts the changed positions in the character's support. The verifier checks all these integers. The least are $88743228230200$ in mode $Y$ and $111829647313848$ in mode $X$ (the script prints the exact minima). Hence both matrices are positive definite, and the two removed factors are positive.

## 3. A strictly positive combination of the equations

Put $t=-4120/10^6$. The [verifier](verify_stat.py) constructs the target
$$
 J=32(T-tD)-\frac{2}{10^6}r^3s
$$
in the basis of the 4,237 class means of the [octic proof](LOWER.md). To justify this computation, first observe that summing over the words preserves all bit permutations. A single bit flip commutes with constructing the field labels. Thus orbit averaging fixes the sum. For the class averages one may use a single sorted assignment of the letters in each word, weighted by its multinomial count. Also the first two letters may be permuted in mode $Y$ and all three letters in mode $X$, since those factors are identical. The function `weights` groups these counts including the integer weights.

The original sextic is symmetric in its six slots. Accordingly $T_\alpha^Y$ is obtained by using slots $0,1,2,3$ as base slots, slot 4 as direction and slot 5 as the field. For $T_\alpha^X$ the base slots are $0,1,2$, the direction slots are $3,4$, and the field again occupies slot 5. This accounts for the derivative factors $1/2$ and $1/4$. For a normalized six-entry column $(v_0,\ldots,v_5)$ write $a',b',c'$ for the three copies of $v_5$ with the selected bit flipped. In the octic order $z,z,z,w,z,z,z,w$ use columns
$$
 (v_0,v_1,v_2,v_4,v_3,a',b',c')\quad\text{or}\quad
 (v_0,v_1,v_2,v_3,a',b',c',v_4)
$$
in modes $Y,X$ respectively. Balance is preserved. The ordered weight prior to applying $p$ is $C_i/10^{12}$ from the original class $i$. Independent column complements account for a factor of 64. The verifier processes the $10^6$ ordered lists of normalized columns in batches.

For $D_\alpha^j$ use the expansion of $R$ with three complementary pairs. In mode $Y$ the normalized columns are $(0,1,u,1-u,v,1-v)$ and in mode $X$ they are $(0,1,u,v,1-v,1-u)$, with $u,v\in\{0,1\}$. Their weight including the independent complements is $64/8=8$. The radial allowance uses four complementary pairs with weight $1/16$ per ordered array.

The 84 matrices specify the sum $S$ of squared moduli averaged over the group in [LOWER.md](LOWER.md), with the same factors $2^{-88}$ and the same four-row bases. The verifier expands $S$ with exact integer arithmetic and checks that the absolute coefficient differences between $J$ and $S$ in the class means sum to less than $10^{-6}$ (the computed sum is below $2.61\cdot10^{-8}$). Each class mean has modulus at most one on the unit spheres. Therefore at the minimizing point,
$$
 32(\lambda-t)D = 32(T-tD) > 10^{-6},
$$
since $S\ge0$. Positivity of $D$ proves $\lambda>t$. Homogeneity gives the theorem.

## 4. Integer arithmetic and replay

The ordered sextic counts before weighting use signed 64-bit integers. The verifier bounds their absolute partial sums by $64\cdot10^6\cdot10^{10}<2^{63}$. It uses Python integers for the word weights and for accumulating the target with the coefficients of $D$. The Gram products use the split into multiples of $2^{24}$ and remainders as in [the angle proof](ANGLE.md). The checked bounds $|L_{ih}|<2^{50}$ and at most 715 columns imply that partial sums for the high parts stay below $715\cdot 2^{52}$, the two cross terms below $1430\cdot 2^{50}$, and the low parts below $715\cdot 2^{48}$. Recombination and accumulation use Python integers. The comparison of coefficients uses exact rational arithmetic.

Run `python -B -O verify_stat.py` with NumPy, `product_verify.py`, `data.py` and the compressed certificate in the same directory.

