# Four direction coordinates on a face of the bit cube

Use $B(x,y)=D^2F(x)[y,y]/(30\cdot10^{12})$ and the [complex coordinates of the sextic](NON_SOS.md). Write $w_j$ for the coordinates of $y$. Suppose $w_j=0$ off a two-dimensional face of the six-bit cube and its antipodal face. Equivalently, choose two positions in which the bits are free, fix the other four bits and include the complements of the four resulting labels. Then
$$
 B(x,y)\ge 9\cdot 10^{-6}\|x\|^4\|y\|^2
$$
for every real $x$. This handles one symmetry class of four complex direction coordinates.

## A single real parameter

Bit permutations and independent bit flips acting on both arguments preserve the sextic and the norms. Thus the four allowed pairs can be represented by $0,1,2,3$. A flip of the first bit swaps $0,1$ and $2,3$, so we may assume $|w_0|\ge |w_1|$. A rotation of this bit multiplies $w_0$ and $w_1$ by opposite unit phases. Since every column of a contributing sextuple is balanced, the same rotation on $x,y$ preserves $B$. We may therefore take $w_1=t w_0$ with $0\le t\le1$. When both vanish take $t=0$.

Let $u$ have independent complex coordinates $w_0,w_2,w_3$ and all others zero. Denote the restored direction by $y(t)$, with the coordinate at 1 equal to $t w_0$ and its complement restored by conjugacy. Thus
$$
 \|y(t)\|^2=\|u\|^2+t^2 |w_0|^2 .
$$
It suffices to use unit $x,u$ by homogeneity. Put
$$
 P(t)=B(x,y(t))-10^{-5}\|x\|^4\|y(t)\|^2=P_0+P_1t+P_2t^2.
$$
For integers $a,b$ put $D(a,b)=P_0+(a+b)P_1/8+abP_2/16$. On an interval with endpoints $a/4,b/4$, at $t=((1-v)a+vb)/4$ we have the identity
$$
 P(t)=(1-v)^2D(a,a)+2v(1-v)D(a,b)+v^2D(b,b).
$$
For $v$ between zero and one the three weights are nonnegative and sum to one. Use the intervals with $(a,b)=(0,1),(1,2),(2,4)$. The [three-coordinate theorem](THREE.md) gives $D(0,0)\ge-10^{-6}$. For the other six controls we verify the same bound by integer square factors below. This proves $P(t)\ge-10^{-6}$ everywhere on $[0,1]$. As $\|y(t)\|\ge1$ in this normalization, the desired conclusion follows.

## The six coefficient checks

Follow the [small-support construction](SMALL.md) with cubic rows $M=z_i z_j w_c$ in the variables $x,u$. Use all $0\le i\le j<64$ and $c$ in the list $0,2,3,63,61,60$. Group the rows by the column sums on the **last five** bits, dropping only the least significant bit. Retain every block. Indeed the replacement of 1 by 0 and 62 by 63 leaves these five bits unchanged. Every nonzero ordered term has balanced columns there. Pairing one row with the conjugate of the other accounts for every such term.

Sort the four base labels and the two direction labels separately, identifying conjugate arrays. This yields 26,160 keys. The multiplicity $N_k$ of a key is computed from triangular entries with weights $f_i f_j(1+\mathbf 1_{i\ne j})$, now using $i,j$ as row indices and $f_i=1$ for a repeated base label, $2$ otherwise. There is no factor for discarded blocks.

In each of the two direction slots of a key, restore either the label as given or, only for 0 and 63, its neighbor 1 or 62 respectively. Discard any lift that is unbalanced in any bit. A lift with $h$ restorations to neighbors contributes to $G_{h,k}$ the integer
$$
 24 C_{\mathrm{class}}-10^7 d,
$$
where $d$ is zero unless the direction labels cancel and the base labels cancel in pairs, and otherwise is the number of canceling base matchings. This is the radial coefficient calculation of [SMALL.md](SMALL.md). The two slots are distinct even if their labels agree. Consequently $P_h$ has coefficient $N_k G_{h,k}/(24\cdot10^{12})$ in real parts, and the target $D(a,b)$ has coefficient
$$
 \frac{N_k}{32\cdot24\cdot10^{12}}
 \left(32G_{0,k}+4(a+b)G_{1,k}+2abG_{2,k}\right).
$$

Each archive of integer matrices supplies the nonnegative polynomial
$$
 2^{-80}\sum_{\mathrm{blocks}}\sum_\ell
 \left|\sum_i L_{i\ell} M_i\right|^2 .
$$
The verifier expands its triangular entries with multiplicity $1+\mathbf1_{i\ne j}$. For each control the sum of absolute coefficient differences is below $10^{-6}$. Each real part has modulus at most one on unit $x,u$. The coefficient sums before multiplication by $N_k$ fit in 64 bits since each lift contributes less than $24\cdot10^{10}+2\cdot10^7$ in absolute value, there are at most four lifts, and all control weights are at most 32. Keys need 36 bits. The Gram products, multiplications by $N_k$ and final comparisons use Python integers.

Run `python -B -O verify_three.py` and `python -B -O verify_rect.py` with NumPy. See the [standalone verification](verify_rect.py) and [six control residuals](rect-replay.txt).
