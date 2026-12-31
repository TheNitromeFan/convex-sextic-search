# An improved unconditional lower bound in 64 variables

For the [specified sextic](NON_SOS.md), set
$$
 B(x,y)=D^2F(x)[y,y]/(30\cdot10^{12}),\qquad r(x)=\|x\|^2 .
$$
Then for every pair of real 64-vectors,
$$
 B(x,y)\ge -\frac{4351}{10^6}r(x)^2r(y).
$$
This allows some negative curvature. It narrows the interval in which a counterexample could occur.

## Target polynomial

Use the eight slots $z,z,z,w,z,z,z,w$, with $z=z(x)$ and $w=z(y)$.
The target is
$$
 T=r(x)B(x,y)+\frac{4350}{10^6} r(x)^3 r(y).
$$
For a balanced array of eight rows, average its monomial over independent bit flips and permutations of the six bit columns. Permutations among the six base rows or the two direction rows leave the monomial unchanged. This gives one mean $E_\alpha$ for each of 4,237 classes. The means are real by the simultaneous flip of all bits. The target is invariant, so replacing every monomial by its mean leaves $T$ unchanged.

To expand the first term of $T$, take the six slots of the defining sextic, use its final two as directions, and insert a pair of complementary base labels. In each column with original bits $v_0,\ldots,v_5$ the new column has bits
$$
 (v_0,v_1,v_2,v_4,v_3,b,1-b,v_5).
$$
The coefficient is $C_i/(2\cdot10^{12})$ since $r(x)=\sum z_jz_{63-j}/2$.
For a multiset of six normalized columns of the original sextic with multiplicities $m_j$, there are $64\cdot6!/\prod_j m_j!$ ordered arrays. Summing over the 64 words $b$ commutes with every flip and permutation of the columns, justifying this multiplicity.

For the second term use four complementary pairs across the two halves, and weight each ordered array by $4350/(16\cdot10^6)$. The verifier checks that there are $64^4$ arrays of this kind.

## Nonnegative approximation

Use the construction in [the product-family proof](PRODUCT.md), in the section on explicit sums of squares. Replace five bits by six bits and $Z,W$ by $z,w$. There are now $\binom{9}{6}=84$ nondecreasing lists of bit types. For each list form the signed monomial sums $U_A$ in that construction. The file [low8.json.gz](low8.json.gz) gives an integer matrix $L$ for each list. Let $S$ be the sum over lists of the bit-symmetry averages of
$$
 2^{-88}\sum_h\left|\sum_A L_{Ah}U_A\right|^2 .
$$
In particular $S\ge0$. The complementary-subset calculation in the product-family proof gives its expansion in the $E_\alpha$. The rows used by the Gram factors need only supply this particular sum. Completeness of the basis is unnecessary.

Write $T-S=\sum d_\alpha E_\alpha$. The [verifier](lower8.py) checks
$\sum|d_\alpha|<10^{-6}$ with rational arithmetic. To compute each $LL^\mathsf T$, split $L=2^{24}A+D$ by Euclidean division. The verifier checks at most 715 columns and $|L_{ij}|<2^{48}$. All four products of the small matrices have absolute partial sums at most $715\cdot2^{48}$. Even the sum of the two cross products is below $2^{60}$. The script uses Python integers when recombining them and accumulating all coefficients.

On unit spheres every $|z_i|,|w_j|$ is at most one. Hence $|E_\alpha|\le1$ and $T\ge -10^{-6}$. Subtracting the shift and using homogeneity proves the bound, including zero arguments.

Run `python -B -O lower8.py` with NumPy. The printed decimal residual is for orientation. Acceptance uses the exact fraction.

