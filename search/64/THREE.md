# Three complex direction coordinates and every real base

Use $B=D^2F(x)[y,y]/(30\cdot10^{12})$ as in the [definition](NON_SOS.md). When $y$ has at most three active pairs of complementary labels, then
$$
 B(x,y)\ge (9/10^6)\|x\|^4\|y\|^2
$$
for all $x$.

## Reduction by rotations

Include zero entries as needed to make three distinct pairs. Choose a label in each and write their sign vectors as the three rows of a matrix $S$. A column up to sign is one of four types, represented in bits by $000,100,010,001$. Negating columns is a symmetry of the original sextic. Permuting the three rows and replacing individual rows by their negatives permutes the four types in all 24 ways. Indeed the row permutations fix $000$ and give all permutations of the other three, while row negations make the action transitive.

With at most two column types at least two rows would be identical up to sign. Therefore the sorted multiplicities are
$$
 (0,1,1,4),\ (0,1,2,3),\ (0,2,2,2),\ (1,1,1,3),\ (1,1,2,2).
$$
Every choice of three distinct types has absolute sign determinant four. The three rows are independent. As the rotation angles $\theta\in\mathbb R^6$ vary, the three phases therefore change by arbitrary values $S\theta$. Apply one rotation to both $x$ and $y$ to make all three selected direction coordinates real. The base is still unrestricted. Denote the resulting real direction coordinates by $u_a$ at the three selected labels $a$. Their complementary labels have the same values.

## Cubic rows and integer coefficients

Use rows $z_i z_j u_a$ with $0\le i\le j<64$. The charge of a row is $v=\sigma_i+\sigma_j+\sigma_a$. Group rows modulo the lattice $2\mathbb Z^3S$. To check these groups, fix three independent columns $I$ of $S$, put $P=S_{:,I}$ and choose the integer matrix $R$ satisfying $PR=4I_3$. The verifier checks that identity directly. Equal keys
$$
 (v_I R \bmod 8,\ 4v-v_I R S)
$$
are precisely equal charges modulo this lattice. Subtract the two keys to see this, using also $RP=4I_3$.

For each pair of rows in a block take the product of one with the conjugate of the other. As in [the small-support proof](SMALL.md), sort the four base indices and two direction indices separately and identify conjugate terms. Conjugation changes only the base labels because $u$ is real. Keep all blocks, so the multiplicity of a triangular entry is $f_i f_j(1+\mathbf1_{i\ne j})$ in the notation of that proof. The sum of the multiplicities for a key is $N_k$.

No nonzero target coefficient is omitted. In any ordered term of $B$ choose one direction slot for each half. Either direction label may be the complement of its representative. This changes its sign vector by twice the representative up to sign. Balance therefore implies congruence of the two charges, after conjugating the second half. Changing the order of the slots within a species or conjugating the product does not affect this condition. The same reasoning holds for radial terms, which also have balanced lifts.

For one key add $C_i$ over all four choices of signs of the direction labels for which the six-slot array is balanced. Repeated labels still have four ordered choices. Call this sum $c_k$. The ordered radial coefficient of $\|x\|^4\|y\|^2$ vanishes unless the direction representatives coincide and the base labels cancel in pairs. When they do, the coefficient is $d_k/12$, with $d_k$ equal to one or two as in the small-support proof, since the direction norm is now $\sum u_a^2$. Put $d_k=0$ in the other cases. Thus the coefficient of the real part of the monomial in the target with margin ten millionths is
$$
 \frac{N_k}{12\cdot10^{12}}\bigl(12c_k-10^7d_k\bigr).
$$

The [verifier](verify_three.py) applies the integer square-factor test from [verify_small.py](verify_small.py) to these coefficients, counting each block once. In each case it proves that the sum of absolute errors is below one millionth. The real parts have modulus at most one on unit inputs, giving the bound by homogeneity.

Run `python -B -O verify_three.py` with NumPy. See the [recorded run](three-replay.txt).
