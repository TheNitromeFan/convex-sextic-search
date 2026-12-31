# Quarter-turns on arbitrary subsets of bits

For the [specified sextic](NON_SOS.md) let $f=10^{-12}F$ and $B(x,y)=D^2f(x)[y,y]/30$. Write $J_j$ for the orthogonal operator multiplying label $z_v$ by $\mathrm i(-1)^{v_j}$. For $S\subseteq\{1,\ldots,6\}$ put $Q_S=\prod_{j\in S}J_j$, with the empty product the identity.

**Result.** For every $x$ and every multiple $y$ of $Q_Sx$,
$$
 B(x,y)\ge\frac{99}{10^6}\|x\|^4\|y\|^2.
$$
When $|S|$ is odd, the stronger bound with $199/10^6$ holds for **every** $y$ in the real span of $x,Q_Sx$. Thus the Hessian is positive definite away from the origin on each such two-dimensional restriction. The argument does not settle arbitrary directions in the full space.

The empty set and singletons follow from [the two-bit tangent result](TANGENT.md), and pairs from [finite two-bit rotations](TRANSPORT.md). We prove the remaining cases below. Reversing any of the individual quarter-turns only changes an overall sign.

## Scalar curvature polynomial

Put $s=|S|$. Permuting bits reduces to the first $s$ positions. In each ordered balanced six-row array of the definition, let
$$
 m=\sum_{a=1}^6(-1)^{\sum_{j\in S}v_{aj}}.
$$
Then the coefficient of the ordered array in $P_s(x)=B(x,Q_Sx)$ is
$$
 \frac{C_i}{10^{12}}\frac{(-1)^s(m^2-6)}{30}.
$$
Indeed the two direction slots can be chosen as any ordered pair of different rows by symmetry. Their factors of $\mathrm i^s$ multiply to $(-1)^s$, and the sum over distinct slots of the two signs is $m^2-6$. Complementing a bit column preserves $m^2$.

Let $r=\|x\|^2$ and use the exact targets
$$
 \begin{array}{c|c|c}
 s & \mu & T\\ \hline
 4,6 & 100 & P_s-\mu r^3/10^6\\
 3,5 & 200 & r(P_s-\mu r^3/10^6)/32 .
 \end{array}
$$
We compare each target with a sum of squared moduli. In each degree the basis consists of the mean monomials under row permutations, all independent bit flips, and bit permutations preserving the distinguished subset. For any term with a different distinguished subset of the same size, first relabel it to the standard subset. The means are real by simultaneous complementation and have modulus at most 1 for unit $x$.

## Counting the targets

Normalize columns by complementing those that start in 1. For the sextic, use the ten normalized columns from the definition, sorted separately inside and outside the chosen bits. Two lists $a,b$ of sizes $s,6-s$ have multiplicity
$$
 64\frac{s!(6-s)!}{\prod_i n_i(a)!\,\prod_i n_i(b)!},
$$
where $n_i$ counts rank $i$. This restores complements and permutations within each group. The sextic key identifies lists related by a permutation of all six *rows* after column normalization and sorting. For $r^3$ use three complementary pairs. The first three rows determine the rest and the first bit in each column can be fixed to zero. The weight per normalized choice is $64/8=8$ from $r=\frac12\sum_v z_v z_{63-v}$.

For the octic append one complementary pair to each sextic array with factor $1/64$. The same sextic multiplicities apply when all 64 choices for this pair are included. For $r^4/32$ use four complementary pairs with weight $64/(16\cdot32)=1/8$ per normalized choice.

For clarity, the octic key first ignores marked bits and constructs the 310 classes of [the scalar octic proof](POSITIVE.md). It retains a sorting permutation after a row permutation from a representative to each list. This transports the subset of marked bits back to the representative. For fixed representative, identify subsets under the permutations obtained from row operations preserving the sorted list and under swaps of equal columns. These operations preserve the marked mean. Conversely any transformation preserving that list arises from a row permutation followed by sorting, up to permutations of equal columns. The routine takes the least subset in the resulting orbit by repeatedly propagating minima. Thus the marked key is independent of choices. The verified numbers of classes for $s=3,4,5,6$ are respectively $2731,109,1072,27$.

## The squares and the exact error

Each record supplies an integer matrix $H$ and monomials or signed combinations $p_a$. Take the mean over the bit permutations and flips described above of
$$
 2^{-90}\sum_\ell\left|\sum_a H_{a\ell}p_a\right|^2.
$$
Add these means over the records to form $G$. The bit permutations average actual nonnegative polynomials. Permuting rows in a product only reorders identical scalar factors.

For $s=4,6$ a record chooses $p$ active marked bits and $q$ active unmarked bits, using the first available positions in each group. In a three-row array each active column has a single one, indicated by a letter from $0,1,2$. Other columns are zero. Use the words from the [cubic construction](NON_SOS.md) relabeled in order of first appearance. Each $p_a$ is the product of its three complex labels. For $p_a\overline{p_b}$, the second triple has all bits complemented, producing the balanced column ranks in the function called pattern in [exact.py](exact.py).

For $s=3,5$ the record includes a subset mask and the four-row states from [the octic construction](POSITIVE.md). A state of type 0 or 1 in a column uses one of $0110,1010,1100$. Type 2 uses a single one, and type 3 uses $0000$. If there are $b$ columns of types 0 and 1, sum the monomial over all flips of these columns with a minus sign per type 1 flip and divide by $2^{b/2}$. In the average of $p_a\overline{p_b}$, only the relative flips matter. Each relative choice occurs $2^b$ times, canceling the normalization. Conjugation complements the second state, so all columns are balanced.

The verifier uses integer products $HH^\mathsf T$, doubling the off-diagonal contributions since swapping two states conjugates the product. It expands $T$ and $G$ in the class means and checks by exact rational arithmetic that the sum of the absolute coefficient errors is less than $10^{-6}$ after multiplication by 32 for the octic, or without that multiplication for the sextic. Nonnegativity of $G$ gives $P_s(x)>(\mu-1)/10^6$ on the unit sphere. Homogeneity gives the stated estimates.

## The entire plane for odd subsets

For odd $s$, $Q_S$ is skew-symmetric, squares to $-I$ and preserves $f$ by balance. For unit $x$, put $x_\theta=x\cos\theta+Q_Sx\sin\theta$. The circle function $g(\theta)=f(x_\theta)$ has period $\pi/2$ and degree at most six. Hence $g=c+a\cos(4\theta+\phi)$ with $a\ge0$. Its normalized tangent curvature is
$$
 B(x_\theta,Q_Sx_\theta)=\frac{6g+g''}{30}
 =\frac c5-\frac a3\cos(4\theta+\phi).
$$
The preceding estimate with $h=199/10^6$ yields $c\ge5h+5a/3$. The binary form with circle values $5/3+\cos(4\theta+\phi)$ is convex. Its normalized radial entry is positive and its normalized Hessian determinant times 180 equals $20(1-\cos(4\theta+\phi))^2$, as follows by differentiation in the radial and tangent basis. The remaining circle constant $c-5a/3\ge5h$ multiplies the cube of the squared norm, whose normalized curvature at a unit point is at least $1/5$ on every unit direction. Adding gives the plane bound.

## Replay

Run `python -B -O verify_turns.py` with NumPy, [the verifier](verify_turns.py), [the octic helpers](verify_positive.py), [exact.py](exact.py), [data.py](data.py) and the archives for [three](turns3.json.gz), [four](turns4.json.gz), [five](turns5.json.gz) and [six](turns6.json.gz) bits. See [the replay](turns-replay.txt).

