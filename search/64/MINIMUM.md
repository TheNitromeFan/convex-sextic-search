# The exact minimum and all equality cases

Put $r=\|x\|^2$, $D=10^{12}$. For the [64-variable form](NON_SOS.md),
$$
   F(x)\ge M r^3,\qquad M=22975962415.
$$
Equality for unit $x$ holds on precisely one symmetry orbit. A representative has $z_0=z_1=z_2=z_3=1/2$, with all other independent coordinates zero. The symmetries are permutations, flips and independent circle rotations of the six bits. Every minimizing base has positive curvature in every nonzero direction by [the tied-bit estimate](ALIGNED.md).

## The certificate

The [replay](minimum-replay.txt) of [verify_minimum.py](verify_minimum.py) verifies the exact polynomial identity
$$
 \frac{r}{32D}(F-M r^3)
 =\frac{1}{d}\sum_{\text{records}}\mathbb E_{\sigma}
    (N^\mathsf T p(\sigma x))^*Y(N^\mathsf T p(\sigma x)),
 \qquad d=307200000000000000000000.
$$
The average is uniform over permutations and flips of bit positions. Each of 74 records in [minimum.json.gz](minimum.json.gz) contains integer matrices $N,Y$, a list of states and six types. Use the four-bit column words and signs of [the octic construction](POSITIVE.md) to build the vector $p$. Types 0 and 1 use $0110,1010,1100$, type 2 uses $1000,0100,0010,0001$, and type 3 uses $0000$. A state indexes the lists from zero. Use the four rows as labels and multiply their $z$ coordinates. Sum over all flips of columns of types 0 and 1, with a minus sign for each flipped type 1, then divide by the square root of the number of patterns.

Numerical Cholesky suggests integers $W$. The verifier checks symmetry, positive diagonal and strict diagonal dominance of $2^{96}Y-dWW^\mathsf T$ using exact integer products. This proves $Y\succ0$. It expands $NYN^\mathsf T$ in all 310 octic classes by relative flips as in the octic construction, comparing each sum against the exact target by cross multiplication. The target uses the ordered sextic with one complementary pair appended and the radial term with four complementary pairs, now with the stated $M$. The residual is exactly zero. Divide by $r>0$ to conclude. At zero both sides vanish.

For the proposed vector only two low bit columns and one repeated high column need to be chosen. Each has ten normalized balanced possibilities and two orientations. Summing with weight $2^3/2^6$ gives $M$.

## Why equality requires a two-dimensional face

At equality all entries of $N^\mathsf T p$ vanish at every bit permutation and flip. The verifier checks the following records with $N=I$. Each star independently denotes type 0 or 1.

| Types | Included states |
|---|---|
| $222333$ | $000000,001000,012000$ |
| $\ast22333$ | $003000$ |
| $\ast\ast2233$ | $000000$ |

For any listed state the unsigned quartic monomial itself must vanish. Summing the equations over every star choice cancels all nonempty flip patterns. Column flips of the input remain available. Permuting the four rows leaves the product unchanged.

Flip bits so label $0$ lies in the support. Identify each label with its set of one-bits. We may use the complement of any supported label since conjugation preserves support. There is no supported label $A$ of size three, as rows $0,0,0,A$ give the first state in the table. Hence each supported complementary pair has a unique representative of size at most two.

If representatives $A,B$ have union of size three and are disjoint, the rows $0,0,A,B$ give the second state of the first line. If they intersect and their union has size three, both have size two. The same rows have one balanced column, two distinct singleton columns and three zero columns. The balanced column marks exactly the two singleton rows. Flipping the balanced column and permuting rows gives state $003000$ of the second line. If the union has size four the sets are disjoint pairs. Use rows $0,0,A,B^c$. There are two equal balanced columns, two equal singleton columns and two zero columns. Flipping both balanced columns gives the third line after a row permutation. Each case contradicts nonvanishing of the product.

If a pair of bits occurs as a representative, every representative is therefore contained in that pair. If there are only singletons and the empty set, three distinct singletons together with the empty set are excluded by state $012000$. Thus after symmetry only labels $0,1,2,3$ and their complements can occur.

## Equality on the face

Write $a,b,c,e$ for the four independent coordinates in that order. Type $223333$ has exactly states $000000,010000$ and $N=(-1,1)^\mathsf T$. Hence $a^2(ae-bc)=0$. We have arranged $a\ne0$. The $2\times2$ array of these coordinates has rank one, so write $z_{2i+j}=A_i B_j$ with both complex vectors of norm one.

On this array $F$ is separately affine in
$$
  P=|A_0 A_1|^2,\qquad Q=|B_0 B_1|^2.
$$
Indeed the four high columns coincide, selecting three factors and three conjugate factors. Balance on each low bit forces the same counts of each value in the two triples. Thus the value is separately homogeneous of degree three in the two squared moduli of each vector. Independent bit flips make these polynomials symmetric. Where the squared moduli sum to one, symmetric cubics are affine in their product.

The corners of $[0,1/4]^2$ correspond to zero, one or two free bits of equal amplitudes with the remaining bits tied. For $k$ free bits the verifier sums over $k+1$ normalized columns with the last one repeated $6-k$ times and weight $2^{k+1-3k}$. The values for $k=0,1,2$ are $134808669940$, $50227366195$ and $M$. Bilinear interpolation proves that only $(1/4,1/4)$ attains $M$. Both vectors therefore have entries of equal modulus. Bit rotations of the two low bits can remove both relative phases, and a high-bit rotation removes the common phase. This proves the orbit description.

~~~sh
python -B -O verify_minimum.py
~~~

