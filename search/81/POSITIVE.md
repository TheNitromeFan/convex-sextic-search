# Global positivity in 81 variables

Let $F$ be the sextic defined in [the non-SOS proof](NON_SOS_81.md), with the exact integer array in `non81.py`. The following is a statement about values of $F$.

**Theorem.** For every nonzero real four-way tensor $X$ of shape $(3,3,3,3)$,
$$
F(X)>\frac{9}{1000}\|X\|^6 .
$$

## Eight-slot contractions

Use eight copies of $X$. For each of its four index positions choose a perfect matching of the slots $0,\ldots,7$. Identify the indices at the two ends of each edge and sum over their values in $\{0,1,2\}$. Average this polynomial over permutations of the four index positions. Write $E_a(X)$ for the result, where $a$ is the list of four matchings. Relabeling slots does not affect the pure polynomial. Sorting the matchings and quotienting by the seven adjacent transpositions of slots yields 299 classes. No linear independence of these classes is required.

For a unit $X$ every such contraction has modulus at most one. To see this, merge the eight tensors one pair at a time, contracting every common index between the two tensors being merged. Each step is a matrix product after reshaping, or an outer product if there are no common indices. In both cases the Frobenius norm of the result is bounded by the product of the input Frobenius norms. The final tensor is a scalar. Averaging preserves the bound. This argument also works for eight different inputs.

Adding the same new edge $(6,7)$ to each of the four matchings of a sextic contraction multiplies it by $\|X\|^2$. This gives the target expansion directly, with $\|X\|^8$ represented by four equal matchings.

## The nonnegative part

Group slots 0 through 3 as rows and slots 4 through 7 as columns. For a single mode each matching gives an $81\times81$ matrix of zeros and ones via its index equalities. The rational linear combinations $U^t_{rs}$ specified in `operators.py` have five types $t=0,\ldots,4$ and respectively $3,6,6,6,1$ possible state labels per type. The verifier builds the actual matrices and checks, for every pair of states,
$$
 (U^t_{rs})^\mathsf{T}=U^t_{sr},\qquad
 U^t_{r0}U^t_{0s}=g_t U^t_{rs},\qquad
 (g_0,\ldots,g_4)=(9,3,3,2,1).
$$
Thus $U^t_{rs}=(A^t_r)^\mathsf{T}A^t_s$ for $A^t_r=U^t_{0r}/\sqrt{g_t}$. This direct finite check avoids any assumption about a complete list of invariant operators.

A record of `positive.json.gz` gives four types, a list of four-component states $r$, and a rectangular integer factor $H$. Regroup $X^{\otimes4}$ by mode, writing the result as $u$. Set $A_r=\bigotimes_{j=1}^4 A^{t_j}_{r_j}$. The mode average of
$$
 2^{-80}\sum_\ell\left\|\sum_r H_{r\ell} A_r u\right\|^2
$$
is nonnegative. Expanding each square with the displayed operator identities gives its coefficients in the $E_a$. This is the Gram computation in the script. Let $S$ denote the sum over the 70 records.

## Zero identities and error

Each determinant record picks four distinct left slots and the complementary four right slots in one mode. Fix the matchings in the other three modes. Alternately sum over all bijections from the left slots to the right slots, with determinant signs. Before summation over tensor entries, the alternating sum is the determinant of the $4\times4$ matrix of Kronecker deltas between the two lists of indices. It has rank at most three because it factors through $\mathbb R^3$. Therefore the resulting polynomial, also after mode averaging, is zero. Write $Z$ for the sum of these identities with the supplied integer numerators divided by $2^{48}$.

The [verifier](verify_positive.py) subtracts coefficient vectors to check
$$
 \|X\|^2 F(X)-m\|X\|^8=S(X)+Z(X)+\sum_a e_a E_a(X),
 \qquad m=\frac{1957528161}{200000000000}.
$$
It uses a common integer denominator and checks the bounds on fixed-width intermediate arithmetic. The [replay](positive_log.txt) gives
$$
 \sum_a |e_a| =
 \frac{220596666259653788776526421797609}
 {18743072570509621853159424000000000000}.
$$
On the unit sphere $F\ge m-\sum |e_a|>9/1000$. Homogeneity finishes the proof.

## An SOS consequence

The polynomial $\|X\|^2(F-(9/1000)\|X\|^6)$ is SOS. Indeed split an eight-slot contraction into two groups of four and contract the internal edges of each group. Write the resulting tensors, with their remaining indices in corresponding order, as $U$ and $V$. The contraction equals $\langle U,V\rangle$. The differences $\|X\|^8-\|U\|^2$ and $\|X\|^8-\|V\|^2$ are SOS. At every merge the identity
$$
 \|A\|_F^2\|B\|_F^2-\|AB\|_F^2
 =\sum_{i,j}\sum_{k<l}(A_{ik}B_{lj}-A_{il}B_{kj})^2
$$
gives the claim inductively, since products of SOS polynomials are SOS. Adding $\|U\pm V\|^2$ to the two differences and dividing by two proves $\|X\|^8\pm E_a$ is SOS after averaging. Absorb each signed residual term with this identity and use $m-\sum|e_a|>9/1000$.

## A small extension of the restricted Hessian bound

Let $\mathcal U$ be the set of unit tensors in the family and symmetry orbit of [the curvature proof](LARGE_81.md). For unit $X,V,Y$, the multilinear contraction bound and a telescoping difference in the four base slots give
$$
 |h_F(X,Y)-h_F(V,Y)|\le 20\left(\sum_i |c_i|/10^{12}\right)\|X-V\|.
$$
Here $h_F=D^2F/6$, and the factor 20 comes from 5 times four slots. Consequently the Hessian is positive definite also at unit points at distance strictly less than $\mu/(20\sum_i|c_i|/10^{12})$ of $\mathcal U$, where $\mu=8308/10^9$. This is a local conclusion. The global positivity theorem above does not give a global Hessian bound.

