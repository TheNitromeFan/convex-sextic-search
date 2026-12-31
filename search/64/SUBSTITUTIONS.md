# Why a family of direction substitutions fails

Use the [ordered 64-variable form](NON_SOS.md), write $\bar i=63-i$ on labels, and impose $z_{\bar i}=\overline{z_i}$. Use $w$ for the complex coordinates of the Hessian direction. Put $H=D^2F(x)[y,y]/30$ so that $H=10^{12}B$.

For any six-bit mask $s$, introduce 64 real parameters in conjugate pairs $u_{\bar j}=\overline{u_j}$ and substitute
$$
 w_j=z_{j\oplus s}u_j.
$$
Here $\oplus$ is bitwise exclusive or. Denote the resulting polynomial by $H_s$. This would give a global test of convexity if successful. Whenever all $z_j$ are nonzero one can realize any direction by dividing componentwise. These base points form a dense set, so nonnegativity of $H_s$ is equivalent to convexity of $F$.

**Theorem.** For every $s$, $H_s$ is outside the real SOS cone. This statement leaves open whether $H_s$ is nonnegative.

For $s=0$ the choice $u_j=1$ gives $H_0=F$ by homogeneity. See the [exact non-SOS certificate](exact.py). Bit permutations identify masks with the same number of set bits. It remains to handle $s=2^k-1$, $1\le k\le6$.

## The smaller space of possible summands

The bidegree in $(x,u)$ is $(6,2)$. If the polynomial is a sum of real squares, every summand before squaring is bihomogeneous of bidegree $(3,1)$. This follows by separately taking the lowest and highest powers under scaling each argument. The extreme nonzero coefficient in a sum of real squares cannot cancel.

Write a possible summand as $\sum_i u_i f_i(z)$ over the complexified coordinate basis. Fix $i$ and let $u$ vanish outside $i,\bar i$. At $z_{i\oplus s}=0$ the direction vanishes. Every real summand vanishes there. Varying the two real coordinates in $u_i$ independently implies that $f_i$ vanishes when both real coordinates of $z_{i\oplus s}$ vanish. The same polynomial identity holds after complexification. Thus each of its monomials contains $z_{i\oplus s}$ or $z_{\overline{i\oplus s}}$.

Consequently only rows $u_i z_d z_a z_b$ with such a factor are needed. Enumerate $0\le a\le b<64$ and either

* $d=i\oplus s$, called the first kind, or
* $d=\overline{i\oplus s}$, with neither $a$ nor $b$ equal to $i\oplus s$.

This lists the eligible monomials once, including those with repeated labels.

## A separating functional

For a label $a$ let $\chi(a)$ be the vector of six signs $(-1)^{a_j}$. Give $z_a$ this weight and $u_i$ weight $\chi(i)-\chi(i\oplus s)$. A row has weight
$$
 t=\chi(i)-\chi(i\oplus s)+\chi(d)+\chi(a)+\chi(b).
$$
The substituted direction has the original weight $\chi(i)$. Every monomial of $H_s$ has weight zero by balance. Conjugation negates weights.

For each $k$, the [data](substitutions.json.gz) give real integer values of a complex-linear functional $L$ on orbits of monomials of bidegree $(6,2)$. Set it to zero on nonzero weights and on any unlisted orbit. Use the following equivalences.

* Permute the six base slots and interchange the two parameter slots.
* Flip arbitrary bit positions simultaneously on all eight labels.
* Permute bit positions within the first $k$ bits and within the rest.

The compressed key contains seven six-bit labels in increasing order of bit significance. The low six labels are base slots, the seventh is the second parameter slot, and the first parameter slot is zero. To normalize arbitrary labels, flip the positions where the first parameter label has ones. This makes it zero. Swapping the two parameter slots then renormalizing complements exactly the base columns where the normalized second parameter label has a one.

The verifier expands all $6!\cdot2$ slot choices on each key. It sorts the six columns within the two bit groups, using an integer code per column with the six base bits in positions zero through five and the second parameter bit in position six. It checks that coinciding codes receive identical values. This defines $L$ consistently. Complementing all bits implements conjugation. Hence $L$ takes real values on real polynomials.

## Checks and conclusion

On the eligible rows form the Hermitian matrix $A_{pq}=L(p\overline q)$. The matrix vanishes between different weights. The weight entries are odd, so bit flips and the permitted permutations reduce them to positive entries sorted separately within each group. These operations preserve the eligible rows and $L$. The [verifier](verify_sub.py) enumerates all the resulting blocks, including the rows of the second kind.

For each representative block the verifier establishes strict positive definiteness. Floating point provides a candidate integer matrix $D$ only. The actual check proves that $2^{21}A-DD^\mathsf T$ has positive diagonal exceeding the sum of absolute off-diagonal entries in each row. All products and comparisons in this test are integral. The entry bound $|A_{ij}|<2^{36}$ and the checked bound $2^{60}$ on squared row norms of $D$ keep all partial dot products and residual entries within signed 64-bit arithmetic. Off-diagonal residuals below $2^{52}$ in absolute value and block orders at most 700 keep their absolute row sums in range.

It remains to pair $L$ with $H_s$. Only first-kind rows are used for this calculation. Each such row is a substituted product $w_i z_a z_b$. Give it multiplicity one if $a=b$, two otherwise. Pairing rows $p,q$ of equal weight with conjugation of the second reproduces the balanced ordered sextuples in $H$ prior to substitution. Retrieve $C$ by the original six-slot class rule applied to $i,\bar i',a,b,\bar a',\bar b'$. Multiply by both row multiplicities and by two for off-diagonal entries of the triangle. The orbit size of the weight contributes the factor $64$ times the two multinomial counts of its sorted bit groups. The total multiplicity is checked to be $20^6$. The verifier sums these integer coefficients times $A_{pq}$ using arbitrary precision and obtains a strictly negative result for each $k$.

For every possible real summand $g$, the block test gives $L(g^2)=L(g\overline g)\ge0$. This contradicts $L(H_s)<0$ in any proposed SOS representation. No assertion that $L$ is evaluation at a real point is needed or implied.

