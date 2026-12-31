# Positive curvature in the witness direction for all base points

The form $F$ has the [ordered sextuple definition](NON_SOS.md). Set
$B(x,y)=D^2F(x)[y,y]/(30\cdot10^{12})$.
This note analyzes the direction giving the lowest observed value of $B$ in the search. The argument allows the base point to range over all 64 variables.

## The fixed direction

Let $\ell(j)=4|j\bmod8|+|\lfloor j/8\rfloor|$, with bars denoting the number of one bits. In complex coordinates take $w_j=b_{\ell(j)}$, where the first eight $b_i$ have the following real and imaginary parts in order.

| $i$ | Real | Imaginary |
|---|---:|---:|
|0|−3446827|−3492968|
|1|832470|272033|
|2|486792|−1560281|
|3|163244|37319|
|4|863749|144721|
|5|−1488212|1911981|
|6|−517709|−38857|
|7|4506|1634450|

Set $b_{15-i}=\overline{b_i}$ and normalize the associated real direction to unit length, calling it $y_0$.

**Theorem.** For every $x\ne0$,
$$
 B(x,y_0)>0.00032820\|x\|^4.
$$
The same inequality holds after any symmetry of $F$ is applied to the direction. The [integer witness](witness.py) together with this lower bound gives
$$
 0.00032820<\min_{\|x\|=1}B(x,y_0)<0.00032824539.
$$
Global convexity requires $B(x,y)\ge0$ with both arguments unrestricted. The theorem covers one orbit of directions.

## Real coefficients

Index real orthonormal coordinates by six-bit labels and write
$$
 z_j=2^{-5/2}\sum_a i^{|a|}(-1)^{a\cdot j}X_a .
$$
The characters are orthogonal, and the complementary labels give conjugate values. Thus $\sum_{j<32}|z_j|^2=\|X\|^2$. In these coordinates the unit direction has entries $V_a/\sqrt{V^TV}$, where
$$
 V_a=(-i)^{|a|}\sum_j(-1)^{a\cdot j}w_j.
$$
All entries are real integers and $V^TV=12800000954488448$.

Write $M$ for the six-index coefficient array whose indices are the ten complementary pairs of balanced column words. An entry is the integer $C_i$ of its class. For an even six-bit column $u$ and a balanced column $v$ put
$$
 A(u,v)=(-1)^{u\cdot v+|u|/2}.
$$
Substitution of the real coordinates into the ordered sextuple formula cancels odd columns by the sum over $v$ and its complement. Even columns contribute twice the indicated sign. Complementing $u$ leaves the sign unchanged since $|v|=3$. Hence applying the $16\times10$ matrix $A$ on all six axes gives an integer array $P$ of coefficients up to the common factor $2^6(2^{-5/2})^6=1/512$.

To obtain $B$, replace the last two factors by direction entries. Every ordered choice is equivalent by symmetry and $6\cdot5$ cancels the derivative normalization. For a quartet $(a,b,c,d)$ the ordered coefficient is
$$
 c_{abcd}=\frac{\sum_{m=0}^{63}P[a,b,c,d,m,n]V_mV_n}
                    {512\cdot10^{12}V^TV},\qquad
 n=a\oplus b\oplus c\oplus d\oplus m.
$$
Here the bracket takes the six columns of the array with the indicated rows. The exclusive or condition makes every column even.

## Checking the certificate

Let $G=S_3\times S_3$ act by permuting bits within the two triples. Both the direction and the quartic are invariant. Partition the ordered quartets by permutations of the four slots and by $G$. There are 33,963 classes. Write $N_j$ for the number of ordered quartets in class $j$.

Use the vector $p(X)=(X_aX_b)_{0\le a\le b<64}$ in lexicographic order. The integer matrix $L$ in [factor.npz](factor.npz) has 2,080 rows and 985 columns. Define
$$
 S(X)=\frac1{|G|\,2^{62}}\sum_{g\in G}\|L^Tp(gX)\|^2 .
$$
This is nonnegative. The sum of coefficients in a class is unchanged by averaging. To compute it, sum $(LL^T)_{(a,b),(c,d)}$ over all ordered pairs of rows belonging to that class, then divide by $2^{62}$. The verifier separately counts $N_j$ by giving each unequal pair multiplicity two and each equal pair multiplicity one.

Set $t=0.00032824$. Compute the class totals $e_j$ of
$B(x,y_0)-t\|X\|^4-S(X)$. For the radial term the ordered coefficient of a sorted quartet is zero unless $a=b$ and $c=d$, in which case it is $(1+2\mathbf1_{a=d})/3$.
Distribute the residual uniformly over each class. This preserves the polynomial because both sides are invariant, and gives an ordered coefficient tensor of squared Euclidean norm $\sum_j e_j^2/N_j$.
The [integer verifier](direction_verify.py) checks
$$
 \sum_j e_j^2/N_j < (4\cdot10^{-8})^2 .
$$
It uses common denominators and arbitrary precision integers for the totals. The matrix products use signed 64-bit arithmetic. Each transformed coefficient has absolute value at most $10^6\max_i|C_i|\le 10^{16}$, and each partial row product of $L$ is bounded by the largest squared row norm, checked to be below $2^{62}$. Cauchy–Schwarz against $X^{\otimes4}$ bounds the residual by $4\cdot10^{-8}\|X\|^4$ for nonzero $X$. Subtracting this from $t$ proves the claim.

## Directions excluded at a minimum

Suppose a unit pair minimizes $B$ with nonpositive value. For that $x$, $y$ is an eigenvector of the symmetric matrix representing $B(x,\cdot)$ with eigenvalue at most zero. Every eigenvalue is at most $0.19$ by the [global upper bound](BOUNDS.md). Splitting a symmetry image $v$ of $y_0$ parallel and perpendicular to $y$ gives
$$
 0.00032820 < B(x,v) \le 0.19(1-|\langle v,y\rangle|^2).
$$
Thus every such $v$ is separated from a nonpositive minimizing direction by a sine of angle greater than $0.0415$. This last statement concerns minimizing directions only.

