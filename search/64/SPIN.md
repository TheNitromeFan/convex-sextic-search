# How close can a nonpositive minimum be to a one-bit product?

Use the [64-variable sextic](NON_SOS.md), scaled by $f=10^{-12}F$, and $B(x,y)=D^2 f(x)[y,y]/30$. Take unit $x,y$. Single out any one bit and regard $x$ as a real $2\times32$ matrix $X$, using the isometry below. Let $w$ be the smaller eigenvalue of $XX^\mathsf{T}$. Its larger eigenvalue is $1-w$.

1. If $w\le 56/10^6$ in any bit then $B(x,y)>4/10^6$ for every unit $y$.
2. If $(x,y)$ globally minimizes $B$ on both unit spheres and $B(x,y)\le0$, then in **each** bit $w>0.00225$.

These statements impose different conditions. The second uses stationarity and does not certify all vectors with $w\le0.00225$.

## Two real rows

Permute the chosen bit to the last position. A 32-dimensional real vector $A$ has coordinates $A_j$ for $0\le j<32$, with $A_{31-j}=\overline{A_j}$ and $\|A\|^2=\frac12\sum |A_j|^2$. Write the two rows of $X$ as $A,D$ in this convention, using real and imaginary parts for the first 16 labels as the real row entries. The ambient coordinates are
$$
 z_{j+32b}=(A_j+i(-1)^b D_j)/\sqrt2.
$$
The conjugation rule holds and $\|x\|^2=\|A\|^2+\|D\|^2$. This real-linear isometry is onto by dimensions. A real rotation of the two rows multiplies each complex label by opposite phases for the two values of $b$. They cancel by column balance. The same simultaneous rotation in the base and direction preserves $B$.

Define the product tests
$$
 P(A,U)=B((A,0),(U,0)),\qquad
 Q(A,V)=B((A,0),(0,V)).
$$
Here and below pairs denote rows, and let $Q[A_1,A_2,A_3,A_4;V_1,V_2]$ be the separately symmetric polarization of $Q$. Both product tests are at least $h=479/10^6$ on unit pairs by [PRODUCT.md](PRODUCT.md). We will check
$$
 Q(A,V)\le q=33001/10^6
$$
on unit pairs as well.

## Upper bound on Q

Use the six-row order $A,A,V,A,A,V$ and five bits. For each ordered balanced array with sorted normalized column ranks $s$, its coefficient in $Q$ is
$$
 \frac{1}{4\cdot10^{12}}\sum_{j=0}^{9}
 (2\mathbf1_{v_2\ne v_5}-1)\,C_{i(s,j)},
$$
where $v$ is the column of rank $j$, positions start at zero, and $i(s,j)$ is the sextic class with that column appended. This is the transverse test in [PRODUCT.md](PRODUCT.md), permuting the rows so the directions occupy positions 2 and 5.

Use a quadratic form on ordered triples of the two base labels and one direction label. The second triple is conjugated. The seven-block argument of [NON_SOS.md](NON_SOS.md) now has six block types $k=0,\ldots,5$, because there are five bits. Each type occurs $32\binom5k$ times, choosing the $k$ varying positions and all complementations. Reduce by swapping the first two labels in each triple. Thus the representatives are words on $0,1,2$ of length $k$ that are lexicographically at most their images under swapping letters 0 and 1. Their multiplicities $d_i$ equal two except for the all-2 word of multiplicity one. For two such words the array consists of the columns $(e_{a_j},\mathbf1-e_{b_j})$ on varying positions and $(000111)$ elsewhere. Each $e_l$ is the three-entry unit vector at position $l$.

Let $G$ be the corresponding symmetric integer block of [spin_upper.json.gz](spin_upper.json.gz). Assign its entries, divided by $10^{16}$, to all occurrences of their representative pairs. With $D=\operatorname{diag}(d_i)$ the expanded block before scaling is orthogonally equivalent to $D^{1/2}GD^{1/2}$ together with a zero block. The verifier checks by integer elimination
$$
 0.0330005\cdot10^{16}D^{-1}-8G\succ0.
$$
The ordered triple vector has squared norm $8$ on unit inputs. Consequently the resulting polynomial is at most $0.0330005$. Average it over all bit flips and bit permutations. This preserves the bound.

To compare with $Q$, group by the four base-slot and two direction-slot permutations, independent bit flips and all five bit permutations. Row permutations within each species merely commute factors. For the averaged polynomial and for $Q$ the sum of the coefficients in a class multiplies the corresponding mean monomial. The verifier enumerates all $20^5$ ordered balanced arrays with multiplicities $32\binom5k d_i d_j$. It checks that the sum of absolute differences of these class totals is below $5/10^7$. Each mean has modulus at most one on unit inputs. This proves the stated upper bound.

## Mixed terms

For a real symmetric multilinear form the largest absolute value on unit arguments is attained with all arguments equal. Here is a short proof. Among maximizing tuples choose one maximizing the squared norm of their sum. Fix all but two entries $u,v$. The resulting symmetric bilinear form has operator norm bounded by the common maximum $M$ and attains it at $u,v$. If $M=0$ the claim holds. Otherwise the operator maps $u$ to $\pm M v$ and $v$ to $\pm M u$ with the same sign. Opposite entries cannot occur since replacing them by two copies of either sign of $u$ would increase the squared norm of the sum for at least one choice. For distinct remaining entries the unit vector in the direction $u+v$ is an eigenvector of eigenvalue $\pm M$. Two copies of it still give the maximum. This replacement increases the squared norm of the sum, since $u+v$ has nonnegative inner product with the sum of the other entries by the possibility of flipping both signs. Thus all entries coincide.

Apply this fact first to the four base slots and then the two direction slots. Every mixed value of $Q$ is bounded in absolute value by $q$ times the product of the six input norms. Also $f((A,0))=5Q(A,A)$, since rotating the two rows gives $f((A,tA))=(1+t^2)^3 f((A,0))$ and the coefficient of $t^2$ is $15Q(A,A)$. The same multilinear argument applied to the fully symmetric sextic on the first row gives $|P(A,U)|\le 5q$ on unit pairs.

Rotate the rows to make them orthogonal, with the larger first. Write
$$
 x=(A,zD)/\sqrt{1+z^2},\qquad \|A\|=\|D\|=1,\qquad
 z=\sqrt{w/(1-w)},\qquad y=(U,V).
$$
If $w=0$ the product bound suffices directly. Write $g(t)=B((A,tD),y)=\sum_{j=0}^4 c_jt^j$. A flip of the top bit changes the sign of the second row and preserves $f$. Swapping the rows also preserves it. Hence
$$
 f((A,D))=f((A,0))+f((D,0))+15Q(A,D)+15Q(D,A).
$$
Indeed only even powers of each row occur, and the coefficient with two second-row slots follows by differentiation. Differentiating this identity twice and dividing by 30 gives
$$
\begin{aligned}
 c_0&=P(A,U)+Q(A,V)\ge h,\\
 c_2&=6Q[A,A,U,U;D,D]+6Q[D,D,V,V;A,A]\le6q,\\
 c_3&=8Q[D,D,D,V;A,U]\le4q,\\
 c_4&=P(D,V)+Q(D,U)\le5q .
\end{aligned}
$$
We used $\|U\|^2+\|V\|^2=1$ and $2\|U\|\|V\|\le1$.

## Two consequences

At a nonpositive global minimum $m=g(z)/(1+z^2)^2$, stationarity gives $g'(z)=4z(1+z^2)m$. If $z\le19/400$ then
$$
 0\ge m(1+z^2)(1-3z^2)=g(z)-zg'(z)
 \ge h-q(6z^2+8z^3+15z^4)>0.
$$
This is impossible. Hence $w>0.00225$.

For arbitrary unit inputs set $a=0.135$ and $l=4120/10^6$. The [global lower bound](STATBOUND.md) gives $g(a)\ge-l(1+a^2)^2$. Subtract $(z/a)g(a)$ from $g(z)$ to cancel the unknown $c_1$. For $0\le z\le0.0075$ this gives
$$
 g(z)\ge h(1-z/a)-l(z/a)(1+a^2)^2
 -q\big[6z(a-z)+4z(a^2-z^2)+5z(a^3-z^3)\big].
$$
The right side decreases on this interval, since $z<a/2$. At the endpoint it still exceeds $(4/10^6)(1+z^2)^2$. This covers $w\le56/10^6$ and proves the first statement.

Run `python -B -O spin_verify.py` with `exact.py`, `data.py` and the compressed matrices in the same directory. The script checks the new upper bound and the scalar comparisons using Python integers and fractions. The two cited lower bounds require the separate product and stationary verifiers.
