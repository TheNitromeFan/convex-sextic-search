# Two real tensor coordinates in the direction

Use the [specified sextic](NON_SOS.md) and $B(x,y)=D^2F(x)[y,y]/(30\cdot10^{12})$.
Identify $x$ with a **real** tensor $X\in(\mathbb R^2)^{\otimes 6}$ by
$$
 z_j=2^{-5/2}\sum_{a=0}^{63} \mathrm i^{|a|}(-1)^{a\cdot j}X_a.
$$
Bits index the factors, $|a|$ counts ones and the dot product uses bits. Use $Y$ for the direction $y$ by the same rule. This is an isometry since the characters are orthogonal and the complementary coordinates are conjugates, so $\sum_j|z_j|^2=2\|X\|^2$. Both real spaces have dimension 64.

**Claim.** Suppose $Y$ is supported on two labels differing in $k$ bits in *some* real orthonormal product basis. On unit spheres, for every $x$,
$$
 B(x,y)>
 \begin{cases}
 849/10^6 & 1\le k\le5,\\
 199/10^6 & k=6 .
 \end{cases}
$$
Either coefficient can vanish. In particular a direction factoring as four real vectors and one arbitrary real two-bit tensor satisfies the first bound by a singular value decomposition on those two bits.

An orthogonal rotation in any single real bit multiplies the complex coordinates by phases $e^{\pm\mathrm i\theta}$ according to that bit. These phases cancel by balance. A reflection in the first coordinate axis flips the corresponding bit of the complex label, preserving balance and the class. Thus any choice of the real product basis is allowed if applied to both arguments. The real basis vectors in each bit may also be exchanged, translating all real labels by a fixed bitwise XOR mask. Use these translations and bit permutations to take the direction support to $\{0,d\}$ for $d=2^k-1$.

## Real coefficients

In a term with ordered slots $X,X,X,X,Y,Y$, write $b_1,\ldots,b_6$ for the binary columns of its six real labels. Independent complementation of the balanced complex columns cancels all terms having any odd-weight $b_j$. For an even column $b$ and a normalized balanced column $c$ in the definition of $F$, put
$$
 A(b,c)=(-1)^{|b|/2+b\cdot c}.
$$
The ordered coefficient of $B$ is $P/(512\cdot10^{12})$, with
$$
 P=\sum_{c_1,\ldots,c_6} C_{i(c_1,\ldots,c_6)}\prod_{j=1}^6 A(b_j,c_j).
$$
The factor $1/512$ is $2^{-15}2^6$ from the six transforms and the independent complements. Full symmetry of the ordered sextic gives the two direction slots with exactly the stated normalization. The ordered coefficient of $\|X\|^4\|Y\|^2$ is $R/3$, where $R$ counts the three matchings of the four base slots that pair equal labels, multiplied by the indicator of equal direction labels.

Average each monomial over translations by $0,d$ and permutations of bits within the first $k$ and the remaining $6-k$ separately. Denote the mean by $E_\alpha$. Permutations of the four base slots and swapping the two direction slots have no effect on the monomial. The following gives the class $\alpha$.

* Translate both arguments so that the first direction label is zero. The second is $ed$ for $e\in\{0,1\}$.
* Try the 24 orders of base slots. In each column record the integer encoded by the first three base bits. The fourth bit is fixed by even parity. Sort the codes separately in the two bit groups. For $e=1$ allow complementing all first-group codes $q\mapsto7-q$ at once, which accounts for reversing the direction slots before normalizing.
* Keep $e$ and the least such pair of sorted lists in the ordering used by the verifier. A sorted length-$r$ list is encoded by the combinatorial rank $\sum_{j=0}^{r-1}\binom{q_j+j}{j+1}$.

The function `prep` computes the coefficients by six integer matrix multiplications. Each partial sum is bounded by $10^6\max_i |C_i|<10^{16}$. Let $N_\alpha$ count ordered terms of the class. The target in the verifier is
$$
 B-\frac{M}{10^6}\|X\|^4\|Y\|^2
 =\sum_\alpha N_\alpha
 \frac{3P_\alpha-512\cdot10^6 M R_\alpha}{3\cdot512\cdot10^{12}}E_\alpha,
 \qquad M=850\ (k<6),\quad M=200\ (k=6).
$$

## Verification by squares

For a six-bit mask $h$, let $V_h$ contain all $X_a X_b Y_c$ with $a\le b$, $c\in\{0,d\}$ and $a\oplus b\oplus c=h$. Products of two such rows are even in every column. Conversely every ordered even array is obtained by putting its first two bases and first direction in one row and its other three slots in the other. If $i,j$ count the set bits of $h$ in the two groups, a translation by $d$ replaces $i$ by $k-i$. Use one representative for each $0\le i\le\lfloor k/2\rfloor$ and $0\le j\le6-k$. Its multiplicity is
$$
 \theta=\binom{k}{i}\binom{6-k}{j}(1+\mathbf1_{2i<k}).
$$
A row $u$ has multiplicity $f_u=1+\mathbf1_{a\ne b}$. Hence a triangular pair $u,v$ contributes $\theta f_u f_v(1+\mathbf1_{u\ne v})$ to the count $N_\alpha$. The verifier checks the total $4\cdot64^3$ and the sum of the radial counts.

For each representative the script computes an integer matrix $L_h$. Let $S$ be the sum over representatives of the symmetry averages of
$$
 2^{-70}\|L_h^\mathsf T V_h\|^2 .
$$
This is nonnegative. Its coefficient on $E_\alpha$ is found by adding the entries of $2^{-70}L_h L_h^\mathsf T$ for all ordered row pairs of class $\alpha$ in the representatives. The factors already contain all scale choices. No further orbit weight is used for $S$.

If subtracting $S$ from the target leaves coefficients $\epsilon_\alpha$, the script verifies
$$
 \sum_\alpha \epsilon_\alpha^2/N_\alpha<10^{-12}.
$$
For unit arguments, $\sum_\alpha N_\alpha E_\alpha^2\le1$ by averaging squares, then including all ordered arrays regardless of column parity. Cauchy–Schwarz bounds the absolute error strictly below $10^{-6}$, proving the claim. Floating point is used only to propose the factors. Their products and all final coefficient checks use unbounded integers and exact fractions.

Run `python -B -O verify_real_pair.py` with NumPy 2.x and the same `exact.py` and `data.py` as the other proofs.

## The same bound for two coordinates in the base

Suppose instead that $X$ is supported on two real tensor labels $a,b$ in the same kind of basis, with $a\ne b$. Put $d=a\mathbin{\mathrm{xor}} b$. Even column parity forces the two direction labels $c,e$ in any contributing term to satisfy $c\mathbin{\mathrm{xor}}e\in\{0,d\}$. The Hessian therefore splits into blocks supported on the 32 pairs $\{c,c\mathbin{\mathrm{xor}}d\}$. The direction bound applies to every block with the same number of differing bits. Summing over the orthogonal blocks proves the identical lower bound for every unit direction at this base.

## Separation of a minimizing direction

If $y$ is a unit eigenvector of the normalized Hessian at a unit $x$ with eigenvalue $\lambda\le0$, put $\delta=\operatorname{dist}(y,E)^2$ for any one of these two-dimensional real direction spaces. When $\delta<1$ the normalized projection $v$ of $y$ on $E$ has $|\langle v,y\rangle|^2=1-\delta$. The [global upper bound](TILT.md) gives
$$
 B(x,v)\le (1-\delta)\lambda+\delta U\le\delta U,\qquad
 U=889863609913/6400000000000 .
$$
Consequently $\delta>0.0061$ for $k<6$ and $\delta>0.00143$ for $k=6$, also true if $\delta=1$. This applies in particular at a nonpositive global minimum. It leaves directions outside these neighborhoods unresolved.
