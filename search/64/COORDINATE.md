# Curvature when one complex coordinate is large

Use the [64-variable sextic](NON_SOS.md), $r=\|x\|^2$, $s=\|y\|^2$, $z=z(x)$, $w=z(y)$ and $B=D^2F(x)[y,y]/(30\cdot10^{12})$.

**Theorem.** If some $|z_j|^2\ge0.78r$, then $B(x,y)\ge0.000049\,r^2s$ for every $y$.

Simultaneous bit flips on both arguments preserve $B$ and can send the selected label to zero. Work with this label and let
$$
 \Delta=|z_0|^2-\frac{780}{2000}\sum_{j=0}^{63}|z_j|^2=|z_0|^2-0.78r.
$$
The group used below consists of permutations of the six bit positions and simultaneous complementation of all six bits. This smaller group preserves $\Delta$. Write $\mathcal A$ for its uniform averaging operator.

## Nonnegative terms

Arrange the six slots in the order $z,z,w,z,z,w$ and use a triple product $z_i z_j w_k$ for a row of the first family of matrices. In a block, prescribe the six bitwise sums of $(i,j,k)$ as a vector $h$ with entries in $\{0,1,2,3\}$. Use one representative for each orbit of $h$ under permutations and $h\mapsto3-h$. For each representative take one row per unordered base pair with its direction label. Write $p_h$ for the vector of triple products.

For the second family use $q_h$ consisting of the products $z_i w_j$ with their bitwise sums prescribed by $h$. These sums belong to $\{0,1,2\}$ and the complementary vector is $2-h$. The functions in [cap.py](cap.py) fix the exact ordering of representatives and rows.

With the integer matrices from [coord780.npz](coord780.npz) form
$$
 S=2^{-64}\mathcal A\left[
 \sum_h\|L_h^\mathsf T p_h\|^2+
 \Delta\sum_h\|K_h^\mathsf T q_h\|^2\right].
$$
The norm is the complex Euclidean norm and each sum uses its own family. Hence $S\ge0$ when $\Delta\ge0$. Our target is $B-r^2s/20000$.

## Coefficient verification

The terms in each squared norm are balanced. Indeed conjugation complements each label in the second copy, while the original two rows have the same column sums. In the second family, the factor $\Delta$ inserts a complementary pair of base labels in slots one and four.

Collect ordered sextuples into classes under the averaging group, permutations of the four base slots and permutations of the two direction slots. Use all 20 balanced six-bit columns. Sorting the columns accounts for bit permutations. To generate a class the verifier permutes slots of like kind and optionally complements all columns at once. There are 2,456 classes. For each distinct sorted multiset of columns in a class, add $6!/\prod_i m_i!$ to its count, where $m_i$ are its multiplicities. The class counts $N_j$ sum to $20^6$.

The following rules compute class totals.

* For $B$ the total is $N_j C_{i(j)}/10^{12}$, by symmetry of the original six factors.
* For $r^2s$ use $8r^2s=\sum_{i,j,k}|z_i z_j w_k|^2$. Each diagonal row in the first family contributes its orbit size in $h$ times its base-pair multiplicity, divided by eight. The multiplicity is one for identical base labels and two otherwise. The verifier independently enumerates the ordered sextuples by pairs of rows in these same blocks and checks every $N_j$.
* For $S$, averaging preserves class totals. In the first family, add each entry of $L_h L_h^\mathsf T$ to its class. For the second, insert the pair $(j,63-j)$ for each $0\le j<64$ and multiply the entry of $K_h K_h^\mathsf T$ by $\mathbf1_{j=0}-780/2000$. The common factor is $2^{-64}$. Each off-diagonal entry counts twice when using one triangle. These products come directly from the representative blocks in $S$, so their only group operation is averaging.

Let $e_j$ be the resulting totals of $B-r^2s/20000-S$. All three polynomials are invariant. Averaging the coefficients uniformly within a class therefore represents the same polynomial. The [verifier](verify_coord.py) uses arbitrary precision integers for the Gram products, residuals and common-denominator test
$$
 64\sum_j e_j^2/N_j < 10^{-12}.
$$
The norm of the ordered monomial tensor $z\otimes z\otimes w\otimes z\otimes z\otimes w$ is $8r^2s$. Cauchy–Schwarz bounds the absolute residual by $10^{-6}r^2s$. Since $\Delta\ge0$ in the claimed region, the theorem follows by subtraction.

