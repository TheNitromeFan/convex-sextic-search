# A 32-dimensional family of base points in the 64-variable problem

Use the real sextic $F$ and its complex coordinates from [NON_SOS.md](NON_SOS.md). Write
$$
 B(x,y)=\frac{D^2 F(x)[y,y]}{30\cdot 10^{12}}.
$$
Choose any bit $i$. Suppose $z_{j\mathbin{\mathrm{xor}}2^i}=z_j$ for every $j$. This condition defines a 32-dimensional real linear subspace. Then for **all** $y\in\mathbb R^{64}$,
$$
 B(x,y)\ge \frac{479}{10^6}\|x\|^4\|y\|^2 .
$$
The same holds after applying any symmetry of $F$ to the subspace. This includes arbitrary rotations in the chosen bit.

## Reducing the direction to two cases

Permuting bits, take the distinguished bit to be the highest one. Write
$$
 z_{j+32b}=Z_j/\sqrt2,\quad 0\le j<32,\quad b\in\{0,1\},\quad
 Z_{31-j}=\overline{Z_j}.
$$
The norm is $r(Z)=\tfrac12\sum_{j=0}^{31}|Z_j|^2=\|x\|^2$. Flipping the high bit fixes $x$ and preserves $B$ when applied to both arguments. The two orthogonal eigenspaces of this flip have zero cross term in the quadratic form in $y$. Test them separately using
$$
 w_{j+32b}=\frac{\mathrm i^\epsilon (-1)^{\epsilon b} W_j}{\sqrt2},
 \qquad W_{31-j}=\overline{W_j},\qquad \epsilon=0,1 .
$$
Both cases satisfy the original conjugation convention, and $\|y\|^2=r(W)$. Write the resulting value of $B$ as $B_\epsilon(Z,W)$.

## Coefficients of the two tests

Because the ordered-array formula is symmetric in its six slots, replacing the final two factors by $w$ gives the Hessian divided by 30. For a balanced six-row array on the five low bits let $s$ be its sorted list of five column ranks after complementing columns beginning with 1. For a normalized sixth column $v$ let $i(s,v)$ be the original sextic class index after appending $v$. Index slots starting at zero. The coefficient for this low-bit array is
$$
 \frac{1}{4\cdot 10^{12}}
 \sum_{v} C_{i(s,v)}
 \begin{cases}
 1 & \epsilon=0\text{ or }v_4\ne v_5,\\
 -1 & \epsilon=1\text{ and }v_4=v_5 .
 \end{cases}
$$
Here $v$ ranges over the ten balanced six-bit columns starting with zero. Each column and its complement contribute equally. The factor is $2(\sqrt2)^{-6}=1/4$ before normalization. For $\epsilon=1$ the two direction factors contribute $-(-1)^{v_4+v_5}$.

The verifier expands
$$
 T_\epsilon=r(Z)B_\epsilon-\frac{3}{6250} r(Z)^3 r(W).
$$
Use the slot order $Z,Z,Z,W,Z,Z,Z,W$. Group balanced eight-row arrays on five bits by independent bit flips, bit permutations and permutations of the six base slots and of the two direction slots. There are 848 classes. Let $E_\alpha$ denote the mean monomial in class $\alpha$. Orbit averages are real by total complementation. The verifier sums coefficients in each class. These sums give the coefficients of $T_\epsilon$ in the $E_\alpha$ basis by invariance. The count for a sorted normalized list of five columns is $2^5 5!/\prod_j m_j!$ with multiplicities $m_j$. For $r(Z)B_\epsilon$ the extra pair occupies slots 5 and 6, with complementary labels and weight $1/2$. For $r(Z)^3r(W)$ the last four slots are complementary to the first four, with weight $1/16$.

## Explicit sums of squares

For each nondecreasing five-tuple $t$ from $\{0,1,2,3\}$ the verifier builds four-row binary arrays $A$ on five bits. In column $j$ the possibilities depend on $t_j$.

- For 0 or 1 take two ones in the first three entries and a zero in the last entry. Name each choice by the position of its missing one in the first three entries.
- For 2 take a single one anywhere and name the choice by its position.
- For 3 take an all-zero column with name 0.

Keep one name tuple per simultaneous permutation of names 0, 1 and 2 in the first three types, leaving name 3 unchanged. These representatives just specify rows of the certificate.

Let $M(A)=Z_{a_0}Z_{a_1}Z_{a_2}W_{a_3}$ for row labels $a_k$ of $A$. Define $D=\{j:t_j<2\}$ and let $A^e$ complement columns in $e\subseteq D$. Put
$$
 U_A=2^{-|D|/2}\sum_{e\subseteq D}(-1)^{\#\{j\in e:t_j=1\}}M(A^e).
$$
For each matrix $L$ from the corresponding compressed JSON file take the average over bit flips and bit permutations of
$$
 2^{-88}\sum_h\left|\sum_A L_{Ah} U_A\right|^2.
$$
This is nonnegative. Denote the sum over all 56 types by $S_\epsilon$. In $U_A\overline{U_{A'}}$, each pair of complemented subsets can be reduced by simultaneously flipping bits to one with the first subset empty. The sign depends only on their symmetric difference. Each difference occurs $2^{|D|}$ times, canceling the normalization. Thus the averaged product is the sum over $e\subseteq D$ of the signed class averages for the array made of $A$ followed by the bitwise complement of $(A')^e$. Each column is balanced since the two halves have identical weights before conjugation. This is the expansion used in the verifier. Off-diagonal Gram entries are counted twice.

## Exact residual and scope

For $r(Z)=r(W)=1$ each $Z_j$ and $W_j$ has modulus at most 1, because the complementary label has identical modulus. Consequently $|E_\alpha|\le 1$. The sum of the absolute coefficients of $T_\epsilon-S_\epsilon$ bounds the error on both unit spheres. In both cases [product_verify.py](product_verify.py) verifies by rational arithmetic that this sum is below $10^{-6}$. Since $S_\epsilon\ge0$, the stated bound follows from $3/6250-10^{-6}=479/10^6$, homogeneity and addition of the two orthogonal direction tests.

Run `python -O product_verify.py` with NumPy, the two JSON archives and the original `data.py` together. The arrays of indices use small integer values. Matrix products use Python unbounded integers and the residual checks use exact fractions.



