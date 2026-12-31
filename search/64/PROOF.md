# Curvature of the 64-variable sextic at a family of dense points

Let $F$ denote the integer sextic of [NON_SOS.md](NON_SOS.md). It uses all 64 real coordinates. This note proves a uniform lower bound at points with a prescribed symmetry. The quantifier on directions is unrestricted.

## 1. The family and the theorem

Write $z_i=x_i+\mathrm i x_{32+i}$ for $0\le i<32$ and $z_{63-i}=\overline{z_i}$. Write $w_i$ for the analogous coordinates of $y$. Each index is a six-bit word. Define $a(i)$ and $b(i)$ to be the numbers of ones among its low three and high three bits, respectively, and let $\ell(i)=4a(i)+b(i)$.

Define $E$ by
$$
  z_i=Z_{\ell(i)},\qquad Z_{15-j}=\overline{Z_j}.
$$
The eight complex numbers $Z_0,\ldots,Z_7$ are free. Thus $E$ is a 16-dimensional real subspace and a generic point in it has all 32 complex coordinates nonzero.

**Theorem.** For all $x\in E$ and $y\in\mathbb R^{64}$,
$$
 \frac{D^2F(x)[y,y]}{30\cdot10^{12}}
 \ \ge\ \frac{20998049}{10^{11}}\,\|x\|^4\|y\|^2 .
$$

The same bound holds on the orbit of $E$ under the orthogonal symmetries described below. An exact integer pair in [witness.py](witness.py) places the minimum of the normalized quotient on this family below $0.00032824539$. That upper bound also applies to the unrestricted minimum. The lower bound is restricted to the stated family.

## 2. Why three direction tests suffice

The definition of $F$ is a sum over ordered sextuples of labels. Each bit column contains three ones. Its coefficients depend only on the class under bit flips, bit permutations and permutations of the six factors. In particular $F$ is invariant under the first two operations and under
$$
 z_i\longmapsto z_i\exp\!\left(\mathrm i\sum_{k=0}^5
       (-1)^{\operatorname{bit}_k(i)}\theta_k\right).
$$
The phases cancel by column balance. These actions preserve conjugation and the real norm. Applying an action to $x$ and $y$ preserves the Hessian value, which proves the orbit assertion once the bound on $E$ is established.

At each $x\in E$, permutations in the two triples of bit positions fix $x$. Hence the quadratic form in $y$ is invariant under $S_3\times S_3$. For one triple, the labels of weights 0 and 3 each give a singleton. For each of weights 1 and 2 label the three choices by the position of the unique minority bit. The permutation space on these three choices splits into the constant line and the plane of vectors summing to zero.

An invariant matrix between two copies of the three-choice space has a common diagonal entry and a common off-diagonal entry. It acts by scalars on the two summands and has no cross term between them. Matrices coupling a singleton to the three-choice space have only constant entries. Apply this argument first to the low triple while keeping the high triple and all weights fixed, then to the high triple. In each sum-zero plane the same scalar matrix acts on each orthogonal coordinate. Complementation identifies the same minority position at complementary weights, so all decompositions respect the reality condition. Equivalently, the argument can be made on the complexification and then restricted to the real subspace. Orthogonality for the norm follows from $\sum_i |w_i|^2=2\|y\|^2$.

Consequently it suffices to choose either the all-ones vector or one fixed nonzero difference vector in each triple, independently, and allow arbitrary amplitudes per pair of weights. In the order of three-bit labels $0,\ldots,7$ the two choices are
$$
 s_0=(1,1,1,1,1,1,1,1),\qquad s_1=(0,1,-1,0,0,-1,1,0).
$$
The second vector represents $(1,-1,0)$ at both nonsingleton weights. For flags $e=(e_1,e_2)$ put
$$
 s(i)=s_{e_1}(i\bmod8)s_{e_2}(\lfloor i/8\rfloor),\qquad
 w_i=s(i)W_{\ell(i)}, \qquad W_{15-j}=\overline{W_j}.
$$
Swapping the triples identifies the tests $(1,0)$ and $(0,1)$ because the theorem ranges over all $x\in E$. There remain three tests. The amplitudes for which $s$ vanishes identically are omitted.

## 3. Exact polynomial to check

Use $g_j=\#\{i:\ell(i)=j\}$ and $h_j=\sum_{\ell(i)=j}s(i)^2$. They satisfy
$$
 \sum_j g_j |Z_j|^2=2\|x\|^2,\qquad
 \sum_j h_j |W_j|^2=2\|y\|^2.
$$
The polynomial checked in each test is
$$
 T=\|x\|^2\frac{D^2F(x)[y,y]}{30\cdot10^{12}}
       -\tau\|x\|^6\|y\|^2,\qquad \tau=\frac{21}{100000}.
$$

The verifier enumerates nondecreasing balanced sextuples with multiplicity $6!/\prod m_i!$, using the coefficients of [data.py](data.py). After five labels, column balance forces the sixth. The count with multiplicities is $20^6$. Choose two of the six slots for $w$ and take the other four for $z$. Summing over those 15 choices gives $D^2F/2$. Multiplying by $\sum_{j<8}g_j Z_j Z_{15-j}$ gives the factor $\|x\|^2$. Dividing the resulting coefficients by $15\cdot10^{12}$ gives the first part of $T$.

Collect monomials after sorting their six $Z$ labels and two $W$ labels separately. We may also average over flipping all bits of either triple and, when both flags coincide, swapping the triples. These transformations preserve the target and the chosen directions. They act on the two weight coordinates by $a\mapsto 3-a$, $b\mapsto3-b$, and by interchange when allowed. The verifier indexes the average of a monomial by its least label list under these actions. Adding an unaveraged coefficient to the entry for this average is correct because we average the entire polynomial. Every such average is real since simultaneous complementation is complex conjugation.

## 4. A rational Gram certificate

Use rows
$$
 v_p=Z_iZ_jZ_k W_l,\qquad
 i\le j\le k,\quad h_l>0,\qquad
 m_p=g_i g_j g_k h_l\frac{6}{\prod_a n_a!}
$$
where $n_a$ count repetitions among $i,j,k$. Group rows by their two total weights, summing the four first and four second coordinates. Products $v_p\overline{v_q}$ with equal total weights have zero net phase under the two common phase rotations. Choose one block per orbit of weight pairs under $t\mapsto12-t$ on each coordinate and optional interchange. Let $\mu$ be its orbit size.

The three compressed JSON files contain rectangular integer matrices $A$ in the order used by [verify_slice.py](verify_slice.py). For each chosen block take the symmetry average of
$$
 2^{-80}\sum_j\left|\sum_p A_{pj}v_p\right|^2 .
$$
This is nonnegative. Sum these averages to form $S$. The script expands $AA^\mathsf T$ exactly. Off-diagonal terms count twice because conjugating a product gives the same class. No multiplicity $\mu$ is needed for this Gram factor, which already includes the chosen scale.

To recover the radial term, use
$$
 \sum_{\text{all rows }p}m_p|v_p|^2
  =\Big(\sum_i g_i|Z_i|^2\Big)^3\sum_j h_j|W_j|^2
  =16\|x\|^6\|y\|^2 .
$$
The sum over all blocks is the averaged sum over chosen blocks with multiplicities $\mu$. This explains the diagonal contribution $\mu m_p$ and the divisor 16 used in the verifier.

## 5. Why the exact residual suffices

Let $E_\alpha$ denote the averaged monomial for class $\alpha$, and write $T-S=\sum_\alpha r_\alpha E_\alpha$. Compute the positive integers
$$
 d_\alpha=\sum_{\text{chosen blocks}}\ 
   \sum_{(p,q)\,\text{in class }\alpha}\mu m_p m_q
$$
using ordered pairs within each block. The verifier checks that every target monomial is represented. By the inequality $|\operatorname{avg}u|^2\le\operatorname{avg}|u|^2$,
$$
 \sum_\alpha d_\alpha |E_\alpha|^2
 \le\sum_{\text{all blocks }b}
       \left(\sum_{p\in b}m_p |v_p|^2\right)^2
 \le (16\|x\|^6\|y\|^2)^2.
$$
Here the first inequality sums the equivalent blocks. The row weights are preserved by every symmetry. Cauchy–Schwarz now gives
$$
 |T-S|\le
 \underbrace{16\left(\sum_\alpha r_\alpha^2/d_\alpha\right)^{1/2}}_{\epsilon}
 \|x\|^6\|y\|^2 .
$$

The [integer replay](verify_log.txt) computes $\epsilon^2$ as a rational and rounds the root upwards by integer square root.

| Flags | Gram blocks | Largest order | Classes | Strict upper bound for $\epsilon$ |
|---|---:|---:|---:|---:|
| $(0,0)$ | 28 | 356 | 11,864 | $1.951\cdot10^{-8}$ |
| $(0,1)$ | 42 | 192 | 6,748 | $2\cdot10^{-12}$ |
| $(1,1)$ | 21 | 104 | 1,114 | $10^{-12}$ |

Using $S\ge0$ and dividing by $\|x\|^2$ for $x\ne0$ gives the stated bound. At $x=0$ both sides vanish. The three direction tests cover all $y$ by Section 2.

The computations use integer labels with at most eight base-16 digits and small combinatorial counts. The actual polynomial coefficients, Gram products and rational residuals use unbounded Python integers. No numerical eigenvalue decision enters the certificate.

