# Sharp upper bound for the scalar sextic

Let $f=F/10^{12}$ for the [64-variable sextic](NON_SOS.md), and put $r(x)=\|x\|^2$. Then
$$
 f(x)\le U r(x)^3,\qquad U=\frac{889863609913}{6400000000000}.
$$
The maximum on the unit sphere is attained precisely on the orbit of $z_j=1/\sqrt{32}$ under the six independent bit rotations. By [scalar positivity](POSITIVE.md) and polarization this is also the sharp upper bound on $|B(x,y)|$ for unit $x,y$, where $B(x,y)=D^2 f(x)[y,y]/30$.

## Certificate

The stated constant is the value at the specified point. Indeed the class sizes $N_i$ in the definition give $U=\sum_i N_i C_i/(32^3\cdot 10^{12})$.

Use the cubic blocks of the non-SOS proof. Group all ordered triples of labels by the six column sums, and normalize a block by simultaneous bit flips and bit permutations until the first $k$ columns have sum one and the rest have sum zero. There are $64\binom6k$ blocks of this type. For each of the first $k$ columns the location of its one identifies a letter in $\{0,1,2\}$. Permuting the three letters commutes the three factors in the cubic. Keep the representatives naming letters in order of first occurrence, as in the non-SOS proof. Each representative has multiplicity $m_i$ equal to 1 for the empty word, 3 for a word using a single letter and 6 otherwise.

For type $k$ write $v_k$ for the column of representative cubic monomials in the normalized block. The compressed archive gives a positive integer $D$ and seven symmetric integer matrices $G_k$. Let $\mathcal A$ be the average over simultaneous bit flips and permutations. The verified identity is
$$
 U r(x)^3-f(x)=\sum_{k=0}^6 \mathcal A\left(v_k^*G_k v_k\right)/D.
$$
In particular the matrices already incorporate the total weights of their block types. To check the identity, compare coefficients in the basis of mean monomials for the 27 sextic classes. Each product of a cubic with a conjugate cubic in a block is balanced. Its normalized columns are $(e_i,\mathbf1-e_j)$ at each varying position, with $i,j$ the corresponding letters, and $(000111)$ elsewhere. Each matrix entry thus contributes its value divided by $D$ to one class. Averaging over the six row permutations is automatic because the factors commute.

On the left, $f$ contributes $-N_i C_i/10^{12}$ to class $i$. Since $r(x)=\tfrac12\sum |z_j|^2$, the radial term is the sum over all ordered triples of the modulus squared of the cubic, times $U/8$. Thus the diagonal pair for representative $i$ in type $k$ carries weight $U\cdot64\binom6k\,m_i/8$. The verifier checks that all 27 residuals are exactly zero.

Each $G_k$ kills the all-ones vector. Its leading principal submatrix $A$ obtained by dropping the last coordinate is positive definite whenever nonempty. To verify this, the script proposes an integer matrix $W$ by numerical Cholesky factorization. Using unbounded integers it checks that $2^{72}A-DWW^\mathsf{T}$ is strictly diagonally dominant with positive diagonal. This proves positive definiteness regardless of the accuracy of the proposal. Subtracting the last entry of any vector from all entries preserves its quadratic form under $G_k$. Consequently each $G_k$ is positive semidefinite with kernel exactly the constant vectors, including the order-one cases.

## Equality

Equality requires every summand, including every image in each average, to vanish. Thus two ordered cubic monomials in the same column-sum block have the same value. Choose any $p$ with $z_p\ne0$. Exchange a single bit between $i$ and $j$ to obtain $i',j'$. The triples $(i,j,p)$ and $(i',j',p)$ have the same column sums, so $z_i z_j=z_{i'} z_{j'}$. This also holds for swaps that just reorder two entries.

Successively exchanging bits with $p$ now gives
$$
 z_j=z_p\prod_{\ell:\,j_\ell\ne p_\ell}\frac{z_{p\mathbin{\mathrm{xor}}2^\ell}}{z_p}.
$$
None of the six ratios vanishes, since $z_{\bar p}=\overline{z_p}\ne0$. Comparing the formula at a single flip of $p$ and at its complementary label proves that each ratio has modulus one. Each ratio can be set to one by a phase rotation of its own bit. Then all coordinates coincide, so the conjugation rule makes them real. For unit inputs their common value is $\pm1/\sqrt{32}$, and a rotation by $\pi$ of any bit interchanges the signs. Conversely these rotations preserve the sextic.

## Directional bound

Let $T$ be the symmetric real six-linear form of $f$. The maximum absolute value of $T$ on six unit vectors occurs on the diagonal. For completeness, among maximizing tuples take one maximizing the squared norm of the sum. Opposite vectors cannot occur, since replacing them by two copies of one or the other would increase this squared norm for at least one choice. For two distinct entries $u,v$, hold the other four fixed. The resulting symmetric bilinear form has operator norm at most the maximum, and attains that absolute value at $u,v$. Its operator therefore maps $u$ to $\pm M v$ and $v$ to $\pm M u$ with the same sign, where $M$ is the maximum. The normalized sum of $u,v$ is an eigenvector with eigenvalue $\pm M$. Replacing both entries by that vector preserves the maximum and increases the squared norm of the total sum. Indeed $u+v$ has nonnegative inner product with the sum of the other four entries, by the possibility of changing both signs. This contradiction proves the assertion.

By the positive lower bound on $f$ and the sharp upper bound, $M=U$. Apply this to $B(x,y)=T(x,x,x,x,y,y)$. Equality is attained by taking $y=x$ at a scalar maximizer.

Run `python -B -O verify_sharp.py` with NumPy, [sharp.json.gz](sharp.json.gz), [exact.py](exact.py) and [data.py](data.py) in one directory. The lower bound on $f$ used for the absolute directional estimate has its own verifier.
