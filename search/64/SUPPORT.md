# Which base points could violate convexity?

Let $f=F/10^{12}$ where $F$ is the [specified integer sextic](NON_SOS.md), and put
$$
 B(x,y)=D^2 f(x)[y,y]/30,\qquad
 z_j=x_j+\mathrm i x_{32+j},\quad z_{63-j}=\overline{z_j}\quad (0\le j<32).
$$
Write $U(x)=\{j<32:z_j\ne0\}$. Let $\sigma_j$ be the sign vector with entries $(-1)^{j_i}$ from the six bits of $j$. Put
$$
 L=\{v\in\mathbb Z^6:v_1\equiv\cdots\equiv v_6\pmod2\},\qquad
 L_x=\sum_{j\in U(x)}\mathbb Z\,\sigma_j .
$$
All 64 sign vectors generate $L$. Using one member of each antipodal pair suffices since the other is its negative.

## Certified statement

For every real direction $y$,
$$
 B(x,y)\ge 9\cdot 10^{-6}\|x\|^4\|y\|^2
 \quad\text{if}\quad L_x\ne L\quad\text{or}\quad |U(x)|\le8 .
$$
This is a conditional bound on curvature. Full-lattice supports with nine or more active complex coordinates remain to be decided.

**Proof.** If $L_x\ne L$, the [finite-section classification](FINITE_SECTIONS.md) places the active signs in one of six types up to permutations and sign changes. These transformations preserve $B$ when applied to both arguments. The table links to the separate proofs with unrestricted direction.

| Type | Condition on active labels | Bound in millionths on unit inputs |
|---|---|---:|
| Two-bit parity | [Two bits agree everywhere or differ everywhere](ALIGNED.md) | 9 |
| Four-bit parity | [Parity is constant on four chosen bits](PARITY4.md) | 9 |
| Six-bit parity | [Hamming weight has constant parity](PARITY.md) | 9 |
| Order three | [A signed sum on five positions vanishes modulo 3](CYCLIC.md) | 99 |
| Order three | [A signed sum on six positions vanishes modulo 3](CYCLIC.md) | 9 |
| Order five | [Signed weights 1, 1, 1, 2, 2, 2 give zero modulo 5](CYCLIC.md) | 99 |

If $L_x=L$, the [basis lemma](EXCHANGE.md) supplies six active labels whose sign vectors have determinant of absolute value 32. At support size at most eight, the [small-support calculation](SMALL.md) checks all 39 six-pair, 203 seven-pair and 678 eight-pair classes with that property. The lower bound is then 99 millionths. This proves the statement.

The [real-section proof](PLANES.md) gives stronger estimates on most lower-rank cases, including all supports of rank at most four, independently of the integer-lattice argument.

## Consequences for a global minimizer

Suppose that the minimum of $B$ on unit pairs is nonpositive, attained at $x,y$. For **every** subset $A\subseteq\{0,\ldots,31\}$ of size at most eight, or whose signs fail to generate $L$, we have
$$
 \sum_{j\notin A}|z_j|^2>23\cdot10^{-6}.
$$
Indeed the left side is squared distance to the real coordinate space with allowed indices in $A$. For $A$ nonempty apply the [distance calculation](TILT.md) with $h=9/10^6$. When $A$ has at most eight elements and generates $L$, the stronger estimate $h=99/10^6$ gives squared distance greater than $261/10^6$. For $A$ empty the distance is one.

In particular, remove every coordinate with $|z_j|^2\le 7/10^7$. The sum of removed squared moduli is at most $32\cdot7/10^7<23/10^6$. At least nine coordinates therefore remain, and their signs still generate $L$. The basis lemma gives a determinant-32 subset among these remaining coordinates. Also, the eight largest squared moduli sum to less than $1-23/10^6$.

For the direction, [the three-coordinate theorem](THREE.md) supplies the bound $9/10^6$ on every three-coordinate subspace with arbitrary unit base. Applying the projection argument from [the two-coordinate estimates](TWO.md), the sum of squared moduli outside any such triple is greater than $64/10^6$, since $64U<9$ for $U=889863609913/6400000000000$. Thus the direction has at least four active complex coordinates. The same argument using [the four-coordinate face bound](RECTANGLE.md) requires more than $64/10^6$ of the squared mass outside any four labels forming a face up to complements. The [rotation argument](ORBIT.md) and [distance bound](SEPARATION.md) give further constraints. These conclusions do not prove positivity on the remaining pairs.
