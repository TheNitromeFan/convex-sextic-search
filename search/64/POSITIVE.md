# Positive definiteness of the 64-variable sextic

In the notation of [the definition and separating functional](NON_SOS.md), let $D=10^{12}$ and $M=19143088889$. We prove

$$
 F(x)>\frac{17}{1000}D\,\|x\|^6\qquad(x\ne0).
$$

This proof uses an octic certificate. Curvature is a separate question.

## Orbit averages

Use eight rows of six bits each. A balanced array has four ones in each column. Replace each column starting in 1 by its complement, and sort the six resulting columns. The 35 possible columns starting in 0 are ordered by their binary integers, with the first bit most significant. Two arrays are equivalent if they differ by row permutations, column permutations and complements of whole columns. The verifier enumerates the 310 classes. For a class $j$, write $g_j$ for the average over the class of the product of the eight linear forms $z_i$ indexed by the rows.

On $\|x\|=1$ each $|g_j|\le 1/32$. Indeed each row label in the class average is uniform among 64 choices by bit flips. Apply Hölder's inequality to the eight slots. The eighth absolute moment of any slot is
$$
 \frac1{32}\sum_{i=0}^{31}|z_i|^8\le\frac1{32}
$$
because $\sum_{i<32}|z_i|^2=1$.

Use this basis of averages to expand
$$
 T=\frac{\|x\|^2}{32D}(F-M\|x\|^6).
$$
Here $\sum_{i=0}^{63}z_i z_{63-i}=2\|x\|^2$. For the first term append one complementary row pair to each ordered sextic term and divide by $64D$. In the sum, all normalized sorted sextic columns with multiplicities $m_i$ stand for $64\cdot 6!/\prod m_i!$ ordered arrays, since all choices for the extra row pair are included. For the second term use four complementary row pairs. In each column the first four bits may be chosen arbitrarily and determine the rest. Taking the first bit to be zero leaves eight choices per column, with $2^6$ flips restored. At denominator $64D$ the weight per such normalized choice is $-8M$, since $\|x\|^8=(\sum_i z_i z_{63-i})^4/16$. This is the target computation.

## Gram records

A state in a record specifies one four-bit word per column. The four local types have word lists

| Type | Allowed four-bit words | Rule |
|---|---|---|
| 0 | 0110, 1010, 1100 | symmetric |
| 1 | 0110, 1010, 1100 | alternating |
| 2 | 1000, 0100, 0010, 0001 | fixed |
| 3 | 0000 | fixed |

Reading the four rows gives a quartic monomial in the complex linear forms. If $b$ positions are of types 0 or 1, sum the monomial over all $2^b$ ways to flip those columns, using a minus sign for each type 1 flip, and divide by $2^{b/2}$. Denote the result for state $r$ by $p_r$. With $H$ the integer matrix of the record, average
$$
 2^{-92}\sum_\ell\left|\sum_r H_{r\ell}p_r\right|^2
$$
over all column permutations and flips. This is a nonnegative real polynomial, since a complex absolute square is a sum of two real squares. Sum these averages over all records to get $S$.

For a state pair in $p_r\overline{p_s}$, conjugation flips all the second state's bits. The resulting eight-row array is balanced in every column. In the average, flipping a column on both sides does not change its class. Thus we may freeze the first state and use only the relative flips on the second. Each relative pattern occurs $2^b$ times, canceling the normalization. Its sign is the product of the type 1 signs on the relative flips. This explains the expansion loop and the integer Gram matrix $HH^\mathsf T$ in [verify_positive.py](verify_positive.py). Exchanging the two states gives the same class contributions, so the off-diagonal terms are doubled.

## Residual bound

The script expands the supplied 58 records in [positive.json.gz](positive.json.gz), using integer coefficients with denominator $2^{92}$. It computes the coefficients $e_j$ of $T-S$ by clearing denominators. The [exact replay](positive_log.txt) gives

$$
 \sum_j |e_j|=
 \frac{1566449169705715320021813384258253}
 {1208925819614629174706176000000000000}.
$$

For a unit input we have $F/D=M/D+32T\ge M/D-\sum_j|e_j|>17/1000$. Scaling proves the claim.

## An SOS consequence

In fact $\|x\|^2(F-(17/1000)D\|x\|^6)$ is SOS. To see how the residual is absorbed, split an eight-factor monomial into two four-factor products $U,V$. Then
$$
 (|U|^2+|V|^2)/2\ \pm\ \Re(UV)=|U\pm\overline V|^2/2.
$$
Apply $(p^2+q^2)/2-pq=(p-q)^2/2$ first to two pairs of squared moduli in each half, and then to the individual fourth powers. This shows that the average of the eight individual eighth powers plus or minus the real part of the product is SOS. Class averaging replaces the average of individual powers by $\sum_{j<32}|z_j|^8/32$. The difference from $\|x\|^8/32$ is SOS by the multinomial theorem. Thus $\|x\|^8/32\pm g_j$ is SOS for either sign, and the same residual estimate gives the claimed representation. This conclusion concerns the value polynomial alone.

