# Six signs suffice to generate the full support lattice

**Theorem.** Let $S$ be any full-rank subset of $\{-1,1\}^6$ and let $L_S$ be its integer span. Then $S$ contains a six-element lattice basis of $L_S$. In particular, if $L_S$ is the equal-parity lattice
$$
 L=\{x\in\mathbb Z^6:x_i\equiv x_j\pmod 2\ \text{for all }i,j\},
$$
there are six signs in $S$ with determinant of absolute value 32. The conclusion holds for sets of antipodal pairs, since changing the signs of individual generators preserves both the lattice and absolute determinants.

The equal-parity lattice has a basis consisting of the all-ones vector and the first five doubled standard basis vectors. Its index in $\mathbb Z^6$ is 32. More generally, the theorem yields
$$
 \min_{\substack{v_1,\ldots,v_6\in S\\\det(v_1,\ldots,v_6)\ne0}}
 |\det(v_1,\ldots,v_6)|=32[L:L_S].
$$
Every nonzero determinant is a multiple of the right side because the selected signs span a sublattice of $L_S$.

## The seven-row calculation

Let $v_1,\ldots,v_6$ be any independent signs and append a seventh sign $v_7$. Form the $7\times6$ matrix $M$ with these rows. Let $D_i$ be its signed maximal minor obtained by deleting row $i$, using alternating signs. These minors satisfy
$$
 \sum_{i=1}^7 D_i v_i=0
$$
by expanding determinants with a repeated column. Since $D_7\ne0$, dividing by $g=\gcd_i |D_i|$ gives a primitive integer relation $c_i=D_i/g$.

Each $6\times6$ sign determinant is divisible by $2^5=32$ after subtracting its first row from each of the other five. Hadamard's inequality bounds its absolute value by $(\sqrt6)^6=216$. Hence $g\ge32$ and $|c_i|\le6$.

**Lemma.** At least two of the seven $c_i$ have absolute value one.

To prove the lemma by finite exact calculation, flip and permute rows to make the relation vector a nondecreasing tuple $n$ of seven entries from $0,\ldots,6$. Its entries have gcd one. The six independent columns of the transformed matrix are signs in $\{-1,1\}^7$ perpendicular to $n$. Conversely a primitive $n$ that admits six such independent columns occurs as a primitive relation for a rank-six sign matrix.

The [standard-library checker](exchange.py) visits all $\binom{13}{7}=1716$ sorted tuples, of which 1561 are primitive. For each primitive tuple it takes the signs perpendicular to it, using one sign from each antipodal pair by fixing the first entry to $+1$. It calculates their rational rank using integer row operations. A pivot $p\ne0$ eliminates an entry $b$ by replacing the other row by $p$ times that row minus $b$ times the pivot row. No floating point tests are used.

Exactly 21 tuples have rank six. The table lists the full set, one digit per coordinate.

~~~
0000011  0001111  0011112  0111111  0111113  0111122  0111223
1111112  1111114  1111123  1111222  1111224  1111233  1111334
1112223  1112225  1112234  1112335  1122233  1122334  1122345
~~~

All have at least two ones. This proves the lemma.

## Exchanging one generator

If $|c_7|=1$ then $v_7$ already lies in the integer span of the first six rows. Otherwise the lemma gives an $i\le6$ with $|c_i|=1$. Replace $v_i$ by $v_7$. The remaining six signs generate all seven because the relation expresses the omitted $v_i$ as an integer combination of them. Their determinant has absolute value
$$
 |D_i|=g=|D_7|/|c_7|<|D_7|.
$$
Thus starting with any independent six signs and processing the other signs in turn preserves an actual six-element basis of the processed lattice. Each strict exchange at least halves the determinant. There can be at most two strict exchanges because the initial determinant is at most 216 and all nonzero determinants are multiples of 32. This proves the theorem.

Run `python -B -O exchange.py` to replay the finite calculation. The lemma does not require the separate classification of fixed sections.
