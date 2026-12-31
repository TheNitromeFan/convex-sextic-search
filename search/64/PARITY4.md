# Constant parity on four positions

Let $B=D^2F(x)[y,y]/(30\cdot10^{12})$ for the [given form](NON_SOS.md). Suppose that, on the active labels of $x$, the sum of any fixed four bits has constant parity. For all real directions $y$,
$$
 B(x,y)\ge (9/10^6)\|x\|^4\|y\|^2.
$$

By bit permutations and flips we may take the last four positions and even parity. Complementing a label preserves this parity, so the two sectors of the direction are real orthogonal subspaces. The four selected columns in any nonzero ordered coefficient have a total of 12 ones. Since the four base labels each contribute even parity, the two direction labels have the same parity. There is no mixed term between the sectors.

For each sector set $r=\|x\|^2$ and $s=\|y\|^2$. The [data](par4.json.gz) specify squares approximating
$$
 P=r B(x,y)-10^{-5}r^3s .
$$
Use the [degree-eight construction](PLANES.md) with $d=3$. Average by all bit permutations preserving the selected set and all bit flips on an even number of selected positions, with arbitrary flips outside it. This group has $4!\,2!\cdot 8\cdot4=1536$ elements. It contains simultaneous complementation, so every averaged monomial is real. It preserves the sector restrictions and $P$.

Here the factors are stored as signed sums of rows. Each record has a list of monomials $M_a=z_{a_1}z_{a_2}z_{a_3}w_b$. Each part of a record gives a triple of equally long lists $i,j,e$ and an integer matrix $L$. Form a sparse matrix $D$ whose entries at $(i_k,j_k)$ are $e_k\in\{-1,1\}$ and whose other entries vanish. The verifier checks that the row indices do not repeat within a part. With $M$ the column of monomials, add the group average of
$$
 2^{-90}\|L^\mathsf T D^\mathsf T M\|^2
$$
for every part and every record. This defines the nonnegative approximation.

The [verifier](verify_par4.py) expands the matrices $D L L^\mathsf T D^\mathsf T$ by indexed assignment and arbitrary precision integer arithmetic. It uses [the same monomial comparison](verify_planes.py) with the two speeds reduced modulo two. The sum of the absolute residual coefficients in the group averages is less than $10^{-6}$ for each sector. Since unit input labels have modulus at most one, $B\ge10^{-5}-10^{-6}$ for unit inputs in each sector. Add the orthogonal components and use homogeneity.

Run `python -B -O verify_par4.py` with NumPy. The [recorded check](par4-replay.txt) gives both residuals.
