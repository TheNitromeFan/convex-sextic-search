# Excluding large real product overlap

Use the [64-variable sextic](NON_SOS.md) and its complex coordinates $z_j,w_j$.
Write $B(x,y)=D^2F(x)[y,y]/(30\cdot10^{12})$.

## A real tensor and its overlap

Identify the 64 real base coordinates orthogonally with a real $2\times2\times2\times2\times2\times2$ tensor $X$ by
$$
 z_j=2^{-5/2}\sum_{a=0}^{63} i^{|a|}(-1)^{a\cdot j}X_a.
$$
Here $|a|$ is the Hamming weight and $a\cdot j$ is the dot product of the six bits.
This defines an isometry. Indeed the formula gives $z_{63-j}=\overline{z_j}$, and the sign characters are orthogonal, giving $\sum_j|z_j|^2=2\sum_aX_a^2$.
The real dimensions are equal, so every $x$ occurs. Use $Y$ similarly for $y$.

For $X\ne0$ define
$$
 \rho(X)=\max_{\|v_1\|=\cdots=\|v_6\|=1}
 \frac{|\langle X,v_1\otimes\cdots\otimes v_6\rangle|^2}{\|X\|^2},
 \qquad v_j\in\mathbb R^2.
$$
**Claim.** Whenever $\rho(X)\ge7/10$, all directions satisfy
$$
 B(x,y)\ge \frac1{20000}\|x\|^4\|y\|^2 .
$$

Each two-dimensional basis rotation in a bit multiplies the corresponding complex linear form by $e^{i\theta}$ or $e^{-i\theta}$ according to that bit. The factors cancel in every balanced column. This preserves $B$ under simultaneous rotations of $X,Y$.
Use a maximizing product in the definition of $\rho$ as the all-zero basis vector, which is possible by compactness and these rotations. Then $X_0^2=\rho(X)\|X\|^2$. At that frame, varying just the $j$th bit gives zero first derivative of the squared overlap. Since $X_0\ne0$, it follows that
$$
 X_{2^j}=0,\qquad 0\le j<6.
$$
This is the only restriction imposed on individual coordinates. No condition is imposed on $Y$.

## Exact coefficients

Each term in $B$ uses slots $X,X,Y,X,X,Y$. In the original formula for $F$ any two slots can be replaced by the direction to obtain $D^2F/30$.
Let $b_1,\ldots,b_6$ be the six columns of a six-slot real monomial.
An odd column gives coefficient zero from the cancellation of complementary columns of the complex formula.
For even columns define
$$
 A(b,c)=(-1)^{|b|/2+b\cdot c},\qquad
 P(b_1,\ldots,b_6)=\sum_{c_1,\ldots,c_6} C_{i(c_1,\ldots,c_6)}
 \prod_{j=1}^6 A(b_j,c_j),
$$
where each $c_j$ runs over the ten normalized balanced columns from the sextic definition.
The ordered coefficient is $P/(512\cdot10^{12})$, since the normalization in the six factors contributes $2^{-15}$ and the six complement pairs give $2^6$. Also $A(b,c)=A(1-b,c)$ since $|c|=3$.
The verifier evaluates these coefficients via six successive integer matrix multiplications. Absolute partial sums are at most $10^6\max_i |C_i|<10^{16}$.

Group the remaining monomials by permutations of the bits and separate permutations of the four base slots and two direction slots. There are 42,107 classes after discarding weight-one base labels. Write $E_\alpha$ for the average monomial and $d_\alpha$ for the number of ordered arrays in the class. Then $\sum d_\alpha=58^4\cdot64$, since the last direction label is determined by even column parity.
For $R=\|X\|^4\|Y\|^2$, the ordered coefficient after symmetrization is $r_\alpha=1$ when both direction labels agree and all four base labels agree, $1/3$ when the direction labels agree and the four base labels form two distinct pairs, and zero otherwise.

## Certificate

For $k=0,\ldots,6$, put $h=2^k-1$ and use bitwise XOR $\oplus$. With $D=\{0,\ldots,63\}\setminus\{1,2,4,8,16,32\}$, define vectors
$$
 V_k=(X_aX_b Y_{a\oplus b\oplus h})_{a,b\in D,\ a\le b},
 \qquad W_k=(X_aY_{a\oplus h})_{a\in D}
$$
in lexicographic order. Write $\mathcal A$ for averaging a polynomial over simultaneous permutations of the six bit positions. For integer matrices $L_k,M_k$ and exponent $l$ supplied by the NPZ certificate, form
$$
 S=2^{-2l}\mathcal A\sum_{k=0}^{6}\left(
 \|L_k^\mathsf{T}V_k\|^2+
 (X_0^2-\tfrac7{10}\|X\|^2)\|M_k^\mathsf{T}W_k\|^2\right).
$$
This is nonnegative on the indicated region because the rotations have already fixed the maximizing frame and bit permutations preserve it.
The NPZ keys are `x0` through `x6` for $L_k$, `y0` through `y6` for $M_k$ and `l` for the exponent.
For each ordered pair of entries, the verifier computes the dot product of the corresponding integer rows and adds it to the class total. For the second term it inserts all pairs $X_v^2$ for $v\in D$ with weight $\mathbf1_{v=0}-7/10$. Averaging gives the corresponding $E_\alpha$ in each case. The script bounds squared row norms by $2^{59}$, so every partial dot product fits in signed 64-bit arithmetic by Cauchy–Schwarz. Coefficient totals and subsequent rational computations use unbounded integers.

The [verifier](real_verify.py) expands
$$
 B-\frac1{10000}R-S=\sum_\alpha e_\alpha E_\alpha
$$
and checks the exact rational inequality $\sum_\alpha e_\alpha^2/d_\alpha < (1/20000)^2$.
For unit inputs, $\sum_\alpha d_\alpha E_\alpha^2\le1$. Indeed the sum of squared monomials over **all** ordered arrays, even or otherwise, is one. Averaging within classes cannot increase this sum. Cauchy–Schwarz gives the claim, and homogeneity removes the normalization.

Run `python -B -O real_verify.py` with NumPy, `data.py`, `exact.py` and `cert700.npz`. The check excludes a nonpositive minimum with $\rho(X)\ge7/10$. It leaves the other overlaps unresolved.


