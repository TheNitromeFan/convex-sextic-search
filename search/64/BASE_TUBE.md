# A neighborhood of the base orbit with no restriction on the direction

Normalize the two vectors of [center.json](center.json) to unit vectors $x_0,y_0$.
For a unit base $x$ let $d_x$ be the least sine of its angle with any image
of $x_0$ under the orthogonal symmetries of the [sextic](NON_SOS.md).
Use $B=D^2F(x)[y,y]/(30\cdot10^{12})$.

* If $d_x\le0.021$, then $B(x,y)>10^{-5}$ for **every** unit $y$.
* If a unit pair attains a nonpositive global minimum, then $d_x>0.056$.

We use the [global lower bound](STATBOUND.md) and the
[sharp upper bound](SHARP.md), abbreviated as
$L=-4120/10^6$ and $U=889863609913/6400000000000$.

## Central estimates

Set $b=0.0003282$, $h=0.003$, $\epsilon=2\cdot10^{-12}$ and
$\beta=B(x_0,y_0)$. The [verifier](base_tube.py) repeats the
[local derivative checks](LOCAL.md). They give $\beta>b+\epsilon$.
At the normalized center both partial gradients of
$B-\beta\|x\|^4\|y\|^2$ have norm below $\epsilon$. Indeed the bound before
normalizing is $10^{-12}$, the two initial norms exceed $0.999$, and the
gradients have degree five in total.

For all unit $a\perp x_0$ and $v\perp y_0$ the additional checks give
$$
 B(x_0,v)\ge h,\qquad
 |D_xD_yB(x_0,y_0)[a,v]|\le0.026.
$$
Write $B(x,y)=y^\top C(x)y$ and the unnormalized center as $u/D,w/D$.
Use the integer matrix $N=K\nabla^2B(u/D,w/D)$ of the local verification.
Then $C(x_0)=D^4N_{yy}/(2K\|u\|^4)$. The first check proves
$C(x_0)+y_0 y_0^\top-hI\succ0$. The second projects $N_{xy}/K$ on the
left and right onto $x_0^\perp$ and $y_0^\perp$ respectively to obtain
$M$, and proves
$$
 \begin{pmatrix}0.0259I&M\\ M^\top&0.0259I\end{pmatrix}\succ0.
$$
Thus $\|M\|<0.0259$. Normalizing the center costs at most $(10000/9999)^2$
by the checked squared norms and degree four of the mixed derivative.
Both tests use the exact Gram residual method of the local calculation.

## A quartic along a line

After symmetry and sign changes write $x=(x_0+ta)/\sqrt{1+t^2}$ with
$t\ge0$ and $a\perp x_0$ unit. For any unit direction $v$ define
$p_v(z)=B(x_0+za,v)$ and $q_v=p_v(0)$. If $\ell$ is a lower bound on the
two unit spheres, then $p_v(z)-\ell(1+z^2)^2$ is nonnegative. Thus
$$
 p_v(z)-\ell(1+z^2)^2=|A_0+A_1z+A_2z^2|^2 .
$$
One takes half of each real root's multiplicity and one member of each
conjugate pair of nonreal roots, absorbing the positive leading coefficient
by its square root. Constants and zero satisfy the identity too.
We have $|A_0|^2=q_v-\ell$, $|A_2|^2\le U-\ell$, and
$|A_1|\le2\sqrt{U-\ell}$ by subtracting the expressions inside the modulus
at $1$ and $-1$. Therefore
$$
 |p_v'(0)|\le4\sqrt{(U-\ell)(q_v-\ell)}. \tag{1}
$$

For a test direction $y=c y_0+s v$ with $v\perp y_0$ unit and
$c^2+s^2=1$, write $q=p_y(0)$ and $Q=\beta c^2+q_v s^2$. The central
gradient and mixed derivative estimates give
$$
 |q-Q|\le\epsilon,\quad q\ge b,\quad
 |p_y'(0)|\le\epsilon+0.026|cs|+s^2|p_v'(0)|. \tag{2}
$$
Indeed the coefficient of $cs$ in the derivative is the mixed derivative,
since $B$ is quadratic in the direction.

## Uniform positivity

Take $\ell=L$. Since $q_v\ge h$, (1) gives $|p_v'(0)|\le42.6q_v$.
Apply the squared modulus identity to $y$ and drop $|A_1t+A_2t^2|^2$ in
its expansion. The remaining second-order cross term is bounded below by
$-2t^2\sqrt{(q-L)(U-L)}$. Using
$2\sqrt{(q-L)(U-L)}\le5(q-L)+(U-L)/5$ gives
$$
 p_y(t)\ge(1-5t^2)q+t p_y'(0)
       -\big((U-L)/5-7L\big)t^2+Lt^4 .
$$
When $d_x\le0.021$ we have $t\le r=0.0211$. By (2) the last display
bounds $p_y(t)$ below by the quadratic form on $(|c|,|s|)$ with matrix
$$
 \begin{pmatrix}
 b(1-5r^2)&-0.013r\\
 -0.013r&h(1-5r^2-42.6r)
 \end{pmatrix}
$$
minus $((U-L)/5-7L)r^2-Lr^4+\epsilon(1+r)$. Both eigenvalues
exceed $37/10^6$. After subtracting the loss and dividing by
$(1+r^2)^2$ the result exceeds $10^{-5}$.

## A nonpositive global minimum

Suppose $m\le0$ is the global minimum and $B(x,y)=m$. Use (1) with
$\ell=m$, so $|p_v'(0)|\le27.3(q_v-m)$ since
$(U-m)/(q_v-m)\le U/h$. Put $C_1=|c|\sqrt{\beta-m}$ and
$C_2=|s|\sqrt{q_v-m}$. The mixed term in (2) is at most $26.4 C_1C_2$.
Thus
$$
 |p_y'(0)|\le\epsilon+26.4 C_1C_2+27.3 C_2^2
 \le\epsilon+32.8(Q-m)<33(q-m).
$$
The middle bound is a two-by-two positive definite matrix test.

If $d_x\le0.056$, then $0<t\le0.0563$ since $q>0$. The polynomial
$p_y(z)-m(1+z^2)^2$ is nonnegative with a double root at $z=t$.
Factor it as
$$
 (1-z/t)^2(q-m+d_1 z+d_2 z^2).
$$
The quadratic is nonnegative and $d_2\le t^2(U-m)$ by its leading
coefficient. Thus $|d_1|\le2t\sqrt{(q-m)(U-m)}$. The linear coefficient
gives $d_1=p_y'(0)+2(q-m)/t$. It follows that
$$
 2\le33t+2t^2\sqrt{\frac{U-m}{q-m}}
 \le33t+42t^2<2 ,
$$
an impossibility.

Run the linked global checks and then `python -B -O base_tube.py`.
The script imports two routines from [local64.py](local64.py) and verifies
the center estimates and all scalar comparisons independently.
