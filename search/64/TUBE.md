# A positive neighborhood of the dense local minimum

Let $B$ be the [normalized Hessian](NON_SOS.md), and let $x_0,y_0$ be the
two vectors in [center.json](center.json), each divided by its Euclidean
norm. For unit pairs define
$$
 D\big((x,y),(u,v)\big)^2
 =1-(x^\top u)^2+1-(y^\top v)^2.
$$
Write $d$ for the least such distance from $(x,y)$ to simultaneous symmetry
images of $(x_0,y_0)$. The symmetries include bit permutations, independent
bit flips and the six continuous rotations. The distance also identifies
independent sign changes of the two vectors.

* If $d\le 0.124$, then $B(x,y)>19/10^6$.
* If $(x,y)$ attains a nonpositive global minimum, then $d>0.233$.

The second assertion only excludes global minimizers. The sign outside
the first neighborhood is not decided by these estimates.

## Paths from the exact local minimum

The [local certificate](LOCAL.md) gives a genuine local minimum $(x_*,y_*)$
with value $\beta>b=3282453/10^{10}$. Its distance from the displayed center
is below $\varepsilon=3/10^8$. Indeed, before unit normalization the combined
Euclidean displacement is at most $10^{-8}$ and each starting norm exceeds
$0.999$. The sine of each projective angle is bounded by the displacement
of that vector divided by its final norm. The triangle inequality for $D$
follows by sending each unit $x$ to $xx^\top/\sqrt 2$ with the Frobenius
norm and using the product Euclidean metric.

Apply a symmetry so that $(x_*,y_*)$ is within $d+\varepsilon$ of the test pair.
Write $\alpha,\gamma$ for the two acute or zero angles, adjusting signs. For
$s=D((x,y),(x_*,y_*))<1$,
$$
 \tan^2\alpha+\tan^2\gamma\le \frac{s^2}{1-s^2}.
$$
Thus whenever this sum is at most $r^2$, with $r>0$, the test pair comes
from normalizing $x_*+r a,y_*+r c$ for suitable $a\perp x_*$, $c\perp y_*$
with $\|a\|^2+\|c\|^2\le1$.

Along the path put
$$
 P(t)=B(x_*+ta,y_*+tc),\qquad
 R(t)=(1+t^2\|a\|^2)^2(1+t^2\|c\|^2).
$$
Both are polynomials of degree at most six. The ratio $P/R$ has a local
minimum at zero, with value $\beta$. Since $R'(0)=0$ and $R''(0)\ge0$,
$P'(0)=0$ and $P_2=P''(0)/2\ge0$. We use
$$
 L R(t)\le P(t)\le U R(t),\qquad
 L=-4120/10^6,\quad U=889863609913/6400000000000
$$
from the [global lower bound](STATBOUND.md) and [sharp upper bound](SHARP.md).
For $z=\|a\|^2$ maximize $(1+zt^2)^2(1+(1-z)t^2)$ on $0\le z\le1$.
The derivative has the sign of $1+2t^2-3zt^2$ for $t\ne0$, so
$$
 R(t)\le W(t)=
 \begin{cases}
 (1+t^2)^2,& |t|\le1,\\
 4(2+t^2)^3/27,& |t|>1.
 \end{cases}
$$

## A four-point lower bound

For $d\le0.124$ use $r=1/8$. The preceding angle estimate permits this
choice. The polynomial $(P(t)-\beta-P_2t^2)/t^3$ has degree at most three.
Interpolate it at $t_j\in\{-12,-8/5,12/25,8/3\}$, and set
$$
 w_j=\left(\frac r{t_j}\right)^3
       \prod_{k\ne j}\frac{r-t_k}{t_j-t_k}.
$$
Then
$$
 P(r)=(1-\textstyle\sum_j w_j)\beta+
       (r^2-\textstyle\sum_j w_jt_j^2)P_2+\sum_j w_j P(t_j).
$$
The first two coefficients are positive. For positive $w_j$ use
$P(t_j)\ge L W(t_j)$ and for negative $w_j$ use $P(t_j)\le U W(t_j)$.
The [rational arithmetic check](verify_tube.py) gives
$$
 P(r)>(1-\textstyle\sum_j w_j)b+
 \sum_j w_jW(t_j)\begin{cases}
 L,&w_j>0,\\ U,&w_j\le0
 \end{cases}
 >\frac{19}{10^6}W(r).
$$
Dividing by $R(r)$ proves the first claim.

## A competing global minimum would give a double root

Suppose $d\le0.233$ and the value at the test pair is the global minimum
$m\le0$. We may now take $r=0.24$. The polynomial
$$
 Q(t)=\frac{P(t)-mR(t)}{\beta-m}
$$
is nonnegative for all real $t$ and vanishes at $r$. Also $Q(0)=1$,
$Q'(0)=0$ and $Q''(0)\ge0$. Dividing out the double root gives
$$
 Q(t)=(1-t/r)^2(1+2t/r+e_2 t^2+e_3 t^3+e_4 t^4).
$$
Here $e_2\ge3/r^2$ by the second derivative and $e_4\ge0$ by nonnegativity.
The quotient evaluated at $2$ and $-2$ therefore has average at least
$1+12/r^2$. But $W(\pm2)=32$, so
$Q(\pm2)\le32(U-m)/(\beta-m)\le32U/b$. Averaging after division yields
$$
 1+12/r^2\le 32\,\frac Ub\,\frac{r^2(r^2+4)}{(4-r^2)^2}.
$$
The left side exceeds $209$ and the right side is less than $204$.
This contradiction proves the second claim.

Run the component checks linked above and then run
`python -B -O verify_tube.py` for the rational implications in this note.
