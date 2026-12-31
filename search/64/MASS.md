# Excluding concentration in one complementary pair

Use the [64-variable form](NON_SOS.md) and its normalized directional Hessian $B(x,y)=D^2 f(x)[y,y]/30$ with $f=10^{-12} F$. Write $M(x)=D^2 f(x)/30$, $r=\|x\|^2$, $s=\|y\|^2$, $d=x^\mathsf{T}y$, and $D(x,y)=x^\mathsf{T}M(x)y$. Put
$$
Q(x)=\sum_{j=0}^{31}|z_j|^4.
$$
For nonzero $x$, if $Q(x)/r^2>0.900001$, **all nonzero directions have strictly positive curvature**. In particular, this holds if any one of the 32 complementary pairs carries at least $0.949$ of the squared norm, since $0.949^2>0.900001$.

## Certificate

Take the exact decimal values
$$
a=54.1780765802437,\qquad b=-7.3929451390271,\qquad t=0.9.
$$
The file [mass.json.gz](mass.json.gz) contains $10^6t,10^{13}a,10^{13}b$ and 84 matrices for the construction in [the octic proof](LOWER.md). The script [verify_mass.py](verify_mass.py) checks
$$
 (t+10^{-6}) r^3s -rsQ + a r B(x,y)+b d D(x,y)\ \ge\ 0
$$
for every $x,y$. The terms $r^3s,rB,dD$ use the same placements of complementary rows, orbit counts, and denominators as in [the angle proof](ANGLE.md). For $rsQ$ the eight rows in order are
$$
 (i,i,j,k,63-i,63-i,63-j,63-k),\qquad 0\le i,j,k<64.
$$
Each summand has weight $1/8$ because the sums defining $Q,r,s$ each count one label per pair. These arrays have exactly the four normalized columns $(0,0,h,l,1,1,1-h,1-l)$ for $h,l\in\{0,1\}$ as their possible column values. Their ordered count is $64^3$. The verifier uses twice the weight of the radial expansion for these terms. It checks that the absolute residual summed in the basis of class averages is below $10^{-6}$ before adding the error allowance. Every average has modulus at most one on the unit spheres. Homogeneity gives the displayed bound. The checked size limits and integer matrix arithmetic are the same as in the angle proof.

For a unit eigenvector $y$ at a unit $x$, write $M(x)y=\lambda y$. Then $D(x,y)=\lambda d$ and $a+b d^2\ge a+b>0$. Consequently
$$
 \lambda\ge \frac{Q(x)-0.900001}{a+b d^2}.
$$
Applying this to a least eigenvector proves the claim by homogeneity. This leaves open the possibility of nonpositive curvature at less concentrated vectors.

Run `python -B -O verify_mass.py` with NumPy, the compressed file, `product_verify.py` and `data.py` in the same directory.
