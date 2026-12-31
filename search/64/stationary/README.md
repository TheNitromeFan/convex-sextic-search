# Testing the 64-variable sextic at potential minima

**Global convexity remains open.** The [integer form](NON_SOS.md) is outside the SOS cone. On the two unit spheres write
$$
  B(x,y)=\frac{D^2F(x)[y,y]}{30\cdot 10^{12}}.
$$
These tests narrow the set of possible counterexamples and exclude a class of proofs based on first derivatives.

## New results

- [First-order obstruction](STATIONARY.md). At bidegree $(8,2)$ no polynomial combination of the first derivatives of $B$ can equal a sum of squares plus a positive multiple of $\|x\|^8\|y\|^2$. Even without the positive multiple the only possible squared polynomials lie in the span of the 64 direction derivatives. The [block calculation](BLOCKS.md) explains the symmetry reduction and exact checks.
- [Angle bound](ANGLE.md). At any nonpositive minimizing pair, $|x^\mathsf{T}y|<0.388$. More generally the squared projection of a unit $x$ onto the entire nonpositive eigenspace is at most $0.150001$.
- [Real product directions](FRAME.md). An orthogonal change of variables identifies $x$ with a real tensor having six indices of size two. If its squared overlap with some unit product tensor is at least $0.7$, then $B(x,y)\ge1/20000$ for every unit $y$.

The obstruction is proved by a functional on polynomial coefficients. This functional has no asserted representation by evaluation at real points. The two geometric bounds apply to actual vectors.

The [unconditional lower bound](LOWER.md) and [one-bit symmetry result](PRODUCT.md) are included because the angle proof uses their coefficient constructions. None of the tests proves nonnegative curvature everywhere.

## Replay

Use 64-bit Python 3.10 or newer, NumPy, SciPy and a C++17 compiler available as `g++`. Run `python -B -O check_all.py` after extraction. For the first-order obstruction alone use `python -B -O verify.py`. The direction angle and product overlap scripts are [verify_co.py](verify_co.py) and [real_verify.py](real_verify.py). Floating factorizations in the first-order proof only propose factors whose exact residuals are checked separately.

