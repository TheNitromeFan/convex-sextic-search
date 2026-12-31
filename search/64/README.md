# The 64-variable sextic and the sign of its Hessian

**The global sign remains open.** For the [specified integer sextic](NON_SOS.md), let $B(x,y)=D^2F(x)[y,y]/(30\cdot10^{12})$. The unrestricted minimum on the product of unit spheres satisfies
$$
 -0.003033 < \min_{\|x\|=\|y\|=1} B(x,y) < 0.00032824539.
$$

The [degree-ten lower bound](TEN.md) uses 130 positive definite matrices and an exact residual bound for 114,937 classes. It improves the [stationary lower bound](STATBOUND.md) of $-0.004120$ and the [octic estimate](LOWER.md) of $-0.004351$. The upper endpoint follows from [an integer pair](witness.py). Convexity requires the minimum to be nonnegative.

On the unit sphere the value $f=F/10^{12}$ has [sharp minimum](MINIMUM.md) $0.022975962415$ and [sharp maximum](SHARP.md) $889863609913/6400000000000$. All scalar minimizers have positive curvature in every direction.

## Which cases remain

**Any nonpositive global minimum needs at least nine active complex coordinates in its base.** Their corresponding six-bit sign vectors must generate the full lattice of integer vectors with all entries of the same parity. The [main support theorem](SUPPORT.md) proves the lower bound $B(x,y)\ge 9\cdot10^{-6}$ on every excluded family of unit pairs. By the [angle-dependent upper bound](TILT.md), the squared distance from the base of a nonpositive global minimizer to every such excluded subspace must exceed $23\cdot10^{-6}$. This also gives a necessary condition after dropping small coordinates.

The [classification of finite rotations](FINITE_SECTIONS.md) gives six families. The proofs cover [two-bit ties](ALIGNED.md), [four-bit parity](PARITY4.md), [six-bit parity](PARITY.md) and [odd prime orders](CYCLIC.md). The [basis lemma](EXCHANGE.md) and [small-support test](SMALL.md) handle the remaining sets of up to eight coordinates. The [real-section calculation](PLANES.md) gives stronger estimates on most of the lower-rank cases.

For every real base, the curvature is strictly positive on nonzero directions with [up to three complex coordinates](THREE.md) when the base is nonzero. There are [stronger constants for one and two](TWO.md). The [four-coordinate face theorem](RECTANGLE.md) covers any direction supported on a two-dimensional face of the six-bit cube and its complement. [Stationarity under rotations](ORBIT.md) excludes a minimizing direction in the real span of the base and its six infinitesimal bit rotations if the minimum is nonpositive. The [distance estimate](SEPARATION.md) makes this quantitative. For two bits at a time there are direct lower bounds on [tangent directions](TANGENT.md) and [finite rotations](TRANSPORT.md).

At a nonpositive global minimum the [two-dimensional inequalities](BINARY.md) and [stationary scalar bound](CRITICAL.md) force $0.025568<f(x)<0.118001$. Also, the base point is more than $0.8422$ away from the space spanned by the infinitesimal bit rotations of both vectors, improving the [earlier distance estimate](REVERSE.md). Even without stationarity, $B(x,y)\le0$ requires $0.024977<f(x)<0.120001$ by the same two-dimensional inequalities and the [upper estimate](DENSE.md).

The [base neighborhood](BASE_TUBE.md) guarantees positive curvature in every direction within sine distance $0.021$ of the orbit of the displayed center. The [joint neighborhood](TUBE.md) gives positivity up to distance $0.124$ in the two-vector metric defined there. A nonpositive global minimizer would need base distance greater than $0.056$ and joint distance greater than $0.233$.

The [curvature estimate](TILT.md) applies to **all** unit pairs. With $U=889863609913/6400000000000$,
$$
 B(x,y)\le 1/20+(U-1/20)(x^\mathsf T y)^2 .
$$
Thus at most one eigenvalue of the normalized Hessian can exceed $1/20$.

## Further verified families

The following results also allow points with many nonzero coordinates. The numerical bounds here refer to unit pairs.

| Hypothesis | Conclusion |
| --- | --- |
| The base is fixed by permutations of the first three and last three bits separately, or lies in a symmetry image of this family | [Every direction](PROOF.md) has $B\ge0.00020998049$. The [restricted sextic](RESTRICTION.md) is convex and SOS and fails SOS-convexity. The [neighborhood proof](BOUNDS.md) extends positivity to a distance of $0.00057$. |
| A real tensor product basis gives at most two active coordinates in either argument | [Real tensor pairs](REAL_PAIR.md) give $B>0.000199$, improving to $B>0.000849$ for labels differing on fewer than six bits. |
| The direction is obtained by a quarter-turn on each bit of any chosen subset | [Quarter-turn products](TURNS.md) give $B\ge0.000099$. For odd subsets the bound improves to $0.000199$ throughout the plane spanned by the base and its image. |
| A complex coordinate has squared modulus at least $0.78$ | [All directions](COORDINATE.md) have $B\ge0.000049$. See the earlier [concentration bound](MASS.md). |
| The squared overlap with a real unit product tensor is at least $0.7$ | [Product overlap](stationary/FRAME.md) gives $B\ge1/20000$ in every direction. |
| The direction is the one in the integer witness, or a symmetry image | [Every base](DIRECTION.md) has $B>0.00032820$. |

## Other results

* [The local minimum](LOCAL.md) near the best witness is certified to within $2\cdot10^{-20}$ of an explicit rational number, approximately $0.000328245385546458$. It gives an upper bound on the global minimum.
* [The sharp maximum](SHARP.md) of the normalized sextic is $889863609913/6400000000000$ on the unit sphere. Together with [scalar positivity](POSITIVE.md) this gives a sharp upper bound for absolute normalized curvature. The [binary reduction](HARMONIC.md) gives necessary conditions on any plane containing a nonpositive pair.
* [Complex powers](POWERS.md) give a single exact obstruction covering all positive integer powers of the independent complex base coordinates. This rules out a type of SOS proof. It does not establish a negative value at any real point.

* [Separation from one-bit products](SPIN.md) uses a real $2\times32$ matrix for any chosen bit. For a unit base point let $w$ be the smaller of its two squared singular values. If $w\le0.000056$ for any bit, every unit direction has $B>0.000004$. At a nonpositive global minimizer, $w>0.00225$ for every bit.
* [Bit-flip substitutions](SUBSTITUTIONS.md) give seven equivalent tests of nonnegativity using variable direction parameters. All seven substituted polynomials fail to be sums of squares. The proof uses an integer separating functional for each nontrivial type. These functionals do not supply a real counterexample to convexity.
* [Linear direction maps](LINEAR.md) extend the obstruction to every symmetry-invariant space of linear maps that spans all directions at a generic base point. This result uses the earlier [multiplier obstruction](obstruction/OBSTRUCTION.md).
* [The original sextic](NON_SOS.md) is itself outside the sum-of-squares cone.

Two further [multiplier](quadratic/README.md) and [first-derivative](stationary/STATIONARY.md) obstructions restrict possible SOS proofs. See the [search record](../README.md) for their scopes. The [original sparse proof](SPARSE.md) and [negative controls](controls.txt) document early tests.

## Replay

Use 64-bit Python 3.10 or later with NumPy 2.x. The degree-ten checks also need a C++17 compiler named `g++` with 128-bit integers. In the extracted directory run

~~~sh
python -B -O tencheck.py ten.bin.gz 46 .003032 .003033 1
python -B -O verify_minimum.py
python -B -O verify_binary.py
python -B -O verify_dense.py
python -B -O verify_tube.py
python -B -O base_tube.py
python -B -O verify_real_pair.py
python -B -O verify_turns.py
~~~

The logs cover the [degree-ten bound](ten-replay.txt), [scalar minimum](minimum-replay.txt), [binary restrictions](binary-replay.txt), [scalar upper estimate](dense-replay.txt), [joint neighborhood](tube-replay.txt), [base neighborhood](base-tube-replay.txt), [real tensor pairs](real-pair-replay.txt) and [quarter-turns](turns-replay.txt). The remaining results and underlying checks are below.

~~~sh
python -B -O check_all.py
python -B -O verify_align.py
python -B -O finite_sections.py
python -B -O verify_cyclic.py
python -B -O verify_par4.py
python -B -O verify_parity.py
python -B -O exchange.py
python -B -O verify_small.py
python -B -O verify_eight.py
python -B -O verify_two.py
python -B -O verify_three.py
python -B -O verify_rect.py
python -B -O verify_tilt.py
python -B -O verify_critical.py
python -B -O verify_co.py
python -B -O verify_reverse.py
~~~

The first command checks 27 support sectors, rotation bounds, the local minimum, scalar inequalities, non-SOS result, upper witness, bit-flip and power certificates, global lower bound and earlier [product family](PRODUCT.md). See the [main run](replay.txt). The next eight commands have recorded runs for the [aligned sector](alignment.txt), [finite classification](finite-replay.txt), [odd prime sections](cyclic-replay.txt), [four-bit parity](par4-replay.txt), [six-bit parity](parity-replay.txt), [basis exchange](exchange-replay.txt), [six and seven coordinates](small-replay.txt) and [eight coordinates](eight-replay.txt). Floating point proposes some factors and prints approximate residuals. The verification decisions use integer or rational arithmetic.

The [support driver](verify_support.py) runs the checks for the main support theorem in one command, `python -B -O verify_support.py`. It uses the same component scripts and sets the numerical libraries to one thread. The [combined run](support-replay.txt) goes through scalar positivity. The last two checks in the updated driver, for directions on a face and the angle-dependent upper bound, were run separately. The optional [counting audit](audit_tilt.py) has a [separate log](tilt-audit.txt). The direction tests have recorded runs for [two coordinates](two-replay.txt), [three coordinates](three-replay.txt) and [four on a face](rect-replay.txt). The [curvature replay](tilt-replay.txt) verifies all 177 coefficients of the angle-dependent upper bound. The final three commands test the [stationary value](critical-replay.txt), [angle bound](co-replay.txt) and [distance comparisons](reverse-replay.txt). The scripts that construct factors during verification can take several minutes on a laptop. For faster runs on small matrices set `OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` to 1 in the current shell before starting Python.

For the general linear-family theorem, run both commands below as well. The second needs a C++17 compiler available as `g++`. Run them sequentially to limit peak memory use.

~~~sh
python -B -O verify_family.py
python -B -O obstruction/verify.py
~~~

The [family run](family-replay.txt) covers the 137 minimal cases. The [multiplier replay](multiplier-replay.txt) checks the earlier obstruction. Both verifiers use the same sextic coefficients as the other checks.

The separate files for the [older octic bound](LOWER.md) and [angle estimate](ANGLE.md) explain the earlier coefficient conventions. The optional local minimization code described in the definition note is separate from the proof checks.

For the earlier symmetry, concentration and obstruction results, run the following commands from this directory.

~~~sh
python -B -O verify_slice.py
python -B -O restriction.py
python -B -O audit.py
python -B -O check_direction.py
python -B -O quadratic/verify_obstruction.py
python -B -O stationary/check_all.py
~~~

The recorded runs cover the [symmetric base](verify_log.txt), [restriction](restriction_log.txt), [audit](audit_log.txt), [direction and concentration](direction-replay.txt), [quadratic multiplier](exact_checks.txt) and [stationarity and product overlap](stationary/replay.txt). The last command also needs SciPy. The [81-variable instructions](../81/README.md) include the other half of the shared neighborhood proof.
