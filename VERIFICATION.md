# Verification guide

Run the commands below from the repository root. Use a writable checkout and 64-bit Python 3.10 or later. The standard-library checks cover the 87-variable result and the four non-SOS certificates. For the remaining checks, install NumPy 2.x and SciPy. Several large verifiers compile C++17 code using `g++` with support for 128-bit integers.

## Integrity and the 87-variable result

~~~sh
python check_files.py
python -I -O examples/87/verify.py
python -B -O examples/87/reference.py
python -I -O examples/87/gaussian/verify_87.py
python -I -O background/check_bound.py
~~~

The [manifest](SHA256SUMS.txt) covers the tracked files other than itself. Its check detects missing or altered files. The mathematical checks are separate.

* The [deterministic proof](examples/87/construction.pdf) derives analytic estimates and explains how to fix each auxiliary coordinate. The [verifier](examples/87/verify.py) checks the constants, moment estimates, quadrature identities, final inequality and coefficient bound. A successful run ends with `PASS  all finite checks. Coefficients are specified recursively.`
* [reference.py](examples/87/reference.py) imports the local verifier. Run it without `-I`. Its default tests exercise the component formulas on small cases. The full `construct()` routine is impractical at this dimension. The [recorded output](examples/87/verification.txt) covers the verifier and the default tests.
* The [Gaussian proof](examples/87/gaussian/existence_87.pdf) and [historical argument](background/sextic_bounds.pdf) have separate arithmetic checks for the bounds 87 and 208. See the [Gaussian output](examples/87/gaussian/verification.txt) and [historical output](background/verification.txt).

## Candidate separation

~~~sh
python -B -O search/64/exact.py
python -B -O search/81/non81.py
python -I -O search/140/non.py
python -I -O search/200/non.py
~~~

Each program checks a linear functional on cubic squares and its negative value on the given sextic. For example, the [64-variable run](search/64/non_sos_log.txt) has seven positive reduced blocks with orders 1, 1, 2, 5, 14, 41 and 122. Its exact pairing is $-925751038691450475520$. Convexity requires an additional argument.

## The 64-variable candidate

~~~sh
python -m pip install "numpy>=2,<3" scipy
python -B -O search/64/verify_minimum.py
python -B -O search/64/verify_sharp.py
python -B -O search/64/witness.py
python -B -O search/64/tencheck.py search/64/ten.bin.gz 46 .003032 .003033 1
~~~

The first two verifiers give the scalar extrema. The witness and the [degree-ten check](search/64/TEN.md) bound the curvature minimum from above and below, respectively. The last command needs `g++`. It checks a separate shifted inequality in 114,937 coefficient classes. The [recorded result](search/64/ten-replay.txt) ends with `PASS 1 times B is greater than -3033/1000000`.

To reproduce the main support theorem and the additional real-coordinate and rotation results, run

~~~sh
python -B -O search/64/verify_support.py
python -B -O search/64/verify_real_pair.py
python -B -O search/64/verify_turns.py
~~~

The support driver includes 678 eight-coordinate cases. The [case directory](search/64/README.md) lists all other commands, including the stationary obstruction and the symmetric restriction. Run the large checks sequentially to limit memory use. Setting `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS` and `MKL_NUM_THREADS` to 1 can speed up the small matrix operations. Some programs use floating point to suggest factors and then verify integer products and rational residual bounds. The resulting factors and timing can vary across platforms.

## The 81-variable candidate

~~~sh
python -B -O search/81/large81.py
python -B -O search/81/interval.py
python -B -O search/81/verify_positive.py
~~~

The [family check](search/81/LARGE_81.md) allows arbitrary directions at the specified base points. The [interval check](search/64/BOUNDS.md) gives a global interval and verifies the neighborhood radius using the family bound. The [positivity verifier](search/81/POSITIVE.md) concerns the value of the form. It defaults to NumPy. For the faster backend used in the [recorded run](search/81/positive_log.txt), append `--backend cpp` with `g++` available.

## Audits and numerical exploration

The [64-variable controls](search/64/control.py), [restriction audit](search/64/audit.py) and [81-variable controls](search/81/control.py) test rejection of incorrect claims or altered data. Run them with `python -B -O` and the indicated paths. The optional numerical searches in [64](search/64/NON_SOS.md), [140](search/140/README.md) and [200 variables](search/200/README.md) are separate from these verification steps. Their sampled minima do not certify a global lower bound.
