# A rational convex non-SOS sextic in 87 variables

The seven-page [construction and proof](construction.pdf) defines a single homogeneous polynomial of degree six in 87 real variables. Its coefficients are given by a deterministic recursion, with a tie rule. The argument supplies a separating functional by the same recursion. There is no assumption that a random trial or a numerical optimization succeeded.

**Practical limitation.** There are 713,068,356 steps, each involving high moments. The definition is finite but impractical to expand. No table of the resulting sextic coefficients has been computed. A small exact verifier checks the proof's finite algebra and constants without computing this table.

Multiplying by 79,034,941,440 gives an integer sextic with each coefficient strictly smaller than 2^61 in absolute value. This storage bound applies to the final coefficients. Evaluating the recursion uses much larger intermediate integers.

## Files

- [construction.pdf](construction.pdf) gives the definition, proof, tensor conventions and complete grid of constants.
- [construction.tex](construction.tex) is the LaTeX source.
- [verify.py](verify.py) checks the exact arithmetic of the moment estimates, the harmonic kernel coefficients, all 11 quadrature rules and the strict final inequality.
- [reference.py](reference.py) implements the definition directly. Its default action tests component formulas on small cases. The full `construct()` function is supplied for mathematical clarity. It has prohibitive runtime and memory cost.
- [verification.txt](verification.txt) records the two successful tests.

## Reproduce the finite checks

From this directory, use Python 3.9 or newer with only the standard library.

```sh
python -I -O verify.py
python -B -O reference.py
```

The second command imports the local `verify.py`, so it should run without isolated mode. It checks projection in two and three variables, a Gaussian trace identity, an angular integral, the rational grid selection and the positive semidefiniteness test. Both programs raise errors explicitly even when Python optimization is enabled.

## Why the program can be short

The proof controls the whole recursion at once. At each step a degree-500 polynomial of one real variable has a positive quadrature rule on the listed grid. Its grid maximum is at least its Gaussian mean. Applying that fact at each coordinate preserves a strictly positive score. The last page shows why a positive score guarantees both convexity and strict separation from the SOS cone.

This is a research result with an internal audit. The verifier is an arithmetic companion to the proof. It does not formalize the analysis or independently evaluate all steps. The matrix estimate uses [Bandeira, Boedihardjo and van Handel, arXiv:2108.06312v2, Section 5.2](https://arxiv.org/pdf/2108.06312v2#page=32). No minimality or priority claim is made.

