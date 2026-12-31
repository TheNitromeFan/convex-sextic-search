# How few variables can a convex sextic have without being a sum of squares?

Let $n_6$ be the least number of real variables in a convex homogeneous polynomial of degree six that cannot be written as a sum of squares (SOS) of real polynomials. The bounds documented here are

$$
\boxed{5 \le n_6 \le 87}.
$$

The lower bound follows from [Kangsu Kim’s four-variable theorem](https://github.com/karma012382/convex-forms-sos-46-lean4-v1/releases/tag/v1.0.0). A counterexample in fewer variables would extend to four by adding unused variables. Restricting an SOS representation back to the original variables would give a contradiction.

The upper bound comes from a [rational sextic in 87 variables](examples/87/construction.pdf). A deterministic rule specifies every coefficient. The rule has 713,068,356 steps and we have not expanded the polynomial.

**The 64- and 81-variable candidates are positive definite and provably outside the SOS cone. Global convexity remains open for both.** Proving convexity of either would lower the upper bound.

## The 87-variable construction

Write $R(x)=(\sum_{i=1}^{87}x_i^2)^3$. The construction gives a harmonic sextic $G$, positive rational constants $H,M$ and a sign $\varepsilon$ such that

$$
F=5H R+\varepsilon G,\qquad L=M R-\tfrac{2}{5}\varepsilon G.
$$

Here $L$ acts on sextics by the inner product of their symmetric coefficient tensors. The proof establishes

$$
\begin{aligned}
y^{\mathsf T}\nabla^2 F(x)y &\ge 0 &&\text{for all real }x,y,\\
L(q^2)&\ge 0 &&\text{for every real cubic form }q,\\
L(F)&<0.
\end{aligned}
$$

The [Gaussian argument](examples/87/gaussian/existence_87.pdf) proves existence. The [deterministic construction](examples/87/README.md) fixes one coefficient at a time while preserving a positive lower bound on a score that controls both convexity and separation. Multiplying $F$ by $79{,}034{,}941{,}440$ gives integer coefficients of magnitude below $2^{61}$.

The [verifier](examples/87/verify.py) checks the finite inequalities and all 11 quadrature rules. The [reference implementation](examples/87/reference.py) tests the formulas on small inputs. The [recorded output](examples/87/verification.txt) covers these computations. The [written proof](examples/87/construction.pdf) supplies the analysis and the induction over the full recursion.

## Search for smaller examples

| Variables | Construction | Certified results |
| ---: | --- | --- |
| **64** | [Six-bit labels and 32 conjugate pairs](search/64/NON_SOS.md) | [Non-SOS](search/64/exact.py), [sharp scalar minimum](search/64/MINIMUM.md), [global curvature bounds](search/64/README.md) and [positive curvature on restricted families](search/64/SUPPORT.md) |
| **81** | [A real $3\times3\times3\times3$ tensor](search/81/NON_SOS_81.md) | [Non-SOS](search/81/non81.py), [positive definiteness](search/81/POSITIVE.md) and [positive curvature in every direction on a nine-dimensional family](search/81/LARGE_81.md) |

### The 64-variable candidate

For the integer form $F_{64}$ put $f=F_{64}/10^{12}$ and $B(x,y)=D^2f(x)[y,y]/30$. On the unit sphere the exact minimum of $f$ is $0.022975962415$. Every minimizer has positive curvature in every nonzero direction. The separate question of convexity asks whether the minimum of $B$ is nonnegative. The [degree-ten certificate](search/64/TEN.md) and [integer witness](search/64/witness.py) give

$$
-0.003033 < \min_{\|x\|=\|y\|=1} B(x,y) < 0.00032824539.
$$

At any nonpositive global minimum, the base point would have [at least nine active complex coordinates](search/64/SUPPORT.md) and would satisfy $0.025568<f(x)<0.118001$ by the [lower](search/64/BINARY.md) and [upper](search/64/CRITICAL.md) estimates. The [16-dimensional restriction](search/64/RESTRICTION.md) illustrates a distinction important to this search. It is convex and SOS, yet its directional Hessian fails to be SOS.

### The 81-variable candidate

The 81 entries of $X$ are independent real variables. On the [nine-dimensional family](search/81/LARGE_81.md) and its symmetry images, the Hessian is positive definite at every nonzero base point, even for directions outside the family. The [global bounds](search/64/BOUNDS.md) extend this conclusion to a neighborhood of radius $0.000006$ on the unit sphere. Away from the verified region, the sign remains unresolved. [Proofs and checks](search/81/README.md)

## Five variables and related work

The first case left open by these bounds is five variables. For a convex sextic in five variables invariant under independent coordinate sign changes, the [argument on page 2](background/sextic_bounds.pdf#page=2) gives an SOS decomposition. The general case allows mixed terms that this symmetry excludes.

The [original literature review](background/README.md) covers the ternary proofs by [Zhu, Wei, Zou and Nie](https://github.com/erenup/convex-ternary-sextics-sos) and [Mao and Wang](https://arxiv.org/abs/2612.18636), the four-variable result and [Blekherman’s asymptotic existence theorem](https://arxiv.org/abs/0910.0656). Its earlier upper bound of 208 is superseded by the construction above. The [search record](search/README.md) also includes larger candidates in 140 and 200 variables and the approaches ruled out for the 64-variable form.

## Reproduce the results

The 87-variable checks use only the Python standard library. From the repository root, run

~~~sh
python check_files.py
python -I -O examples/87/verify.py
python -B -O examples/87/reference.py
~~~

The [verification guide](VERIFICATION.md) lists the dependencies and commands for the candidate certificates. The [companion quartic repository](https://github.com/TheNitromeFan/convex-quartic-search) studies the same question in degree four.

## Human and AI Contributions

**Human contributions.** Seokbin Lee set the research goal, directed the search for computationally tractable examples in fewer than 87 variables, and required a written proof and reproducible computational checks for each claimed example.

**AI contributions.** OpenAI’s ChatGPT and Codex surveyed the literature, developed the 87-variable construction, explored smaller candidates, and drafted the proofs. They also wrote and ran the verification programs, audited the certificates, and prepared the documentation.

The review was internal and AI-assisted. The four-variable theorem is independent work by Kangsu Kim. We have not rerun its Lean build.
