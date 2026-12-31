# Background and the first upper bound

The original [five-page review](sextic_bounds.pdf) records the literature considered at the start of the search and a nonconstructive upper bound of 208. The [87-variable construction](../examples/87/README.md) supersedes that bound. The review is preserved with its [LaTeX source](sextic_bounds.tex).

* **Pages 1–2.** The small-dimensional results and a proof that coordinatewise sign symmetry rules out a counterexample in five variables. This also applies after an invertible linear change of coordinates.
* **Pages 3–5.** A Gaussian comparison argument that proves existence in 208 variables. The [arithmetic check](check_bound.py) verifies the differential inequalities and numerical constants. See its [output](verification.txt).

## Why sign symmetry matters in five variables

Write a sign-invariant sextic as

$$
f=\sum_i a_i x_i^6+\sum_{i\ne j}b_{ij}x_i^4x_j^2
+\sum_{i<j<k}c_{ijk}x_i^2x_j^2x_k^2.
$$

Convexity gives $a_i\ge0$ and $b_{ij}\ge0$ by evaluation of the form and the directional Hessian on the axes. Put $q_i=\tfrac12\partial_{ii}f|_{x_i=0}$. This is a nonnegative quadratic form in the four remaining squared coordinates, in the sense that its matrix is copositive. By the [decomposition theorem for copositive matrices of order at most four](https://www.math.univ-toulouse.fr/~mongeau/JBHU-copositive.pdf), the matrix is a sum of a positive semidefinite matrix and an entrywise nonnegative one. Substituting the squared coordinates gives an SOS quartic. Counting each three-index term three times gives

$$
f=\sum_i a_i x_i^6+\tfrac23\sum_{i\ne j} b_{ij}x_i^4x_j^2
+\tfrac13\sum_i x_i^2 q_i.
$$

Each term on the right is SOS.

## External lower bound

The [four-variable theorem and Lean release](https://github.com/karma012382/convex-forms-sos-46-lean4-v1/releases/tag/v1.0.0) are external work by Kangsu Kim. The [formal statement](https://github.com/karma012382/convex-forms-sos-46-lean4-v1/blob/main/lean/ConvexSextic46/SOS.lean) assumes homogeneity of degree six and global convexity. This repository does not include a Lean build. The Python computation for the historical upper bound is independent of that result.
