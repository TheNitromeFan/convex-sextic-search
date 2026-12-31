# Search record

The goal is an evaluable convex sextic outside the SOS cone in fewer than 87 variables. Each entry here has an exact separating functional. The unresolved step in each case is positive semidefiniteness of the Hessian at every real point.

| Real variables | Representation | Definition and exact separation | Curvature evidence |
| ---: | --- | --- | --- |
| 64 | 32 independent complex coordinates with conjugate partners | [Proof](64/NON_SOS.md) · [Output](64/non_sos_log.txt) | [Global interval and restricted results](64/README.md) |
| 81 | Four indices of size three | [Proof](81/NON_SOS_81.md) · [Output](81/audit.txt) | [Global interval](64/BOUNDS.md) · [Nine-dimensional family](81/LARGE_81.md) |
| 140 | $4\times5\times7$ tensor | [Proof](140/NON_SOS.md) · [Output](140/non_sos_log.txt) | [Numerical probes](140/probe_log.txt) |
| 200 | $4\times5\times10$ tensor | [Proof](200/NON_SOS.md) · [Output](200/non_sos_log.txt) | [Numerical probes](200/probe_log.txt) |

The [140-variable](140/README.md) and [200-variable](200/README.md) leads are included to document the tensor search. Even a convexity proof for one of these forms would leave the [current upper bound](../examples/87/README.md) unchanged.

## Interpreting the tests

For a sextic $F$ and a unit pair $(x,y)$, evaluating $D^2F(x)[y,y]$ at one pair gives an **upper** bound on the global minimum. A negative value disproves convexity. A positive value, however small, leaves other pairs to check. The auxiliary vector $y$ contributes no variables to $F$.

Normalizations differ across the notes. For the 64-variable integer form the main bounds divide by $30\cdot10^{12}$, while the [early numerical probe](64/audit.txt) divides by $48\cdot10^{12}$. Multiply the latter by $48/30$ to compare them. The [81-variable family estimate](81/LARGE_81.md) divides by the Hessian of the radial sextic. The [spectral interval](64/BOUNDS.md) uses $D^2F/30$ on unit vectors. Each of the larger tensor probes uses $D^2F/(6\cdot10^9)$.

## What the 64-variable certificates rule out

* **A smaller example by restriction.** The [16-dimensional restriction](64/RESTRICTION.md) is convex and SOS. Its directional Hessian is outside the SOS cone, so the restriction fails SOS-convexity.
* **Two classes of SOS multipliers.** No nonzero [polynomial of degree at most two in both arguments together](64/quadratic/README.md) or [polynomial of degree at most four in the base alone](64/obstruction/OBSTRUCTION.md) makes the directional Hessian SOS.
* **A first-derivative proof at bidegree $(8,2)$.** The [stationary obstruction](64/stationary/STATIONARY.md) gives a precise limit on certificates using the gradient equations at this degree.
* **Substitutions.** The [linear direction theorem](64/LINEAR.md), [bit-flip tests](64/SUBSTITUTIONS.md) and [complex powers](64/POWERS.md) rule out further SOS representations.

These obstructions concern proof methods. None supplies a real pair with negative curvature. The [verification guide](../VERIFICATION.md) separates exact checks from optional numerical searches.
