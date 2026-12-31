# An 81-variable sextic candidate

**Global convexity remains open for this candidate.** The four indices of $X$ each run from 0 through 2. Its 81 entries are independent real variables.

| Statement | Proof | Replay |
|---|---|---|
| Definition and strict separation from cubic squares | [Non-SOS](NON_SOS_81.md) | [non81.py](non81.py) |
| $F(X)>0.009\lVert X\rVert^6$ for nonzero $X$ | [Positive definiteness](POSITIVE.md) | [verify_positive.py](verify_positive.py) |
| Hessian bound on a nine-dimensional family and its symmetry orbit, all directions | [Restricted curvature](LARGE_81.md) | [large81.py](large81.py) |

For $R(X)=\lVert X\rVert^6$, consider $D^2F(X)[Y,Y]/D^2R(X)[Y,Y]$ with nonzero $X,Y$. On the restricted family its minimum lies between $8.308\times10^{-6}$ and $8.30807504\times10^{-6}$. The upper bound also applies to the unrestricted minimum. The lower bound is proved only on the indicated family and symmetry orbit. A continuity estimate in the positivity proof gives positive curvature in a small neighborhood.

The [global interval and neighborhood proof](../64/BOUNDS.md) uses a different normalization. For unit inputs and directions it gives

$$
-0.00901\le D^2F(X)[Y,Y]/30\le0.17001 .
$$

It also proves positive curvature in all directions within Euclidean distance $0.000006$ of the verified family on the unit sphere, including its symmetry images. See the [exact interval check](interval.py) and [recorded result](interval_log.txt). The global interval still allows negative curvature.

## Reproduction

Run the following from this directory with 64-bit Python 3.10 or newer and NumPy. The optional C++17 backend accelerates the global positivity check and requires `g++`. Omit `--backend cpp` for the slower NumPy version.

```sh
python non81.py
python verify_positive.py --backend cpp
python large81.py
python interval.py
python bottleneck81.py
python evaluate81.py
python control.py
```

The exact non-SOS test and the restricted Hessian proof use only the Python standard library. All certificate inputs are included. No SDP solver or research cache is required. The [positivity log](positive_log.txt) uses the C++ backend. See also [other checks](audit.txt) and [negative controls](controls.txt).

For direct evaluation use `evaluate81.sextic(x)` and `evaluate81.curvature(x,y)`. The latter returns one sixth of the directional second derivative. Set `exact=True` with integer or rational data. The [integer test pair](bottleneck81.py) gives the upper bound by independent exact contraction.

