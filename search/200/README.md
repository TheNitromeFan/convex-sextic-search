# A 200-variable search candidate with an exact non-SOS certificate

**Global convexity remains unproved.** This is a separate research lead. It is excluded from the certified examples.

## The candidate

The 200 variables are the entries of a real 4 by 5 by 10 tensor. [NON_SOS.md](NON_SOS.md) specifies the form as 16 integer-weighted contractions and explains the exact certificate for non-SOS. There are no coefficient files to fetch.

## Exact result

Run `python -I -O non.py` using Python 3.10 or later. No third-party packages are required. Eight exact positive-definiteness checks ensure that a rational linear functional is nonnegative on every cubic square. It evaluates to

$$
-\frac{34096857912820324887}{343403434000000}
$$

on this sextic. See [the verification log](non_sos_log.txt).

## Numerical convexity search

The auxiliary vector $y$ is a direction. The quantity minimized over unit $x$ and $y$ was

$$
\frac{y^\top\nabla^2F(x)y}{6\cdot10^9}.
$$

The [search log](probe_log.txt) records 20 starts in each of six tensor shapes, including the full dimension and five zero-padded subspaces. The lowest observed value was about $0.0006900711$. A positive value at all sampled local minima cannot rule out negative values elsewhere.

To repeat with NumPy and SciPy installed, run

```sh
python -B probe.py --restarts 20 --seed 20261230 --save new_pair.npz
```

The script checks all 16 contraction formulas against the matching definitions at a test pair and checks a directional derivative by finite differences. It also recomputes the best point in each shape using the matching definition. The supplied `pair.npz` records the lowest observed pair with arrays `x`, `y` and scaled value `h`. The numerical output can vary slightly across software versions.

