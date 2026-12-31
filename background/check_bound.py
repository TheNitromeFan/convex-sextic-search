"""Exact arithmetic for the 208-variable argument in sextic_bounds.pdf.

Run with Python 3.9+ using only the standard library. Checks the polynomial
identities behind the differential estimate and the numerical inequalities.
The Gaussian comparison theorems and mathematical proof are in the note.
No sextic is sampled and no particular counterexample is certified here.
"""
from fractions import Fraction as Q
from math import comb


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def dot(a, b, denominators):
    return sum(x * y / w for x, y, w in zip(a, b, denominators))


def poly(coeffs, t):
    return sum(a * t**i for i, a in enumerate(coeffs))


def verify_differential():
    # All Gram entries here are polynomials of degree <= 4 in t. In the
    # planar rows, columns 0 and 2 carry a common factor cs and columns
    # 1 and 3 are polynomials. In the products use (cs)^2=t(1-t).
    # Five distinct rational t suffice for the identities by interpolation.
    row1 = (12, 132, 492, 672, 192)
    row2 = (10, 100, 320, 320, 0)
    cross = (0, -20, -160, -320, 0)
    trace = (6, 32, 12)
    ts = set()
    for i in range(5):
        u = Q(i, 4)
        c, s = (1 - u*u)/(1 + u*u), 2*u/(1 + u*u)
        t = c*c
        ts.add(t)
        d = 1 + 4*t
        # P=(x.z)^4(y.z)^2 at x=e1 and y=c*e1+s*e2.
        P = (t, 2*c*s, s*s, Q(0))
        weights = [comb(6, j) for j in range(4)]
        require(15*dot(P, P, weights) + 10*t*t == d*d, "unit lift")
        # Differentiate P and then apply the quotient rule for T=P/d.
        Px = (Q(0), 4*t, 8*c*s, 4*s*s)
        Py = (2*c*s, 2*(s*s-t), -2*c*s, Q(0))
        a, b = [[d*v - 8*c*s*w for v, w in zip(row, P)] for row in (Px, Py)]
        scalar = 10*(2*c*s)**2
        aa = 15*dot(a, a, weights) + scalar
        ab = 15*dot(a, b, weights) + scalar
        bb = 15*dot(b, b, weights) + scalar
        require(ab == poly(cross, t), "off-diagonal")
        require(aa-ab == poly(row1, t), "first row")
        require(bb-ab == poly(row2, t), "second row")
        a, b = (4*t, 8*c*s, 4*s*s), (2*c, 2*s, Q(0))
        w = (6, 30, 60)
        require(15*(dot(a, a, w)+dot(b, b, w)) == poly(trace, t), "trace")
    require(len(ts) == 5, "distinct interpolation points")
    # Coefficient comparisons now prove inequalities for all t >= 0.
    require(all(v <= 0 for v in cross), "sign of off-diagonal")
    for coeffs, scale, power in [(row1, 12, 4), (row2, 10, 4), (trace, 10, 2)]:
        require(all(v <= scale*comb(power, j)*4**j
                    for j, v in enumerate(coeffs)), "coefficient comparison")
    print("PASS  Spherical lift and differential Gram inequalities")


def verify_bounds():
    n, p = 208, 48
    D, N = comb(n+5, 6), comb(n+2, 3)
    B, S = Q(n*(n+2)*(n+4), 15), Q(D, N)
    require(S == Q(comb(n+5, 3), 20), "variance")
    cat = Q(comb(2*p, p), p+1)
    upper = Q("12.26")
    require(cat < upper**24, "Catalan bound")
    m, h = 634, Q("24.68")
    require(N*(upper*S*S + Q(4, 3)*p**3*S)**24 < m**96, "matrix norm")
    # h^2/n > (sqrt(12/15)+sqrt(10/15))^2, by squaring positive sides.
    r, s = Q(12, 15), Q(10, 15)
    gap = h*h/n - r - s
    require(gap > 0 and gap**2 > 4*r*s, "curvature bound")
    rhs = Q(25, 2)*B*m*h
    require(rhs < D-2 < Q((D-1)**2, D), "strict contradiction")
    print(f"PASS  n={n}, p={p}, N={N}, D={D}, B={B}, S={S}")
    print(f"PASS  E m < {m}, E h < {h}")
    print(f"PASS  {rhs} < {D-2}, margin {D-2-rhs}")


if __name__ == "__main__":
    verify_differential()
    verify_bounds()

