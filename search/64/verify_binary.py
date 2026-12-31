"""Exact comparisons for BINARY.md. Only Python 3.8 or later is needed."""
from fractions import Fraction as F
from math import comb

L = F("0.0229759624")
U = F(889863609913, 6400000000000)
M = F("0.003033")


def check(test):
    if not test:
        raise ValueError("Comparison failed")


def scalar_bounds():
    # f(x+t*y) and the two inequalities at (x +/- z*y, x -/+ s*z*y).
    for stationary in (False, True):
        if stationary:
            z, s, t = F("1.22"), F("0.33"), F("0.27")
        else:
            z, s, t = F("1.24"), F("0.36"), F("0.24")
        q = 8*s - 6*s*s - 1
        k = 1/(q*z**4)
        H = 15*t**4*k
        D = 1 + H
        P = (6 - 8*s + s*s)*z**2
        R = (4 - 2*s)*z + (4 - 12*s + 4*s*s)*z**3
        J = (2*s - 4*s*s)*z**5
        A = 1 + z*z
        B = 1 + s*s*z*z
        n0 = A*A*B
        n1 = z*(4*A*B - 2*s*A*A)
        n2 = z*z*(4*B - 8*s*A)
        n3 = -8*s*z**3
        check(q > 0 and J > 0 and H*q*z**4 == 15*t**4)
        C = 1 + t*t
        a = L*C**3 - U*(t**6 + H*s*s*z**6)
        if stationary:
            eta = 6*t**5/(H*J)
            check(0 < eta < 1)
            coeff = [a, 6*L*C*C*t, 12*L*C*t*t, 8*L*t**3,
                     15*t*t + H*(P-n0),
                     6*t + 20*t**3 + H*eta*(R-n1),
                     -H*n2, -H*eta*n3]
            target = "0.025568 0.041337 0.020805 0.003490 0.9834 1.8854 0.1006 0.0656"
        else:
            coeff = [a-M*H*n0, 12*L*C*t*t-M*H*n2, 15*t*t+H*P]
            target = "0.024977 0.016700 0.94143"
        check(all(v/D > F(tgt) for v, tgt in zip(coeff, target.split())))
        print("scalar", "stationary" if stationary else "unrestricted", target)


def power(a, b, n):
    return [comb(n, j)*a**(n-j)*b**j for j in range(n+1)]


def row(kind, a, b, c=0, d=0):
    r = a*a + b*b
    if kind == "L":
        return power(a, b, 6), L*r**3, 0
    if kind == "U":
        return [-v for v in power(a, b, 6)], -U*r**3, 0
    check(kind == "P")
    z = power(a, b, 4)
    q = [sum(z[j-i]*h for i, h in enumerate([c*c, 2*c*d, d*d])
             if 0 <= j-i <= 4) for j in range(7)]
    return q, 0, -r*r*(c*c+d*d)


def gradient(r, indices):
    rows = [row(*h) for h in indices]
    target = [0] + power(1, r, 5)
    # Solve the transposed system, then check the resulting identity directly.
    T = [list(h)+[v] for h, v in zip(zip(*[p[0] for p in rows]), target)]
    for j in range(7):
        k = next(i for i in range(j, 7) if T[i][j])
        T[j], T[k] = T[k], T[j]
        T[j] = [F(v, T[j][j]) for v in T[j]]
        for k in range(7):
            if k != j:
                T[k] = [q-h*T[k][j] for q, h in zip(T[k], T[j])]
    w = [q[-1] for q in T]
    check(min(w) > 0)
    for j in range(7):
        check(sum(t*p[0][j] for t, p in zip(w, rows)) == target[j])
    alpha, beta = [sum(t*p[i] for t, p in zip(w, rows)) for i in (1, 2)]
    if r == F("0.69"):
        check(alpha + M*beta > F("0.000047") and beta < 0)
        check((1+r*r)*F("0.8230")**2 < 1)
    else:
        check(r == F("0.64") and alpha > F("0.00060"))
        check(beta < 0 and -beta < F("1.574"))
        check((F("1.574")-F("0.00060")/M)**2 < r*r*(1+r*r)**5)
        check((1+r*r)*F("0.8422")**2 < 1)
    print("gradient", r, "PASS")


if __name__ == "__main__":
    scalar_bounds()
    gradient(F("0.69"), [
        ("U", 1, 0), ("L", 1, 1), ("U", -1, 20), ("L", 23, 24),
        ("U", 24, -1), ("P", 7, 22, 24, 1), ("P", 23, 8, 0, 1)])
    gradient(F("0.64"), [
        ("L", 1, 1), ("U", 10, -1), ("L", 24, 23), ("P", 1, 3, 24, 1),
        ("U", -1, 12), ("P", 13, 4, 1, 16), ("U", 19, -2)])
