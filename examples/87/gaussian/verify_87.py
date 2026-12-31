"""Check the finite algebra for the 87-variable existence proof.

Python 3.9+, standard library only. No floating point, random samples or
assert statements. The cited analytic inequalities are used in the note.
No list of coefficients or individual polynomial certificate is claimed.
"""
from fractions import Fraction as Q
from math import comb, factorial, prod
from itertools import product


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


n, p = 87, 28
D, N = comb(n+5, 6), comb(n+2, 3)
T, S = D-comb(n+3, 4), Q(D, N)
B = Q(n*(n+2)*(n+4), 15)
h_upper, m_upper = Q("6.585"), Q("183.55")


def matrix():
    check(S == Q(comb(n+5, 3), 20), "row variance")
    upper_moment, factor = Q(0), Q(1)
    for j in range(1+p//2):
        r = p-2*j
        upper_moment += factor*Q(comb(2*r, r), r+1)*S**r
        if r >= 2:
            pairs = sum(i*(2*r-2-i) for i in range(1, 2*r-2))
            check(pairs == comb(2*r-1, 3), "derivative count")
            factor *= Q(r*pairs, 2*(j+1))*S
    check(N*upper_moment < 2*m_upper**(2*p), "spectral bound")
    print("PASS  positive largest eigenvalue in expectation <", m_upper)


def harmonic():
    # Recurrence from applying the Laplacian to the reproducing kernel.
    coeffs = [Q(1)]
    for j in range(1, 4):
        coeffs.append(-coeffs[-1]*Q((8-2*j)*(7-2*j), 2*j*(n+10-2*j)))
    # Extract [a^2 b^2] for vectors x+a*y, x+b*y as a polynomial in c=x.y.
    # Entries are (degree in a, degree in b, degree in c, coefficient).
    u = [(0, 0, 0, 1), (1, 0, 1, 2), (2, 0, 0, 1)]
    v = [(0, 0, 0, 1), (0, 1, 1, 2), (0, 2, 0, 1)]
    dot = [(0, 0, 0, 1), (1, 0, 1, 1), (0, 1, 1, 1), (1, 1, 0, 1)]
    rows = []
    for j in range(4):
        row = [0]*5
        for term in product(*([u, v]*j + [dot]*(6-2*j))):
            if sum(z[0] for z in term) == sum(z[1] for z in term) == 2:
                row[sum(z[2] for z in term)] += prod(z[3] for z in term)
        check(row[1] == row[3] == 0, "even powers")
        rows.append(row[::2])
    check(rows == [[15, 120, 90], [7, 116, 102], [5, 100, 120], [9, 72, 144]],
          "variance expansion")
    scaled = [sum(coeffs[j]*rows[j][i] for j in range(4)) for i in range(3)]
    gamma = scaled[0]/15
    check(gamma == Q(49740, 53599), "harmonic variance constant")
    check(all(z <= 15*gamma*w for z, w in zip(scaled, [1, 8, 16])),
          "variance comparison")
    print("PASS  harmonic variance at most", gamma/15)
    return gamma


def curvature(gamma):
    k, l = 12*n, 6*n
    r = lambda j: Q(2*j, n+2*j)
    s = r(k)*Q(2*k-2, n+2*k+2)
    entropy_product = Q(9, 5)
    for j in (k, l):
        Z = prod(Q(2*i+1, n+2*i) for i in range(j))
        mean = Q(2*j+1, n+2*j)
        ratio = Q(2*j+3, n+2*j+2)
        second = mean*ratio
        check(mean-(1-mean)/(n-1) == r(j), "second zonal coefficient")
        if j == k:
            check(second - 6*(mean-second)/(n-1)
                  + 3*(1-2*mean+second)/((n-1)*(n+1)) == s,
                  "fourth zonal coefficient")
        entropy_product *= ratio**j/Z
    check(entropy_product < sum(Q(250**i, factorial(i)) for i in range(321)),
          "entropy via exponential series")
    a = 1+4*(1-r(k)*r(l))/n
    check(2*250*gamma*a**2 < 15*(s*r(l)*h_upper)**2, "curvature bound")
    print("PASS  entropy < 250 and expected curvature <", h_upper)


def main():
    check((D, N, T, S, B) == (713068356, 113564, 710513166, 6279, Q(234871, 5)),
          "dimensions and norm")
    matrix()
    curvature(harmonic())
    rhs = Q(25, 2)*B*m_upper*h_upper
    check(rhs < T-1 < Q(T*T, T+1), "strict contradiction")
    print("PASS  RHS =", rhs, "< T-1 =", T-1)
    print("PASS  strict margin =", T-1-rhs)


if __name__ == "__main__":
    main()
