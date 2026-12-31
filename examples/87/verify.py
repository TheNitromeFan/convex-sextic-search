"""Exact finite checks for a recursively specified convex non-SOS sextic.

Usage: python -I verify.py  (Python >= 3.9, standard library only).
Checks constants, harmonic variance, the averaging and interpolation bounds,
and all grid weights. Does not expand the 713,068,356 coefficient recursion.
See construction.pdf for the analytic proof, including the BBvH input.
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
    print("PASS  trace estimate, (E Tr X^56/2)^(1/56) <", m_upper)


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



from math import isqrt, lcm

q = 500
k, ell = 12*n, 6*n
z = Q(q, q-1)
r = lambda j: 2*j/(n+2*Q(j))
s = r(k)*Q(2*k-2,n+2*k+2)
a = 1 + 4*(1-r(z*k)*r(z*ell))/n


def Z(t):
    return prod(Q(2*i+1)/(2*t+2*i+1) for i in range((n-1)//2))


def curvature(gamma):
    for j in (k,ell):
        mean = Z(j+1)/Z(j)
        second = Z(j+2)/Z(j)
        check(Z(j) == prod(Q(2*i+1,n+2*i) for i in range(j)), "beta")
        check(mean-(1-mean)/(n-1)==r(j), "quadratic zonal factor")
        if j == k:
            check(second - 6*(mean-second)/(n-1)
                  + 3*(1-2*mean+second)/((n-1)*(n+1)) == s,
                  "quartic zonal factor")
        t = z*j
        mean = Z(t+1)/Z(t)
        check(mean-(1-mean)/(n-1)==r(t), "tilted quadratic factor")
    check((3**2,-2*3*5,5**2)==(9,-5*6,5*5), "tilt inequality")
    K = (a/(s*r(ell)))**q * Q(9,5)
    for j in (k,ell):
        K *= Z(z*j)**(q-1)/Z(j)**q
    geom = 1/(1-Q(4,5)**50)
    moment = prod(range(1,q,2))*(gamma/15)**(q//2)
    check(K*geom**q*moment < Q(93,100)*h_upper**q, "curvature estimate")
    print("PASS  E V < 93/100 and pointwise curvature control constants")
    return K


CENTERS = [51,101,152,203,254,304,355,406,457,507,558,609,660,711,762,813,864,915,966,1017,1068,1119,1170,1222,1273,1324,1376,1427,1479,1531,1582,1634,1686,1738,1790,1842,1894,1946,1998,2051,2103,2156,2208,2261,2314,2367,2420,2473,2526,2580,2633,2687,2741,2795,2849,2903,2957,3012,3067,3121,3176,3232,3287,3343,3398,3454,3510,3567,3623,3680,3737,3794,3852,3910,3968,4026,4084,4143,4202,4262,4321,4382,4442,4503,4564,4625,4687,4750,4812,4875,4939,5003,5068,5133,5199,5265,5332,5400,5468,5537,5607,5677,5748,5821,5894,5968,6044,6120,6198,6277,6358,6440,6524,6611,6699,6790,6884,6982,7083,7190,7302,7422,7553,7701,7881]
VARIANCES = (1,6,15,20,30,60,90,120,180,360,720)


def positive_nodes(b):
    return [isqrt(b*c*c) + e*(1+isqrt(b)) for c in CENTERS for e in (-1,1)]

def verify_rule(b):
    # Interpolation in t = 256^2 * Z^2, Z ~ N(0,b).
    nodes = [0]+[j*j for j in positive_nodes(b)]
    check(nodes == sorted(set(nodes)) and len(nodes) == 251, "nodes")
    values = [1]
    for i in range(1,len(nodes)):
        values.append((2*i-1)*b*256**2*values[-1])
    P = [1]
    for v in nodes:
        P = [j-v*i for j,i in zip([0]+P,P+[0])]
    for i,v in enumerate(nodes):
        # Synthetic division by t-v, accumulating expected value of quotient.
        g = 1
        num = values[-1]
        for j in range(len(nodes)-1,0,-1):
            g = P[j]+v*g
            num += g*values[j-1]
        check(P[0]+v*g == 0, "remainder")
        check(num*(-1)**(250-i) > 0, "weight sign")


def parts(t,m):
    if not t:
        yield ()
    for j in range(1,min(t,m)+1):
        for v in parts(t-j,j):
            yield (j,)+v


def main():
    check((D,N,T,S,B)==(713068356,113564,710513166,6279,Q(234871,5)),
          "dimensions")
    matrix()
    curvature(harmonic())
    vs = {factorial(6)//prod(factorial(j) for j in x) for x in parts(6,6)}
    check(vs==set(VARIANCES), "all multiplicities")
    for b in VARIANCES:
        verify_rule(b)
    print("PASS  11 symmetric 501-node quadrature rules, degree 500, all weights positive")
    check(1-Q(1,56)-Q(1,500) > Q(1,2), "affine bound")
    check(1+Q(1,500)*2 < 2, "rounding slack")
    C = Q(25,2)*B*m_upper*h_upper*Q(2049,2048)
    check(C < T, "strict separation")
    print("PASS  separation score lower bound T-C =", T-C, "> 0")
    for b in VARIANCES:
        check(max(positive_nodes(b))**2 <= 256**2 * 31**2 * b, "input size")
    check(31**2*D < 830000**2, "projection norm")
    check(q*830000**2 < 10**6*C and Q(21,20)**q > 10**6, "V bound")
    check(h_upper*(Q(21,20)+Q(1,4096)) < 7, "radial scale")
    den = 256*prod(2*j*(n+10-2*j) for j in (1,2,3))
    radial_step = 5*h_upper/4096
    scale = lcm(den,radial_step.denominator)
    check(radial_step == Q(1317,163840) and scale == 79034941440, "denominator")
    check(max(VARIANCES) < 27**2 and scale*(27*830000+5*7*6) < 2**61,
          "coefficient size")
    print("PASS  integer multiplier",scale,"and coefficient magnitudes < 2^61")
    print("PASS  all finite checks. Coefficients are specified recursively.")


if __name__=="__main__":
    main()

