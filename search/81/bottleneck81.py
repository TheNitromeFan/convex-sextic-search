"""An exact upper bound on the possible uniform Hessian margin.

In the notation of evaluate81.py, h_F(X,Y) = D²F(X)[Y,Y]/6.
This evaluates one pair, so it cannot certify global convexity.
"""
from fractions import Fraction
from itertools import permutations

import numpy as np

from evaluate81 import curvature


def tensor(a,b,c):
    t = np.zeros((3,)*4,dtype=object)
    t[0,0,0,0] = a
    for j in (1,2):
        for p in set(permutations((0,j,j))):
            t[p+(0,)] = b
            t[p+(1,)] = (3-2*j)*c
    return t.ravel()


def test():
    x = tensor(833339,-190441,121065)
    y = tensor(-456570,-296934,209175)
    h = curvature(x,y,exact=True)
    # The normalized Hessian of R = (x.x)^3.
    radial = (x@x)*((x@x)*(y@y)+4*(x@y)**2)
    ratio = h/radial
    expected = Fraction(1936832164179467601804560125788334316498543,
                        233126464913233670222602905037716996000000000000)
    if ratio != expected:
        raise ArithmeticError("Unexpected Hessian ratio")
    print("h_F / h_R =",ratio,"~",float(ratio))
    print("F - delta*R is nonconvex for every delta strictly above this ratio.")
    print("This gives no lower bound on the global minimum.")


if __name__=="__main__":
    test()

