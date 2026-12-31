"""Literal reference implementation for construction.pdf (standard Python).

The full recurrence is finite, but beyond feasible computation. This file
is provided to specify the coefficients unambiguously. Running it performs
only small exact tests. See verify.py for the actual certificate checks.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import factorial, prod
from verify import (n, q, k, ell, s, z, a, Z, r, B, m_upper as m0,
                    h_upper as h0, positive_nodes, check)


# A word w=(i1,...,i6) represents the monomial x_i1 ... x_i6.
# Its multiplicities are the exponent tuple alpha.
def words(dim, length, start=0):
    """Increasing exponent tuples, represented by weakly increasing words."""
    if length == 0:
        yield ()
    else:
        for i in range(dim-1, start-1, -1):
            for t in words(dim, length-1, i):
                yield (i,) + t


def mult(w):
    return factorial(len(w)) // prod(factorial(j) for j in Counter(w).values())


def radial(f, dim):
    out = Counter()
    for w,c in f.items():
        for i in range(dim):
            out[tuple(sorted(w+(i,i)))] += c
    return out


def laplace(f):
    out = Counter()
    for w,c in f.items():
        for i,m in Counter(w).items():
            if m >= 2:
                j = w.index(i)
                out[w[:j]+w[j+2:]] += c*m*(m-1)
    return out


def projection(word, dim):
    """Coefficients of Pi applied to the monomial with this word."""
    f = Counter({word:Q(1)})
    out = Counter(f)
    c = Q(1)
    for j in range(1,4):
        f = laplace(f)
        c /= -2*j*(dim+10-2*j)
        g = f
        for _ in range(j):
            g = radial(g,dim)
        out.update({w:c*h for w,h in g.items()})
    return {w:h for w,h in out.items() if h}


def entry(word, dim):
    # <G,x^alpha> = <Z,Pi x^alpha>, where x^alpha denotes a monomial.
    for beta,h in projection(tuple(sorted(word)), dim).items():
        yield beta, h/mult(beta)


def gaussian(m,b):
    return 0 if m%2 else b**(m//2)*prod(range(1,m,2))


def sphere(w,dim):
    return Q(prod(gaussian(j,1) for j in Counter(w).values()),
             prod(dim+i for i in range(0,len(w),2)))


def powers(c,d):
    """Ascending coefficients of a univariate power."""
    a = [Q(1)]
    for _ in range(d):
        v = [Q(0)]*(len(a)+len(c)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(c):
                v[i+j] += x*y
        a = v
    return a


def geom_power(cut, exponent):
    # P(1+4t)^exponent as a polynomial in t.
    p = [Q(0)]*cut
    for i in range(cut):
        for j,x in enumerate(powers([Q(4,5),Q(-4,5)],i)):
            p[j] += x/(5*(1-Q(4,5)**cut))
    return powers(p,exponent)


def integrated(wu,wv,dim,coeff):
    # Integrate u^wu v^wv times sum_i coeff[i] (u.v)^(2i).
    total = Q(0)
    for i,c in enumerate(coeff):
        for v in combinations_with_replacement(range(dim),2*i):
            total += c*mult(v)*sphere(wu+v,dim)*sphere(wv+v,dim)
    return total


def contracted_terms(dim, order, cut):
    """Stream products of entries and weights for the sphere integral."""
    coeff = geom_power(cut, order)
    for ij in product(range(dim), repeat=6*order):
        wu = tuple(i for j,i in enumerate(ij) if j%6<4)
        wv = tuple(i for j,i in enumerate(ij) if j%6>=4)
        c = integrated(wu,wv,dim,coeff)
        if c:
            yield c, [ij[j:j+6] for j in range(0,len(ij),6)]


def trace_terms(dim, power):
    # Full ordered triples, no normalization factors.
    for path in product(range(dim),repeat=3*power):
        loop = path+path[:3]
        yield Q(1), [loop[i:i+6] for i in range(0,len(path),3)]

def average(terms, fixed, alpha, dim):
    """Polynomial in coordinate alpha. All future coordinates are integrated."""
    out = Counter()
    for scale,ww in terms:
        for monomial in product(*(entry(w,dim) for w in ww)):
            c = scale*prod(v for _,v in monomial)
            j = 0
            for beta,m in Counter(b for b,_ in monomial).items():
                if beta == alpha:
                    j = m
                elif beta in fixed:
                    c *= fixed[beta]**m
                else:
                    c *= gaussian(m,mult(beta))
            out[j] += c
    return out


def value(poly,x):
    return sum((c*x**j for j,c in poly.items()),Q(0))


def choose(poly,b):
    g = positive_nodes(b)
    nodes = [-v for v in reversed(g)]+[0]+g
    return max((Q(i,256) for i in nodes), key=lambda v:value(poly,v))


def constants():
    K = Q(9,5)*(a/(s*r(ell)))**q
    for j in (k,ell):
        K *= Z(z*j)**(q-1)/Z(j)**q
    C = Q(25,2)*B*m0*h0*Q(2049,2048)
    return K,C


def costs(fixed,alpha,K):
    U = average(trace_terms(n,56),fixed,alpha,n)
    V = average(contracted_terms(n,q,50),fixed,alpha,n)
    return ({j:c/(2*m0**56) for j,c in U.items()},
            {j:c*K/h0**q for j,c in V.items()})


def fix_coefficients():
    K,C = constants()
    fixed = {}
    for alpha in words(n,6):
        U,V = costs(fixed,alpha,K)
        # Frobenius norm squared = Tr X^2.
        score = average(trace_terms(n,2),fixed,alpha,n)
        score[0] -= C*(1-Q(1,56)-Q(1,q))
        for j,c in U.items():
            score[j] -= C*c/56
        for j,c in V.items():
            score[j] -= C*c/q
        fixed[alpha] = choose(score,mult(alpha))
    return fixed


def ceiling_root(v,power):
    lo,hi = 0,1
    while hi**power < v:
        hi *= 2
    while hi-lo>1:
        mid = (lo+hi)//2
        if mid**power < v:
            lo = mid
        else:
            hi = mid
    return hi


def psd(A):
    # Rational Schur complements. Zero pivot requires an all-zero row.
    for i in range(len(A)):
        if A[i][i] < 0:
            return False
        if not A[i][i]:
            if any(A[i][i+1:]):
                return False
            continue
        for j in range(i+1,len(A)):
            z0 = Q(A[j][i], A[i][i])
            for k0 in range(i+1,len(A)):
                A[j][k0] -= z0*A[i][k0]
    return True

def construct():
    """Formal specification only. Do not expect this call to finish in practice."""
    fixed = fix_coefficients()
    U,V = costs(fixed,None,constants()[0])
    A = 1+(U[0]-1)/56+(V[0]-1)/q
    w = Q(ceiling_root(4096**q*V[0],q),4096)
    H,M = h0*w, m0*2049*A/(2048*w)
    def g(w):
        return sum((c*fixed[b] for b,c in entry(w,n)),Q(0))
    # Compress ordered triples by equal multiplicities. Divide rows and
    # columns of the orthonormal-basis test by sqrt(mult) for rationality.
    triples = list(words(n,3))
    test = [[(M/mult(i) if i==j else 0)-g(i+j) for j in triples] for i in triples]
    eps = 1 if psd(test) else -1
    F = {u:eps*mult(u)*g(u) for u in fixed}
    R = {():1}
    for _ in range(3):
        R = radial(R,n)
    for u,c in R.items():
        F[u] += 5*H*c
    return F


def small_tests():
    for d in (2,3):
        ww = list(words(d,6))
        alphas = [tuple(w.count(i) for i in range(d)) for w in ww]
        check(alphas==sorted(alphas), "order")
        for w in ww:
            check(not any(laplace(projection(w,d)).values()),"harmonic")
        check(sum(mult(w) for w in ww)==d**6, "multiplicities")
        h = average(trace_terms(d,2),{},ww[0],d)
        check(sum(c*gaussian(j,1) for j,c in h.items()) == (2 if d==2 else 13),
              "mean squared Frobenius norm")
        check(value(h,choose(h,1)) >= h[0]+h[2], "conditional choice")
    check(ceiling_root(Q(17,2),3)==3, "root")
    check(psd([[1,2],[2,4]]) and not psd([[0,1],[1,0]]), "PSD")
    check(choose({0:Q(1)},1)==Q(-max(positive_nodes(1)),256), "tie")
    # In two variables, the normalized real and imaginary parts of
    # (x+i*y)^6 have squared normalization 32. Thus the unweighted
    # polarized variance equals 1/32 for all unit directions.
    v = average(contracted_terms(2,2,1),{},None,2)
    check(v[0]==Q(1,32), "polarized variance")
    check(geom_power(2,1)==[Q(1),Q(-4,9)], "polynomial weight")
    check(integrated((),(),2,[0,1])==Q(1,2), "angular mean")
    print("PASS  small exact reference tests only. Full form not expanded.")


if __name__=="__main__":
    small_tests()

