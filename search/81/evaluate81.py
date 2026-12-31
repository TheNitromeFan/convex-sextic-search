"""Evaluate the 81-variable sextic and D^2 F(X)[Y,Y]/6 from non81.py.

Requires NumPy. Run this file for an independent sparse exact check.
Use sextic(x) and curvature(x,y) for float values, or exact=True for
integer or Fraction inputs. Arrays are shaped (3,3,3,3) or flat (81,).
The curvature check at a particular pair cannot certify global convexity.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, combinations, combinations_with_replacement, product
from math import factorial, prod

import numpy as np

from non81 import M, orbits, COEFFICIENTS, DENOMINATOR


@lru_cache(None)
def plans():
    # Contract two factors at a time over all shared labels.
    result = []
    for rep in orbits()[0]:
        terms = []
        for ids in sorted(set(permutations(rep))):
            labels = [['']*4 for _ in range(6)]
            for mode,h in enumerate(ids):
                for j,(a,b) in enumerate(M[h]):
                    labels[a][mode] = labels[b][mode] = chr(97+3*mode+j)
            path = []
            while len(labels)>1:
                def cost(pair):
                    a,b = (labels[i] for i in pair)
                    return len(set(a) | set(b)), -len(set(a) & set(b))
                i,j = min(combinations(range(len(labels)),2),key=cost)
                b,a = labels.pop(j),labels.pop(i)
                links = sorted(set(a) & set(b))
                path.append((i,j,([a.index(t) for t in links],[b.index(t) for t in links])))
                labels.append([t for t in a+b if t not in links])
            terms.append(path)
        result.append(terms)
    return result


def array(t,exact):
    if not exact:
        return np.asarray(t,dtype=float).reshape((3,)*4)
    # Use Python's arbitrary-precision integer and rational scalar arithmetic.
    x = np.asarray(t,dtype=object).reshape((3,)*4)
    x = np.array([Q(a) if isinstance(a,Q) else Q(int(a))
                  if isinstance(a,(int,np.integer)) else None for a in x.flat],dtype=object)
    if any(a is None for a in x):
        raise ValueError("Exact mode needs integers or fractions.")
    return np.array([int(a) if a.denominator==1 else a for a in x],dtype=object).reshape((3,)*4)


def invariants(x,exact=False):
    z = array(x,exact)
    def contraction(path):
        parts = [z]*6
        for i,j,axes in path:
            b,a = parts.pop(j),parts.pop(i)
            parts.append(np.asarray(np.tensordot(a,b,axes=axes)))
        return parts[0].item()
    def calc(terms):
        value = sum(contraction(path) for path in terms)
        return Q(value,len(terms)) if exact else float(value)/len(terms)
    return [calc(terms) for terms in plans()]


def sextic(x,exact=False):
    val = sum(c*t for c,t in zip(COEFFICIENTS,invariants(x,exact)))
    return val/DENOMINATOR


def polarized(x,y,exact=False):
    # If f(t)=P_i(x+t*y), extract [t^2]f/3, which is P_i''(0)/6.
    X,Y = array(x,exact),array(y,exact)
    scale = 1
    if not exact:
        u,v = np.linalg.norm(X),np.linalg.norm(Y)
        if u==0 or v==0:
            return [0.0]*len(COEFFICIENTS)
        X,Y,scale = X/u,Y/v,u**4*v**2
    samples = [invariants(z,exact) for z in (X,X+Y,X-Y,X+2*Y,X-2*Y,Y)]
    return [scale*(16*(b+c-2*a)-(d+e-2*a)+96*f)/72
            for a,b,c,d,e,f in zip(*samples)]


def curvature(x,y,exact=False):
    """Return D^2 F(x)[y,y]/6."""
    val = sum(c*t for c,t in zip(COEFFICIENTS,polarized(x,y,exact)))
    return val/DENOMINATOR


def direct_sparse(x,y=None):
    # Directly sum compatible slot-label assignments on sparse inputs.
    # Orbit averaging over all labeled matchings symmetrizes the six slots.
    reps,orb = orbits()
    sizes = Counter(orb.values())
    ans = [Q(0)]*len(reps)
    def rows(X,d):
        terms = [(idx,t) for idx,t in np.ndenumerate(array(X,True)) if t]
        for u in combinations_with_replacement(terms,d):
            words,values = zip(*u)
            mul = factorial(d)//prod(factorial(j) for j in Counter(words).values())
            yield words,mul*prod(values)
    for (a,u),(b,v) in product(rows(x,6 if y is None else 4),
                                [((),1)] if y is None else rows(y,2)):
        words = a+b
        match = [[j for j,m in enumerate(M)
                  if all(words[s][i]==words[t][i] for s,t in m)] for i in range(4)]
        counts = Counter(orb[q] for q in product(*match))
        for i,n in counts.items():
            ans[i] += Q(n,sizes[i])*u*v*(1 if y is None else 5)
    return ans


def test():
    x = np.zeros((3,)*4,dtype=int)
    y = np.zeros_like(x)
    x[0,0,0,0], x[1,1,1,1], x[1,1,2,2], x[0,0,2,2] = 1,2,-3,4
    y[0,1,2,2], y[1,0,2,2], y[0,1,0,0] = 5,-2,3
    for name,ref,computed,approx in [
            ("F",direct_sparse(x),invariants(x,True),invariants(x)),
            ("D^2 F/6",direct_sparse(x,y),polarized(x,y,True),polarized(x,y))]:
        if ref!=computed or not np.allclose(approx,np.array(ref,float),rtol=1e-11,atol=1e-9):
            raise ArithmeticError("Independent contraction check failed for "+name)
        val = sum(c*t for c,t in zip(COEFFICIENTS,computed))/DENOMINATOR
        print(name,"=",val)
    print("PASS  All 21 pure and polarized invariants match exact sparse summation.")
    print("This checks evaluation only. It does not prove global convexity.")


if __name__=="__main__":
    test()

