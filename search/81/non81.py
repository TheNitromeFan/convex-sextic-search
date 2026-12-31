"""Exact non-SOS certificate for a 3 x 3 x 3 x 3 real tensor sextic.

The 21 entries of COEFFICIENTS and TARGET use the order in orbits()[0].
The polynomial divides its integer coefficient array by DENOMINATOR.
Python 3.9+ standard library. No assertion statements or floating-point inputs.
"""
from itertools import product, permutations, combinations_with_replacement
from fractions import Fraction as F
from math import prod, lcm
from functools import lru_cache

DENOMINATOR = 10**12
COEFFICIENTS = (122678562319, -620833085841, 851414664, 159317601921, 168656873235,
                308955180599, 1000000000000, 1000000000000, -365865812888, 253317998319,
                -1000000000000, -90807525220, -907625315670, -663191936976, -390492374627,
                -876772676943, 8397501645, 315525229383, 1000000000000, 1000000000000,
                -390996143882)
TARGET = (1000000000000, 414282878971, 180467999800, 322036673049, 138699688614,
          177217196577, 145879600062, 74260749038, 161368518619, 75960320260,
          64233081766, 102457932791, 66744600308, 111297654388, 67124139914,
          45295714286, 86734351087, 101654153693, 50629857671, 29477050116, 37064935876)
SHIFT = F(1, 10**6)


def require(flag, message):
    if not flag:
        raise ArithmeticError(message)


def matchings(slots):
    if not slots:
        yield ()
        return
    for i in range(1, len(slots)):
        for rest in matchings(slots[1:i] + slots[i+1:]):
            yield ((slots[0],slots[i]),) + rest


def relabel(m, p):
    return tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in m))


M = list(matchings(tuple(range(6))))
P = list(permutations(range(3)))
S = [[M.index(relabel(m,s)) for m in M] for s in permutations(range(6))]
LOOPS = [[3 if i==j else 2 if set(i)&set(j) else 1 for j in M] for i in M]


@lru_cache(None)
def orbits():
    indices, reps = {}, []
    for q in combinations_with_replacement(range(15),4):
        if q in indices:
            continue
        orbit = {tuple(sorted(s[j] for j in q)) for s in S}
        for h in orbit:
            for u in set(permutations(h)):
                require(u not in indices, "overlapping orbits")
                indices[u] = len(reps)
        reps.append(q)
    require(len(reps)==21 and len(indices)==15**4, "orbit enumeration")
    return reps, indices


def solve(A, b):
    n = len(A)
    T = [list(map(F,row))+[rhs] for row,rhs in zip(A,b)]
    for j in range(n):
        pivot = T[j][j]
        require(pivot != 0, "singular moment transform")
        T[j] = [v/pivot for v in T[j]]
        for i in range(n):
            if i != j:
                T[i] = [u-T[i][j]*v for u,v in zip(T[i],T[j])]
    return [row[n] for row in T]


def functional(target, shift):
    reps, idx = orbits()
    require(len(reps)==len(target) and target[0]>0, "moment count or normalization")
    A = [[0]*len(reps) for _ in reps]
    for j,(a,b,c,d) in enumerate(reps):
        U,V,W,X = LOOPS[a],LOOPS[b],LOOPS[c],LOOPS[d]
        row = A[j]
        for (i,k,l,h),p in idx.items():
            row[p] += 3**(U[i]+V[k]+W[l]+X[h])
    y = [(F(t,target[0]) + shift*F(row[0],A[0][0]))/(1+shift)
         for t,row in zip(target,A)]
    m = solve(A,y)
    den = lcm(*(x.denominator for x in m))
    weights = [int(x*den) for x in m]
    for row,rhs in zip(A,y):
        require(sum(a*w for a,w in zip(row,weights)) == den*rhs, "moment transform")
    return y,{q:weights[j] for q,j in idx.items()}


def parity(p):
    return (-1)**sum(p[i]>p[j] for j in range(3) for i in range(j))


@lru_cache(None)
def action(kind, a, b):
    def g(i,j):
        return 3 if i==j else 1
    out = []
    for h,m in enumerate(M):
        cross = [(i,j-3) for i,j in m if i<3<=j]
        if len(cross)==3:
            permutation = tuple(next(i for i,j in cross if j==k) for k in range(3))
            if kind=="T":
                v = g(a,permutation[b])
            else:
                v = int(a==permutation[b]) * (parity(permutation) if kind=="A" else 1)
        elif kind=="T":
            (i,j), = cross
            v = g(a,i)*g(j,b)
        else:
            v = 0
        if v:
            out.append((h,v))
    return out


def representatives(types):
    orbit = set()
    reps = []
    for u in product(range(3), repeat=4):
        if u in orbit:
            continue
        orbit.update(tuple(p[i] for i in u) for p in P)
        if types.count("A")%2 and len(set(u))==1:
            continue
        reps.append(u)
    return reps


def positive(A):
    # Exact symmetric Bareiss elimination. Only upper triangle is needed.
    previous = 1
    for k in range(len(A)):
        pivot = A[k][k]
        require(pivot>0, "nonpositive pivot")
        for i in range(k+1,len(A)):
            for j in range(i,len(A)):
                num = A[i][j]*pivot-A[k][i]*A[k][j]
                q,r = divmod(num,previous)
                require(r==0, "nonintegral Bareiss quotient")
                A[i][j] = q
        previous = pivot


def check(c=COEFFICIENTS, denominator=DENOMINATOR, target=TARGET, shift=SHIFT):
    y, m = functional(target,shift)
    require(len(c)==len(y) and denominator>0, "coefficient count or denominator")
    result = sum(F(a,denominator)*b for a,b in zip(c,y))
    print("L(F) =", result)
    require(result < 0, "nonnegative functional value")
    for types in combinations_with_replacement("PAT",4):
        reps = representatives(types)
        T = [[0]*len(reps) for _ in reps]
        for i,p in enumerate(reps):
            for j in range(i,len(reps)):
                q = reps[j]
                rules = [action(*args) for args in zip(types,p,q)]
                T[i][j] = sum(a*b*c1*d*m[u,v,w,z]
                              for (u,a),(v,b),(w,c1),(z,d) in product(*rules))
        positive(T)
        print("".join(types),len(reps),"positive pivots")
    print("PASS  The sextic is not a sum of squares.")
    return result


if __name__ == "__main__":
    check()

