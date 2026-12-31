"""Exact SOS separation for a 4 x 5 x 7 real tensor sextic.

All operations use Python's unbounded integers and rational arithmetic.
No optimization solver or input matrix file is needed.
"""
from itertools import product, permutations
from fractions import Fraction as F
from math import prod, lcm
from functools import lru_cache

DIMS = (4, 5, 7)
TARGET = (1000000000000, 414342787243, 174090568809, 459336043815, 420318532247, 117928273932, 201097500033, 174068169160, 57879628218, 286221858035, 191550762520, 116291277966, 176717556489, 48332888678, 65220878243, 157368349304)
SHIFT = F(1, 100000)
COEFFICIENTS = (153169410, -83669324, 37595101, -355993044, -213084057, 295464475, 288811682, -242427599, 24275836, 225169133, 707870378, -1000000000, 58905605, -56446512, 485784023, -300040579)

def require(flag, message):
    if not flag:
        raise ArithmeticError(message)


def matchings(slots):
    if not slots:
        yield ()
        return
    for i in range(1, len(slots)):
        for rest in matchings(slots[1:i] + slots[i+1:]):
            yield ((slots[0], slots[i]),) + rest


def relabel(m, s):
    return tuple(sorted(tuple(sorted((s[i], s[j]))) for i, j in m))


def loops(m, n):
    v = list(range(6))
    for i, j in m+n:
        a, b = v[i], v[j]
        v = [a if u == b else u for u in v]
    return len(set(v))


M = list(matchings(tuple(range(6))))
P = list(permutations(range(3)))
S = [[M.index(relabel(m, s)) for m in M] for s in permutations(range(6))]
LOOPS = [[loops(m, n) for n in M] for m in M]


def orbits():
    indices, reps = {}, []
    for q in product(range(15), repeat=3):
        if q not in indices:
            for s in S:
                indices[tuple(s[j] for j in q)] = len(reps)
            reps.append(q)
    require(len(reps) == 16 and len(indices) == 15**3, "orbit enumeration")
    return reps, indices


def solve(A, b):
    n = len(A)
    T = [list(map(F, row)) + [rhs] for row, rhs in zip(A, b)]
    for j in range(n):
        pivot = T[j][j]
        require(pivot != 0, "invertible moment transform")
        T[j] = [v / pivot for v in T[j]]
        for i in range(n):
            if i != j:
                T[i] = [u-T[i][j]*v for u, v in zip(T[i], T[j])]
    return [row[n] for row in T]


def functional():
    reps, idx = orbits()
    A = [[0]*len(reps) for _ in reps]
    for j, q in enumerate(reps):
        for u, i in idx.items():
            A[j][i] += prod(d**LOOPS[p][v] for d, p, v in zip(DIMS, q, u))
    y = [(F(t, TARGET[0]) + SHIFT*F(a[0], A[0][0]))/(1+SHIFT)
         for t, a in zip(TARGET, A)]
    m = solve(A, y)
    den = lcm(*(u.denominator for u in m))
    weights = [int(u*den) for u in m]
    for i, row in enumerate(A):
        require(sum(a*b for a, b in zip(row, weights)) == den*y[i], "moment transform")
    return y, {q: weights[j] for q, j in idx.items()}


@lru_cache(None)
def action(d, trace, a, b):
    """Return nonzero local entries on two elements of the chosen basis."""
    def g(i, j):
        return d if i == j else 1
    out = []
    for h, m in enumerate(M):
        cross = [(i, j-3) for i, j in m if i < 3 <= j]
        if len(cross) == 3:
            if trace:
                value = g(a, next(i for i, j in cross if j == b))
            else:
                # Diagram takes old tensor slot j to new slot i.
                value = int(all(P[a][i] == P[b][j] for i, j in cross))
        elif trace:
            (i, j), = cross
            value = g(a, i)*g(j, b)
        else:
            value = 0
        if value:
            out.append((h, value))
    return out


def representatives(types):
    """One representative for simultaneous permutations of the three slots."""
    orbit = set()
    reps = []
    for q in product(*(range(3 if t else 6) for t in types)):
        if q in orbit:
            continue
        reps.append(q)
        for p in P:
            orbit.add(tuple(p[i] if t else P.index(tuple(P[i][p.index(j)] for j in range(3)))
                            for i, t in zip(q, types)))
    return reps


def positive(A):
    """Positive definiteness by exact symmetric fraction-free elimination."""
    previous = 1
    for k in range(len(A)):
        pivot = A[k][k]
        require(pivot > 0, "nonpositive pivot")
        for i in range(k+1, len(A)):
            for j in range(i, len(A)):
                u = A[i][j]*pivot-A[k][i]*A[k][j]
                q, r = divmod(u, previous)
                require(r == 0, "nonexact pivot division")
                A[i][j] = q
        previous = pivot


def check(c):
    y, m = functional()
    require(len(c) == len(y), "wrong number of coefficients")
    for types in product((0, 1), repeat=3):
        reps = representatives(types)
        T = [[0]*len(reps) for _ in reps]
        for i, p in enumerate(reps):
            for j in range(i, len(reps)):
                q = reps[j]
                rules = [action(*args) for args in zip(DIMS, types, p, q)]
                T[i][j] = sum(a*b*c1*m[u,v,w] for (u,a), (v,b), (w,c1) in product(*rules))
        positive(T)
        print("".join("T" if t else "H" for t in types), len(reps), "positive pivots")
    result = sum(a*b for a, b in zip(c, y))
    print("L(F) =", result)
    require(result < 0, "nonnegative functional value")
    print("PASS  The sextic is not a sum of squares.")
    return result


if __name__ == "__main__":
    check(COEFFICIENTS)
