"""Exact orthogonal correction for seven moment equations."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
import numpy as np
from exact import orbits, COLS
from data import C
from blocks import check

def solve(A,b):
    B = [list(map(Q,r))+[Q(x)] for r,x in zip(A,b)]
    for i in range(len(B)):
        check(B[i][i]>0, "dependent equations")
        B[i] = [x/B[i][i] for x in B[i]]
        for j in range(len(B)):
            if j!=i:
                B[j] = [x-B[j][i]*y for x,y in zip(B[j],B[i])]
    return [r[-1] for r in B]

def correct(ids,counts,z,shift):
    n = len(ids)
    t = ids[:,None] >> (9*np.arange(6)) & 511
    a = t[:,:,None] >> np.array([0,1,2,3,4,5,6,7,9,8]) & 1
    check(np.all(a.sum(2)==5) and len(np.unique(ids))==n)
    _,O,_ = orbits()
    check(max(map(abs,C))<10**10)
    coef = np.zeros((10,)*6,np.int64)
    for w,i in O.items():
        coef[w] = C[i]
    # The first factor of a normalized column is zero.
    B = np.full(64,-1,np.int64)
    for i,v in enumerate(COLS):
        j = sum(x<<k for k,x in enumerate(v))
        B[j] = B[63-j] = i
    D = np.full(16,-1,np.int64)
    for i,j in enumerate((3,5,6)):
        D[j] = D[15-j] = i
    quartics = [s for s in combinations_with_replacement(range(7),3) if sum(s)==6]
    q = np.full(343,-1,np.int64)
    for i,s in enumerate(quartics):
        q[s[0]+s[1]*7+s[2]*49] = i
    H = np.zeros((n,7),np.int64)
    for u in combinations(range(8),4):
        c = sum((t>>i)&1 for i in u)
        r = np.where((c==2).all(1))[0]
        if not len(r):
            continue
        v = tuple(i for i in range(10) if i not in u)
        x = a[r]
        g = D[x[:,:,u]@(1<<np.arange(4))]
        h = q[np.sort((g[:,:,None]==np.arange(3)).sum(1),axis=1)@np.array([1,7,49])]
        b = B[x[:,:,v]@(1<<np.arange(6))]
        check(g.min()>=0 and h.min()>=0 and b.min()>=0)
        H[r,h] += coef[tuple(np.sort(b,axis=1).T)]
    # Unbounded Python integers start here.
    A = (H.astype(object)*counts.astype(object)[:,None]).T.copy()
    G = (A@A.T).tolist()
    d = (A@z.astype(object)).tolist()
    u = solve(G,d)
    check(all(sum(y*b for y,b in zip(row,u))==x for row,x in zip(G,d)))
    r = sum(x*y for x,y in zip(u,d))
    check(0<=r<20**2 and 42699*20<shift)
    print("Exact squared correction norm is below",r.numerator//r.denominator+1)
    print("PASS. No nonzero quartic in x makes the directional Hessian SOS.")

if __name__=="__main__":
    raise SystemExit("Run verify.py")
