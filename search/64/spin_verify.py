"""Check an upper bound on the transverse product quartic. Standard library only."""
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations,combinations_with_replacement,product
from math import comb
from collections import Counter
import gzip,json
from exact import C,COLS,check,label,orbits,pattern,pd

def classes():
    P=[]
    for p in permutations((0,1,3,4)):
        for a,b in ((2,5),(5,2)):
            t=p[:2]+(a,)+p[2:]+(b,)
            P.append([label([v[j] for j in t]) for v in COLS])
    idx={}
    for s in combinations_with_replacement(range(10),5):
        if s in idx:continue
        for p in P:idx[tuple(sorted(p[j] for j in s))]=s
    check(len(idx)==2002)
    return idx

def verify():
    _,O,_=orbits()
    idx=classes()
    err=Counter()
    with gzip.open(Path(__file__).with_name('spin_upper.json.gz'),'rt') as h:
        data=json.load(h)
    check(len(data)==6)
    counts=0
    for k,G in enumerate(data):
        R=[v for v in product(range(3),repeat=k) if v<=tuple(1-j if j<2 else j for j in v)]
        d=[1 if all(j==2 for j in v) else 2 for v in R]
        check(len(G)==len(R) and all(len(row)==len(R) and all(type(a)==int for a in row) for row in G))
        pd([[(330005*10**9//d[i] if i==j else 0)-8*v for j,v in enumerate(row)] for i,row in enumerate(G)])
        for i,a in enumerate(R):
            for j,b in enumerate(R):
                s=tuple(sorted([pattern(u,v) for u,v in zip(a,b)]+[pattern(-1,-1)]*(5-k)))
                h=sum((1 if w[2]!=w[5] else -1)*C[O[tuple(sorted(s+(c,)))]] for c,w in enumerate(COLS))
                n=32*comb(5,k)*d[i]*d[j]
                counts+=n
                err[idx[s]]+=n*(2500*h-G[i][j])
        print('block',k,'order',len(R),flush=True)
    check(counts==20**5)
    error=F(sum(abs(t) for t in err.values()),10**16)
    check(error<F(5,10**7))
    print('PASS upper 0.033001, residual',error)
    h=F(479,10**6)
    q=F(33001,10**6)
    z=F(19,400)
    check(q*(6*z*z+8*z**3+15*z**4)<h and z*z/(1+z*z)>F(225,10**5))
    z=F(75,10000)
    a=F(135,1000)
    low=F(4120,10**6)
    val=h*(1-z/a)-low*z*(1+a*a)**2/a-q*(6*z*(a-z)+4*z*(a*a-z*z)+5*z*(a**3-z**3))
    check(z<a/2 and z*z/(1+z*z)>F(56,10**6) and val>F(4,10**6)*(1+z*z)**2)
    print('PASS scalar inequalities')

if __name__=='__main__':verify()
