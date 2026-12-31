"""Global bounds on D²F/30 for the 81-variable candidate. Integer arithmetic."""
from non81 import (M,orbits,action,positive,require,relabel,COEFFICIENTS,DENOMINATOR)
from itertools import product,combinations_with_replacement,permutations
from pathlib import Path
from fractions import Fraction as F
from math import lcm
from collections import Counter
import json

def table(fine):
    ps=[p for p in permutations(range(6)) if {p[2],p[5]}=={2,5} and
        (not fine or p[0]//3==p[1]//3==p[2]//3)]
    acts=[[M.index(relabel(m,p)) for m in M] for p in ps]
    d={};n=0
    for w in combinations_with_replacement(range(15),4):
        if w in d:continue
        for a in acts:
            for v in permutations(tuple(a[i] for i in w)):
                require(v not in d or d[v]==n,"orbit collision")
                d[v]=n
        n+=1
    require(len(d)==15**4 and n==(494 if fine else 110),"orbit count")
    return d

def rationalize(x,d,q):
    _,full=orbits()
    cnt=Counter(full.values())
    require(len(x)==494 and all(type(i)==int for i in x),"coefficient length")
    totals=Counter();card=Counter();ref={}
    for w,j in d.items():
        u=q[w]
        card[u]+=1;totals[u]+=x[j]
        if u in ref:require(ref[u]==full[w],"incompatible orbits")
        ref[u]=full[w]
    adj={u:F(COEFFICIENTS[r],DENOMINATOR*cnt[r])-F(totals[u],10**14*card[u]) for u,r in ref.items()}
    den=lcm(10**14,*(a.denominator for a in adj.values()))
    add={u:int(den*a) for u,a in adj.items()}
    z={w:x[j]*(den//10**14)+add[q[w]] for w,j in d.items()}
    sums=Counter()
    for w,v in z.items():sums[q[w]]+=v
    for u,r in ref.items():
        require(sums[u]*DENOMINATOR*cnt[r]==COEFFICIENTS[r]*card[u]*den,"target discrepancy")
    return z,den

def rows(t):
    odd=t.count('A')%2
    result=[]
    for w in product(range(3),repeat=4):
        v=tuple(1-i if i<2 else i for i in w)
        if w<v or (w==v and not odd):result.append(w)
    return result

def bound(z,den,lo,hi):
    ids=[]
    for p in ((0,1,2),(1,0,2)):
        ids.append(M.index(tuple((i,3+p[i]) for i in range(3))))
    for types in combinations_with_replacement("PAT",4):
        R=rows(types);n=len(R)
        L=[[0]*n for i in range(n)];U=[[0]*n for i in range(n)]
        for i,a in enumerate(R):
            for j in range(i,n):
                r=[action(*args) for args in zip(types,a,R[j])]
                h=0
                for p,c in r[0]:
                    for t,e in r[1]:
                        for v,b in r[2]:
                            h+=c*e*b*sum(f*z[p,t,v,w] for w,f in r[3])
                g=0
                for p in ids:
                    u=1
                    for row in r:u*=dict(row).get(p,0)
                    g+=u
                L[i][j]=2*lo.denominator*h-lo.numerator*den*g
                U[i][j]=hi.numerator*den*g-2*hi.denominator*h
        positive(L);positive(U)
    print("PASS 15 lower and 15 upper blocks. Bounds on D^2F/30 on the unit spheres",lo,hi,flush=True)

if __name__=="__main__":
    X=json.loads(Path(__file__).with_name("coeffs.json").read_text())
    d=table(True);q=table(False)
    require(len(X)==2,"data")
    for x,a,b in zip(X,(-901,-2401),(55001,17001)):
        z,g=rationalize(x,d,q)
        bound(z,g,F(a,100000),F(b,100000))
    require(2*(F(19402,100000)*F(6,10**6))**2<(F(8308,5*10**9))**2,"radius")
    print("PASS radius 6/10^6 using the restricted margin separately verified by large81.py.")

