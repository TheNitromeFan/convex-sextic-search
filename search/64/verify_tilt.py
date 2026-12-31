"""An angle-dependent upper bound for B. All acceptance tests are exact."""
from exact import C, COLS, orbits, label, check
from itertools import permutations, product, combinations_with_replacement
from math import factorial, prod
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import json,gzip

def positive(matrix,D):
    if not matrix:return
    import numpy as np
    n=len(matrix)
    # Floating point proposes the integer matrix W.
    A=np.array(matrix,float)/float(D)
    L=np.linalg.cholesky(A-1.e-8*np.eye(n))
    W=[[round(float(x)*2**46) for x in row]for row in L]
    for i in range(n):
        slack=0
        for j in range(n):
            entry=matrix[i][j]*2**92-D*sum(W[i][k]*W[j][k] for k in range(min(i,j)+1))
            slack+=entry if i==j else -abs(entry)
        check(slack>0)

def classes():
    maps=[[label([v[i] for i in p+t]) for v in COLS] for p in permutations(range(4))
          for t in ((4,5),(5,4))]
    table={};representatives=[];counts=[]
    for u in combinations_with_replacement(range(10),6):
        if u in table:continue
        idx=len(representatives)
        representatives.append(u)
        total=0
        for a in {tuple(sorted(b[j]for j in u)) for b in maps}:
            check(a not in table)
            table[a]=idx
            total+=64*720//prod(factorial(k) for k in Counter(a).values())
        counts.append(total)
    check(len(table)==5005 and len(counts)==177 and sum(counts)==20**6)
    return representatives,table,counts

def target(u,A,U,c):
    z=[sum(COLS[j][i]<<b for b,j in enumerate(u))for i in range(6)]
    r=t=0
    for j,h in permutations(range(4),2):
        if sum(z[i] for i in range(4) if i!=j and i!=h)!=63:continue
        r+=int(z[j]+z[h]==63 and z[4]+z[5]==63)
        t+=int(z[j]+z[4]==63 and z[h]+z[5]==63)
    return (A*r+(U-A)*t)/96 - Q(c,10**12)

def verify():
    with gzip.open(Path(__file__).with_name('tilt.json.gz'),'rt') as f:
        a,D,blocks=json.load(f)
    check(a==50000 and type(D)==int and D>0 and len(blocks)==7)
    A=Q(1,20)
    U=Q(889863609913,6400000000000)
    _,orbit,counts=orbits()
    check(U==Q(sum(n*c for n,c in zip(counts,C)),32768*10**12))
    words,index,N=classes()
    rem=[D*n*target(u,A,U,C[orbit[u]]) for u,n in zip(words,N)]
    def col(i,j):
        return label((int(i==0),int(i==1),int(j!=0),int(j!=1),int(i==2),int(j!=2)))
    cols=[[col(i,j)for j in range(3)]for i in range(3)]
    for k,G in enumerate(blocks):
        R=[r for r in product(range(3),repeat=k) if r<=tuple(1-i if i<2 else 2 for i in r)]
        check(len(R)==len(G)==(3**k+1)//2)
        check(all(len(row)==len(G) and all(type(x)==int for x in row) and sum(row)==0 for row in G))
        check(all(tuple(row)==v for row,v in zip(G,zip(*G))))
        positive([row[:-1] for row in G[:-1]],D)
        for i,p in enumerate(R):
            for j,q in enumerate(R):
                w=tuple(sorted([cols[u][v] for u,v in zip(p,q)]+[col(-1,-1)]*(6-k)))
                rem[index[w]]-=G[i][j]
        print('Block',k,'order',len(G),flush=True)
    check(all(x==0 for x in rem))
    h=Q(9,10**6)
    check(2*(U+A)*Q(23,10**6)<h)
    check(2*(U+A)*Q(261,10**6)<Q(99,10**6))
    check(32*Q(7,10**7)<Q(23,10**6))
    print("PASS upper bound, 177 exact coefficients and distance estimates.")
if __name__=='__main__':verify()
