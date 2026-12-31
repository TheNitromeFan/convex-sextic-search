"""Exact maximum of the normalized 64-variable sextic, using data.py and exact.py."""
from exact import C,orbits,representatives,pattern,check
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json,gzip

def positive(A,D):
    if not A:return
    import numpy as np
    # Numerical proposal only. Check all matrix products using Python integers.
    scale=1<<36
    M=np.array(A,float)/D
    L=np.linalg.cholesky(M-0.001*np.eye(len(A)))
    W=[[round(float(v)*scale) for v in row] for row in L]
    for i,row in enumerate(A):
        d=0
        for j,t in enumerate(row):
            z=t*scale*scale-D*sum(W[i][k]*W[j][k] for k in range(min(i,j)+1))
            d+=z if i==j else -abs(z)
        check(d>0)

def verify():
    with gzip.open(Path(__file__).with_name('sharp.json.gz'),'rt') as h:
        D,mat=json.load(h)
    check(type(D)==int and D>0 and len(mat)==7)
    _,O,N=orbits()
    U=F(sum(a*b for a,b in zip(C,N)),32768*10**12)
    check(U==F(889863609913,6400000000000))
    residual=[F(-n*c,10**12) for n,c in zip(N,C)]
    for k,G in enumerate(mat):
        R=representatives(k)
        m=[1 if k==0 else 3 if len(set(v))==1 else 6 for v in R]
        check(sum(m)==3**k and len(R)==len(G))
        check(all(len(row)==len(G) and all(type(v)==int for v in row) and sum(row)==0 for row in G))
        check(all(tuple(row)==col for row,col in zip(G,zip(*G))))
        positive([row[:-1] for row in G[:-1]],D)
        for i,a in enumerate(R):
            for j,b in enumerate(R):
                s=tuple(sorted([pattern(u,v) for u,v in zip(a,b)]+[pattern(-1,-1)]*(6-k)))
                if i==j:residual[O[s]]+=U*64*comb(6,k)*m[i]/8
                residual[O[s]]-=F(G[i][j],D)
        print('block',k,'order',len(R))
    check(all(r==0 for r in residual))
    print('PASS scalar maximum',U)

if __name__=='__main__':verify()
