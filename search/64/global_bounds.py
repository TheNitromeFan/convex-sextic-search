"""Certified global Hessian bounds and a neighborhood of the symmetric family."""
from fractions import Fraction as F
from itertools import permutations,product,combinations_with_replacement
from collections import Counter,defaultdict
from math import comb
from pathlib import Path
import json,gzip
import numpy as np
from exact import COLS, C, label, pattern, orbits

def require(test):
    if not test:raise ArithmeticError('certificate rejected')

def positive(A):
    # Floating point proposes a factor. All acceptance checks are integer.
    n=len(A)
    require(0<n<=365 and np.array_equal(A,A.T))
    h=max(abs(int(x)) for x in A.flat)
    require(0<h<2**56)
    P=A*(2**58//h)
    delta=np.linalg.eigvalsh(P)[0]/2
    T=np.linalg.cholesky(P-delta*np.eye(n))
    require(np.max(np.abs(T))<2**31)
    L=np.rint(T).astype(np.int64)
    for row in L:require(sum(int(x)**2 for x in row)<2**60)
    E=P-L@L.T
    d=np.diag(E).copy()
    np.fill_diagonal(E,0)
    require(int(np.max(abs(E)))<2**52)
    require((d>np.sum(abs(E),axis=1)).all())

def classes():
    actions=[]
    for a,b,c,d in permutations([0,1,3,4]):
        for e,f in ((2,5),(5,2)):
            actions.append([label([v[j] for j in (a,b,e,c,d,f)]) for v in COLS])
    result={};n=0
    for q in combinations_with_replacement(range(10),6):
        if q in result:continue
        for act in actions:
            s=tuple(sorted(act[j] for j in q))
            require(s not in result or result[s]==n)
            result[s]=n
        n+=1
    require(n==177 and len(result)==5005)
    return result

def verify(path,lo,hi):
    with gzip.open(Path(__file__).with_name(path),'rt') as f:
        data=json.load(f)
    require(len(data)==7)
    ix=classes()
    _,base,_=orbits()
    pair=[[pattern(i,j) for j in range(3)] for i in range(3)]
    diff=Counter();weights=Counter()
    for k in range(7):
        R=[q for q in product(range(3),repeat=k)
           if q<=tuple(1-j if j!=2 else 2 for j in q)]
        m=[1 if all(j==2 for j in p) else 2 for p in R]
        n=len(R)
        A=np.empty((n,n),dtype=np.int64)
        require(len(data[k])==n*(n+1)//2)
        t=0
        for i,p in enumerate(R):
            for j in range(i+1):
                q=R[j]
                v=tuple(sorted([pair[u][w] for u,w in zip(p,q)]+[pattern(-1,-1)]*(6-k)))
                g=data[k][t];t+=1
                require(type(g)==int and abs(g)<10**13)
                A[i,j]=A[j,i]=g
                w=64*comb(6,k)*m[i]*m[j]*(1 if i==j else 2)
                diff[ix[v]]+=w*(C[base[v]]-g)
                weights[ix[v]]+=w
        def bound(value):
            return np.diag(np.array([int(2*value*10**12)//v for v in m],dtype=np.int64))
        positive(16*A+bound(-lo-F(1,10**6)))
        if hi is not None:
            positive(bound(hi-F(1,10**6))-16*A)
    require(len(weights)==177 and sum(weights.values())==20**6)
    err=max(F(abs(diff[i]),weights[i]) for i in weights)
    require(8*729*err/10**12 < F(1,10**6))
    print(path, "7 block types, 177 coefficient classes, maximum entry correction",err)
if __name__=='__main__':
    verify("lower.json.gz",-F(13,1000),None)
    verify("global.json.gz",-F(7,100),F(19,100))
    print("PASS global interval [-0.013,0.19] in normalization D^2 F/(30*10^12) on unit spheres.")
    radius=F(57,100000)
    margin=F(20998049,10**11)
    require(2*(F(26,100)*radius)**2<margin**2)
    print("PASS radius",radius,"using the margin separately verified by verify_slice.py.")

