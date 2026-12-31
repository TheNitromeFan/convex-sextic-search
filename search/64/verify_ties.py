"""Integer verification of the 16-dimensional tied bits family. Requires NumPy and data.py."""
from itertools import product, permutations, combinations_with_replacement as multisets
from pathlib import Path
from math import prod, factorial, comb
from collections import Counter
from fractions import Fraction
import gzip,json
import numpy as np
from data import C

def check(p):
    if not p:raise ArithmeticError('invalid certificate')

def column(n):
    return [x for x in product(range(2),repeat=n) if x[0]==0 and 2*sum(x)==n]

def norm(x):
    return tuple(c^x[0] for c in x)

def relabel(A,P):
    ids={x:i for i,x in enumerate(A)}
    return np.array([[ids[norm([x[j] for j in p])] for x in A] for p in P],dtype=np.int64)

def count(w):
    return (1<<len(w))*factorial(len(w))//prod(factorial(i) for i in Counter(w).values())

def sex():
    L=column(6)
    B=relabel(L,permutations(range(6)))
    index={}
    for s in multisets(range(10),6):
        if s in index:continue
        i=len(set(index.values()))
        for u in np.sort(B[:,s],axis=1):
            index[tuple(u)]=i
    check(len(index)==5005 and len(set(index.values()))==len(C)==27)
    return L,index

def words(s):
    return (v+(a,b) for v in multisets(s,2) for a,b in product(s,repeat=2))

def ways(v):
    return 4*count(v[:2])

def oct():
    A=column(8)
    P=[]
    for x in permutations((0,1,2,4,5,6)):
        for a,b in [(3,7),(7,3)]:
            P.append(x[:3]+(a,)+x[3:]+(b,))
    B=relabel(A,P)
    rank=np.array([[comb(i+j,j+1) for i in range(35)] for j in range(5)],dtype=np.int64)
    lookup=np.full(35**2*comb(36,2),-1,dtype=np.int64)
    def encode(t):
        return 35**2*rank[np.arange(2),np.sort(t[...,:2],axis=-1)].sum(axis=-1)+35*t[...,2]+t[...,3]
    tot=0
    for s in words(range(35)):
        j=35**2*sum(int(rank[i,v]) for i,v in enumerate(s[:2]))+35*s[2]+s[3]
        if lookup[j]>=0:continue
        ks=encode(B[:,s]); check(np.all(lookup[ks]<0));lookup[ks]=tot; tot+=1
    print("orbits",tot,flush=True); check(tot==1098 and np.min(lookup)==0)
    def classes(t):
        return lookup[encode(t)]
    return classes,{x:i for i,x in enumerate(A)},tot

def target(classes,label,tot):
    L,index=sex()
    lift=np.array([[label[(v[0],v[1],v[2],v[4],v[3],a,1-a,v[5])] for a in (0,1)] for v in L])
    bits=np.array(list(product(range(2),repeat=4)))
    H=[[0]*tot for j in range(6)]
    for s in words(range(10)):
        inds=classes(lift[np.array(s),bits])
        def col(k,t):
            v=L[s[k]]
            return v[:4]+(v[4]^t,v[5]^t)
        for u,d in Counter(map(int,inds)).items():
            for j,(k,r,h) in enumerate([(3,0,0),(3,0,1),(2,0,0),(2,0,1),(2,1,0),(2,1,1)]):
                v,w=col(3,r),col(k,h)
                if sum(v)==sum(w)==3:
                    H[j][u]+=d*ways(s)*C[index[tuple(sorted(s+(L.index(v),L.index(w))))]]
    D={label[norm(t+tuple(1-i for i in t))] for t in product(range(2),repeat=4)}
    R=[0]*tot
    for s in words(sorted(D)):
        R[classes(np.array(s))]+=ways(s)
    check(sum(R)==16**4)
    return [[Fraction(c,2*10**12)-Fraction(r,2000*16) for c,r in zip(h,R)] for h in H]

def basis(t):
    W=list(product(*(range((3,3,4,1)[j]) for j in t)))
    P=list(permutations(range(3)))
    V=[w for w in W if w==min(tuple(p[i] if j!=3 and i!=3 else i for i,j in zip(w,t)) for p in P)]
    def col(k,i):
        if k==3:return (0,0,0,0)
        if k==2:return tuple(int(h==i) for h in range(4))
        return tuple(int(h<3 and h!=i) for h in range(4))
    return np.array([[col(j,i) for j,i in zip(t,w)] for w in V],dtype=np.int64)

def verify():
    classes,label,tot=oct()
    H=target(classes,label,tot)
    matrices=[]
    for j in range(1,7):
        with gzip.open(Path(__file__).with_name('tie%d.json.gz'%j),'rt') as f: matrices.append(json.load(f))
    check(all(len(m)==160 for m in matrices))
    F=[[0]*tot for j in range(6)]
    table=np.zeros((16,16),int)
    for a in product(range(2),repeat=4):
        for b in product(range(2),repeat=4):
            if sum(a)+sum(b)!=4:continue
            table[int(''.join(map(str,a)),2),int(''.join(map(str,b)),2)]=label[norm(a+b)]
    for u,t in enumerate(words(range(4))):
        W=basis(t)@np.array([8,4,2,1])
        n=len(W);p,q=np.tril_indices(n)
        G=[]
        for m in matrices:
            L=np.array(m[u],dtype=object)
            check(L.shape==(n,n) and all(type(v)==int for v in L.flat))
            K=L@L.T
            G.append([int(v) for v in K[p,q]*np.where(p==q,1,2)])
        for e in product(*[(0,1) if j<2 else (0,) for j in t]):
            I=classes(table[W[p],np.where(e,W[q],15-W[q])])
            sign=(-1)**sum(a for a,k in zip(e,t) if k==1)
            for j in range(6):
                A=F[j]
                for h,c in zip(I,G[j]):A[h]+=sign*c
    for j in range(6):
        err=sum(abs(a-Fraction(b,2**88)) for a,b in zip(H[j],F[j]))
        print('case',1+j,'residual bound',float(err))
        check(err<Fraction(1,10**6))
    print('PASS lower bound 499/1000000')
if __name__=='__main__':verify()





