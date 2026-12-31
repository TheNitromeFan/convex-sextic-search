"""Verify the degree bound on the common divisor of the maximal minors.

The modular calculations exhibit particular lines and particular linear
combinations of columns. Every rank used in the proof is checked exactly.
"""
from collections import Counter,defaultdict
from itertools import product
from math import isqrt
import random
import numpy as np

P=65521
def check(v):
    if not v:raise ArithmeticError('failed rank certificate')

def families():
    R=defaultdict(list)
    for a,b in product(range(64),repeat=2):
        t=(a^b).bit_count()
        j=(a&b).bit_count()
        R[6-j-t,j,t].append((a,b))
    check(len(R)==28 and sum(map(len,R.values()))==4096)
    for h in ((6,0,0),(5,1,0),(0,0,6)):
        del R[h]
    return dict(R)

def minimal(R):
    order=sorted(R,key=lambda h:(-len(R[h]),h))
    def possible(hs):
        n=b=c=d=0
        for h in hs:
            i,j,t=h
            s=len(R[h])
            n+=s
            b+=s*(j%2==0)
            c+=s*((j+t)%2==0)
            d+=s*(j%2==0 or (j+t)%2==0)
        return n>=64 and b>=1 and c>=1 and d>=2
    def walk(S,k):
        # Once this set passes, no proper superset can be minimal.
        if possible(S):
            if all(not possible(S[:i]+S[i+1:]) for i in range(len(S))):
                yield S
            return
        for i in range(k,len(order)):
            yield from walk(S+(order[i],),i+1)
    yield from walk((),0)

def maps(R):
    rng=random.Random(1785)
    x,y=np.array([[rng.randrange(P) for i in range(64)] for j in range(2)],np.int64)
    out={}
    for h,W in R.items():
        ix=np.array([[k^a for k in range(64)] for a,b in W]).T
        sign=np.array([[(-1)**((k^a)&b).bit_count() for k in range(64)] for a,b in W]).T
        out[h]=(sign*y[ix]%P,sign*x[ix]%P)
    return out

def reduce_pencil(C):
    # Simultaneously row reduce [Y X], with Y the leading coefficient.
    n=C.shape[1]//2
    I=[]
    for j in range(n):
        k=len(I)
        ix=np.flatnonzero(C[k:,j])
        if not len(ix):continue
        h=k+ix[0]
        C[[k,h]]=C[[h,k]]
        C[k]=C[k]*pow(int(C[k,j]),-1,P)%P
        v=C[:,j].copy()
        v[k]=0
        C[:]=(C-v[:,None]*C[k])%P
        I.append(j)
        if len(I)==64:break
    check(len(I)==64)
    Y,X=C[:,:n],C[:,n:]
    check(np.array_equal(Y[:,I],np.eye(64,dtype=np.int64)))
    J=[j for j in range(n) if j not in I]
    F=X[:,I]
    H=(X[:,J]-F@Y[:,J])%P
    return F,H

def rank(A):
    k=0
    for j in range(A.shape[1]):
        ix=np.flatnonzero(A[k:,j])
        if not len(ix):continue
        h=k+ix[0]
        A[[k,h]]=A[[h,k]]
        row=A[k]*pow(int(A[k,j]),-1,P)%P
        A[k+1:]=(A[k+1:]-A[k+1:,j,None]*row)%P
        k+=1
        if k==64:break
    return k

def verify():
    check(all(P%q for q in range(2,isqrt(P)+1)))
    R=families()
    V=maps(R)
    sets=list(minimal(R))
    check(len(sets)==137)
    print('Minimal orbit unions',len(sets),flush=True)
    rng=np.random.Generator(np.random.PCG64(1785))
    tally=Counter()
    for S in sets:
        W=np.vstack([np.hstack([V[h][i] for h in S]) for i in range(2)])
        check(W.dtype==np.int64 and W.shape[1]<=4096)
        Z=rng.integers(0,P,(W.shape[1],67),dtype=np.int64)
        Y,X=np.split(W@Z%P,2)
        F,H=reduce_pencil(np.hstack((Y,X)))
        blocks=[H]
        for j in range(63):
            blocks.append(F@blocks[-1]%P)
        r=rank(np.hstack(blocks))
        check(r>=62)
        tally[r]+=1
    print('Exact ranks',dict(sorted(tally.items())))
    print('PASS maximal-minor common divisor degree at most two in all 137 cases')
if __name__=='__main__':verify()
