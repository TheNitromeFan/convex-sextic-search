"""Exact curvature certificate for x in the S3 x S3 fixed space, y arbitrary.
Run with 64-bit Python 3.10+ and NumPy. No solver or floating arithmetic.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import factorial, prod, lcm, isqrt
from pathlib import Path
import json,gzip
import numpy as np
from data import C
from evaluate64 import terms

def check(ok,msg):
    if not ok:
        raise ArithmeticError(msg)

def label(i):
    return 4*(i&7).bit_count()+(i>>3).bit_count()

P=np.array([label(i) for i in range(64)])
G=np.bincount(P)
SIG=(0,1,-1,0,0,-1,1,0)
H=np.arange(16)

def modes(flags):
    s=np.ones(64,dtype=np.int64)
    for k,f in enumerate(flags):
        if f:
            s*=np.array([SIG[(i>>(3*k))&7] for i in range(64)],np.int64)
    h=np.zeros(16,dtype=np.int64)
    np.add.at(h,P,s*s)
    return s,h

def pack(x,y):
    k=np.zeros(x.shape[1],np.int64)
    for a in np.sort(x,axis=0):
        k=16*k+a
    for a in np.sort(y,axis=0):
        k=16*k+a
    return k

def canonical(u,flags):
    z=np.stack([(u>>(4*j))&15 for j in reversed(range(8))])
    best=u.copy()
    for swap in range(2 if flags[0]==flags[1] else 1):
        v=z if not swap else (z%4)*4+z//4
        for mask in (0,3,12,15):
            w=v^mask
            best=np.minimum(best,pack(w[:6],w[6:]))
    return best

def grouped(flags):
    # Enumerate one block per orbit of the two total bit counts.
    _,h=modes(flags)
    blocks={}
    for a in combinations_with_replacement(range(16),3):
        u=sum(i//4 for i in a)
        v=sum(i%4 for i in a)
        for j in range(16):
            if not h[j]:continue
            key=(u+j//4,v+j%4)
            blocks.setdefault(key,[]).append(a+(j,))
    rows=[];keys=[]
    for (i,j),V in sorted(blocks.items()):
        orbit=set(product((i,12-i),(j,12-j)))
        if flags[0]==flags[1]:orbit.update((b,a) for a,b in list(orbit))
        if (i,j)!=min(orbit):continue
        mu=len(orbit)
        M=np.array([int(h[b])*prod(int(G[c]) for c in a)*6//
                    prod(factorial(n) for n in Counter(a).values())
                    for *a,b in V],np.int64)
        A=np.array(V,dtype=np.int64).T
        p,q=np.tril_indices(len(V))
        x=np.vstack((A[:3,p],15-A[:3,q]))
        y=np.vstack((A[3,p],15-A[3,q]))
        keys.append(pack(x,y))
        rows.append((mu,M,p,q))
    u,idx=np.unique(np.hstack(keys),return_inverse=True)
    keys,ref=np.unique(canonical(u,flags),return_inverse=True)
    return rows,keys,ref.ravel()[idx.ravel()]

@lru_cache(None)
def six():
    a=np.array([list(u)+[m,i] for u,m,i in terms()],np.int64)
    check(int(a[:,6].sum())==20**6,"term inventory")
    coeff=np.array(C,dtype=object)[a[:,7]]*a[:,6].astype(object)
    return a[:,:6],coeff

def target(flags,keys):
    s,_=modes(flags)
    R,weights=six()
    a=P[R].T
    K=[];W=[]
    for i,j in combinations(range(6),2):
        t=s[R[:,i]]*s[R[:,j]]
        ok=t!=0
        K.append(pack(np.delete(a[:,ok],(i,j),axis=0),a[[i,j]][:,ok]))
        W.append(weights[ok]*t[ok].astype(object))
    u,idx=np.unique(np.hstack(K),return_inverse=True)
    v=np.zeros(len(u),dtype=object)
    np.add.at(v,idx.ravel(),np.hstack(W))
    T=np.stack([(u>>(4*j))&15 for j in reversed(range(6))])
    f=np.zeros(len(keys),dtype=object)
    for i in range(8):
        z=np.full(len(v),i)
        k=canonical(pack(np.vstack((T[:4],z,15-z)),T[4:]),flags)
        j=np.searchsorted(keys,k)
        check(np.array_equal(keys[j],k),"unaccounted target monomial")
        np.add.at(f,j,v*int(G[i]))
    return f

def verify(flags):
    tag="3"+''.join(str(i) for i in flags)
    with gzip.open(Path(__file__).with_name('slice'+tag+'.json.gz'),'rt') as stream:
        record=json.load(stream)
    tau=F(record['tau'],10**9)
    rows,keys,idx=grouped(flags)
    f=target(flags,keys)
    check(len(rows)==len(record['factors']),"block count")
    rad=np.zeros(len(keys),dtype=object)
    gram=rad.copy();den=rad.copy()
    start=0
    for (mu,m,p,q),factor in zip(rows,record['factors']):
        A=np.asarray(factor,dtype=object)
        check(A.ndim==2 and A.shape[0]==len(m) and all(type(x)==int for x in A.flat),"bad factor")
        B=A@A.T
        ids=idx[start:start+len(p)]
        start+=len(p)
        h=np.where(p==q,1,2).astype(object)
        w=m.astype(object)
        np.add.at(gram,ids,B[p,q]*h)
        np.add.at(den,ids,h*mu*w[p]*w[q])
        np.add.at(rad,ids[p==q],mu*w)
    check(start==len(idx) and all(x>0 for x in den),"residual weights")
    check(sum(rad)==64**3*sum(int(x) for x in modes(flags)[1]),"radial term")
    t=lcm(15*10**12,16*tau.denominator,2**80)
    r=f*(t//(15*10**12))-rad*(tau.numerator*(t//(16*tau.denominator)))-gram*(t//2**80)
    e2=sum(F(int(v)**2,int(d)) for v,d in zip(r,den))*F(256,t*t)
    check(tau>LOW and e2<(tau-LOW)**2,"residual exceeds the margin")
    upper=isqrt((e2.numerator*10**24)//e2.denominator)+1
    print("sector",flags,"blocks",len(rows),"max order",max(len(a[1]) for a in rows),
          "orbits",len(keys),"nominal",tau,"error <",F(upper,10**12),flush=True)
    return tau-F(upper,10**12)

LOW=F(2099,10000000)
if __name__=="__main__":
    lower=min(verify(f) for f in ((0,0),(0,1),(1,1)))
    print("Lower bound for D^2 F/(30*10^12 ||x||^4 ||y||^2)",lower)
    print("PASS on the S3 x S3 fixed space for x and all real y. No unrestricted conclusion.")


