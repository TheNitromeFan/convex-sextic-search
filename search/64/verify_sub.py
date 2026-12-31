"""Check moment obstructions for w_j = z_{j XOR s} u_j.
Use Python 3.10+ on a 64-bit system with NumPy.
"""
import gzip
import json
from math import factorial,prod
from pathlib import Path
from collections import Counter
from itertools import permutations
import numpy as np
from exact import C,COLS,check,orbits

BITS=(np.arange(64)[:,None]>>np.arange(6))&1
POW=128**np.arange(6,dtype=np.int64)

def key(cols,k):
    a=cols.copy()
    a[...,:k].sort(axis=-1)
    a[...,k:].sort(axis=-1)
    return a@POW

def lookup(k,items):
    # Expand under row permutations and normalize the first u label to zero.
    check(all(type(i)==type(v)==int and 0<=i<2**42 and abs(v)<2**36 for i,v in items))
    indices,moments=np.array(items,dtype=np.int64).T
    action=[]
    for p in permutations(range(6)):
        for swap in (False,True):
            q=BITS[:,p]@(1<<np.arange(6))
            action.append(np.r_[q,64+(63-q if swap else q)])
    action=np.array(action,dtype=np.int16)
    cols=(BITS[indices[:,None]>>(6*np.arange(7))&63].transpose(0,2,1)@(1<<np.arange(7)))
    codes=[];values=[]
    for i in range(0,len(cols),80):
        c=key(action[:,cols[i:i+80]],k)
        codes.append(c.ravel())
        values.append(np.broadcast_to(moments[i:i+80],c.shape).ravel())
    keys=np.concatenate(codes)
    val=np.concatenate(values)
    a,b,inv=np.unique(keys,return_index=True,return_inverse=True)
    z=val[b]
    check(np.array_equal(val,z[inv.ravel()]))
    def apply(i,j,t):
        x=t^i[:,None]
        cols=(BITS[x].transpose(0,2,1)@(1<<np.arange(6)))+64*BITS[i^j]
        v=key(cols,k)
        p=np.searchsorted(a,v)
        check((p<len(a)).all() and np.array_equal(a[p],v))
        return z[p]
    return apply

def positive(A):
    # Floating point only proposes a factor. Use integer diagonal dominance.
    check(A.dtype==np.int64 and np.array_equal(A,A.T) and len(A)<=700)
    check(abs(A).max()<2**36)
    M=A*2**21
    t=np.linalg.eigvalsh(M)[0]*0.5
    L=np.linalg.cholesky(M-t*np.eye(len(M)))
    check(abs(L).max()<2**31)
    L=np.rint(L).astype(np.int64)
    check(max(sum(int(v)**2 for v in row) for row in L)<2**60)
    R=M-L@L.T
    d=R.diagonal().copy()
    np.fill_diagonal(R,0)
    check(abs(R).max()<2**52)
    check((d>abs(R).sum(axis=1)).all())

def blocks(k):
    # Enumerate rows containing a required label or its complement.
    s=(1<<k)-1
    i,j=np.triu_indices(64)
    y=np.repeat(np.arange(64),len(i))
    a,b=np.tile(i,64),np.tile(j,64)
    v=y^s
    buf=[]
    for sign in (0,1):
        d=v^(63*sign)
        charge=2*(BITS[v]-BITS[y])+3-2*(BITS[d]+BITS[a]+BITS[b])
        keep=(charge>0).all(1)
        keep&=(np.diff(charge[:,:k])>=0).all(1)&(np.diff(charge[:,k:])>=0).all(1)
        if sign:keep&=(a!=v)&(b!=v)
        buf.append(np.column_stack([charge,y,d,a,b,np.full(len(y),sign)])[keep])
    A=np.vstack(buf)
    for t in np.unique(A[:,:6],axis=0):
        W=A[(A[:,:6]==t).all(1),6:]
        count=64
        for g in (t[:k],t[k:]):
            count*=factorial(len(g))//prod(factorial(v) for v in Counter(g).values())
        yield W,count

def verify():
    with gzip.open(Path(__file__).with_name('substitutions.json.gz'),'rt') as f:
        data=json.load(f)
    rank=np.full(64,-1,np.int64)
    for i,v in enumerate(COLS):
        h=sum(c<<j for j,c in enumerate(v))
        rank[h]=rank[63-h]=i
    O=orbits()[1]
    table=np.zeros(10**6,dtype=np.int64)
    table[np.array(list(O.keys()))@(10**np.arange(6))]=np.array(C)[list(O.values())]
    for k in range(1,7):
        apply=lookup(k,data[str(k)])
        val=count=num=0
        for W,m in blocks(k):
            n=len(W)
            p,q=np.tril_indices(n)
            M=np.empty((n,n),np.int64)
            M[p,q]=M[q,p]=apply(W[p,0],63-W[q,0],np.c_[W[p,1:4],63-W[q,1:4]])
            positive(M)
            used=(W[p,4]==0)&(W[q,4]==0)
            p=p[used];q=q[used]
            if len(p):
                labels=np.c_[W[p,0],63-W[q,0],W[p,2:4],63-W[q,2:4]]
                cols=rank[BITS[labels].transpose(0,2,1)@(1<<np.arange(6))]
                check(cols.min()>=0)
                coeff=table[np.sort(cols)@(10**np.arange(6))]
                wt=1+(W[:,2]!=W[:,3])
                w=m*wt[p]*wt[q]*(1+(p!=q))
                count+=int(w.sum())
                val+=sum(w.astype(object)*coeff*M[p,q])
            num+=1
        check(type(val)==int and val<0 and count==20**6)
        print('Flipped bits',k,'blocks',num,'pairing',val,flush=True)
    print('PASS all six nonzero bit-flip types obstruct joint SOS')

if __name__=='__main__':verify()
