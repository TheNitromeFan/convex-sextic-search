"""Verify 64-variable Hessian positivity at large real product overlap."""
import numpy as np
from itertools import product, combinations_with_replacement as multisets, permutations
from pathlib import Path
from collections import Counter
from math import comb, factorial, prod, lcm
from fractions import Fraction as Q
from exact import COLS, orbits
from data import C

def check(c):
    if not c:raise ArithmeticError('verification failure')

def count(w):
    return 720//prod(factorial(i) for i in Counter(w).values())

def classes():
    # Even six-bit columns, encoded by their high five bits.
    even=np.array([i for i in range(64) if i.bit_count()%2==0],np.int32)
    low=(even[:,None]>>np.arange(6))&1
    acts=[]
    for t in permutations((0,1,3,4)):
        for y,v in [(2,5),(5,2)]:
            acts.append((low[:,t[:2]+(y,)+t[2:]+(v,)]@(1<<np.arange(6)))>>1)
    acts=np.array(acts)
    rank=np.array([[comb(i+j,j+1) for i in range(32)] for j in range(6)],np.int32)
    lut=np.full(comb(37,6),-1,np.int32)
    def encode(a):
        return rank[np.arange(6),np.sort(a,axis=-1)].sum(-1)
    ids=[];d=[]
    # Enumerate ordered classes of even columns with the weight-one x slots set to zero.
    for y in multisets(range(32),6):
        j=sum(int(rank[i,v]) for i,v in enumerate(y))
        if lut[j]!=-1:continue
        q=np.unique(encode(acts[:,y]))
        check(np.all(lut[q]==-1))
        if (low[list(y)][:,[0,1,3,4]].sum(axis=0)==1).any():
            lut[q]=-2
            continue
        lut[q]=len(ids)
        ids.append(even[list(y)])
        d.append(len(q)*count(y))
    check(len(ids)==42107 and sum(d)==58**4*64 and -1 not in lut)
    return np.array(ids),np.array(d),lambda v:lut[encode(v>>1)]

def target(ids,d):
    # Fourier transform the ordered tensor coefficient.
    index=orbits()[1]
    check(max(map(abs,C))<=10**10)
    M=np.empty((10,)*6,np.int64)
    for w,i in index.items():
        for p in set(permutations(w)):
            M[p]=C[i]
    col=[sum(a<<i for i,a in enumerate(q)) for q in COLS]
    E=[i for i in range(32) if i.bit_count()%2==0]
    S=np.full(64,-1,np.int32)
    S[E]=S[63-np.array(E)]=np.arange(16)
    A=np.array([[(-1)**((b&c).bit_count()+b.bit_count()//2) for c in col] for b in E],np.int64)
    for j in range(6):
        M=(A@M.reshape(10,-1)).reshape((16,)+(10,)*(5-j)+(16,)*j).transpose(1,2,3,4,5,0)
    check(S[ids].min()>=0)
    coeff=M[tuple(S[ids].T)]
    p=(((ids[:,:,None]>>np.arange(6))&1).transpose(0,2,1))@(1<<np.arange(6))
    a,b,c,d0=np.sort(p[:,[0,1,3,4]]).T
    t=((p[:,2]==p[:,5])&(a==b)&(c==d0))*(1+2*(a==d0))
    check(sum(int(v)*int(w) for v,w in zip(t,d))==3*58**2*64)
    return coeff,t

def square(L):
    check(L.dtype==np.int32 and L.ndim==2)
    check(all(sum(int(i)**2 for i in row)<2**59 for row in L))
    A=L.astype(np.int64)
    return A@A.T

def verify(beta=700):
    ids,d,classes_of=classes()
    print('orbits',len(d),flush=True)
    Cbar,t=target(ids,d)
    print('real tensor transformed',flush=True)
    x=np.array([i for i in range(64) if i.bit_count()!=1],np.int32)
    with np.load(Path(__file__).with_name('cert%d.npz'%beta)) as f:
        # Sum each Gram coefficient once per ordered pair of rows.
        g=np.zeros(len(ids),dtype=object)
        s=np.zeros(len(ids),dtype=object)
        l=int(f['l'])
        for k in range(7):
            h=(1<<k)-1
            def words(a,b,h=h):
                return np.sum(((np.stack([a,b,a^b^h],axis=1)[:,:,None]>>np.arange(6))&1)
                              *np.array([1,2,4])[None,:,None],axis=1)
            p,q=np.triu_indices(len(x))
            W=words(x[p],x[q])
            A=square(f['x%d'%k])
            check(len(A)==len(W))
            for i in range(0,len(A),64):
                j=classes_of(W[i:i+64,None,:]+8*W[None,:,:])
                check(j.min()>=0)
                np.add.at(g,j,A[i:i+64].astype(object))
            B=square(f['y%d'%k])
            check(len(B)==len(x))
            for v in x:
                W=words(x,np.full_like(x,v),h^v)
                j=classes_of(W[:,None,:]+8*W[None,:,:])
                check(j.min()>=0)
                np.add.at(s,j,B.astype(object)*(1000*int(v==0)-beta))
            print('charge',k,flush=True)
    # Error from exact sum of squares using weighted Cauchy-Schwarz.
    err=sum((Q(int(c),512*10**12)-Q(int(r),30000)-Q(1000*int(a)+int(b),1000*(1<<(2*l))*int(w)))**2*int(w)
              for c,r,a,b,w in zip(Cbar,t,g,s,d))
    print('error bound',float(err)**.5)
    check(err<Q(1,20000)**2)
    print('PASS. Lower bound 1/20000 for squared overlap at least',Q(beta,1000))

if __name__=='__main__':verify()

