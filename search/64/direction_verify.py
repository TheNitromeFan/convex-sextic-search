"""Exact certificate for one fixed direction of the 64-variable sextic."""
from itertools import combinations_with_replacement as multisets, permutations, product
from math import comb,lcm
from pathlib import Path
import numpy as np
from exact import COLS,orbits,check
from data import C

def classes():
    rows=np.array(list(multisets(range(64),4)),np.int16)
    bits=((np.arange(64)[:,None]>>np.arange(6))&1).astype(np.int16)
    perm=list(permutations(range(3)))
    base=(64**np.arange(4)).astype(np.int32)
    key=rows@base
    for u,v in product(perm,repeat=2):
        g=bits[:,u+tuple(i+3 for i in v)]@(1<<np.arange(6,dtype=np.int16))
        key=np.minimum(key,np.sort(g[rows])@base)
    keys,idx=np.unique(key,return_inverse=True)
    reps=(keys[:,None]//base)%64
    check(len(keys)==33963)
    lookup=np.full(64**4,-1,np.int32)
    lookup[rows@base]=idx
    pairs=np.array(list(multisets(range(64),2)),np.int16)
    def pair_classes(i,j):
        a=np.empty((j-i,len(pairs),4),np.int16)
        a[:,:,:2]=pairs[i:j,None,:]
        a[:,:,2:]=pairs
        a.sort(axis=2)
        ids=lookup[a@base]
        check(ids.min()>=0)
        return ids
    return bits,reps,pairs,pair_classes

def target():
    # Transform the six coefficient axes, one at a time.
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
    return M,S

def direction():
    b=[(-3446827,-3492968),(832470,272033),(486792,-1560281),(163244,37319),
       (863749,144721),(-1488212,1911981),(-517709,-38857),(4506,1634450)]
    w=b+[(r,-s) for r,s in reversed(b)]
    V=[]
    for a in range(64):
        r=s=0
        for j in range(64):
            p,q=w[4*(j&7).bit_count()+(j>>3).bit_count()]
            sign=(-1)**(a&j).bit_count()
            r+=sign*p
            s+=sign*q
        for _ in range(a.bit_count()):
            r,s=s,-r
        check(s==0)
        V.append(r)
    check(sum(i*i for i in V)==12800000954488448)
    return np.array(V,dtype=object)

def coefficients(bits,reps):
    M,S=target()
    V=direction()
    P=[]
    for i in range(0,len(reps),512):
        x=reps[i:i+512]
        n=np.bitwise_xor.reduce(x,axis=1)[:,None]^np.arange(64)
        w=(bits[x].transpose(0,2,1)@np.array([1,2,4,8],np.int16))[:,None,:]
        word=S[w+16*bits+32*bits[n]]
        check(word.min()>=0)
        P.extend((M[tuple(word.transpose(2,0,1))].astype(object)*V*V[n]).sum(axis=1))
    return np.array(P,dtype=object),512*10**12*sum(v*v for v in V)

def verify():
    bits,reps,pairs,ids=classes()
    C0,den=coefficients(bits,reps)
    print('Classes',len(reps),'direction denominator',den,flush=True)
    with np.load(Path(__file__).with_name('factor.npz')) as f:
        A=f['A']
    check(A.dtype==np.int32 and A.ndim==2 and len(A)==len(pairs))
    check(max(sum(int(i)**2 for i in row) for row in A)<2**62)
    A=A.astype(np.int64)
    D=np.zeros(len(reps),dtype=object)
    N=np.zeros(len(reps),dtype=np.int64)
    wt=np.where(pairs[:,0]==pairs[:,1],1,2)
    for i in range(0,len(A),128):
        j=min(i+128,len(A))
        u=ids(i,j)
        gram=A[i:j]@A.T
        np.add.at(D,u,gram.astype(object))
        np.add.at(N,u,wt[i:j,None]*wt)
    check(N.min()>0 and N.sum()==64**4)
    a,b,c,d=reps.T
    wick=((a==b)&(c==d))*(1+2*(a==d))
    check(N@wick==3*64**2)
    # Compare the class totals of B - tau*||X||^4 and the group-averaged Gram polynomial.
    f=lcm(den,3*10**8,2**62)
    E=C0*N*(f//den)-wick.astype(object)*N*32824*(f//(3*10**8))-D*(f//2**62)
    g=lcm(*set(map(int,N)))
    err=sum(int(e)**2*(g//int(n)) for e,n in zip(E,N))
    print('Squared residual',err,'/',g*f*f,flush=True)
    print('Approximate norm',(err/(g*f*f))**.5)
    check(err*10**16 < g*f*f*4**2)
    print('PASS lower bound 0.00032820 for the fixed unit direction')

if __name__=='__main__':verify()

