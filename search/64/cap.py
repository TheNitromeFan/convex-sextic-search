from itertools import permutations,combinations_with_replacement as cwr,product
import math
import numpy as np
from collections import Counter
from exact import C,COLS,orbits,check
from math import prod,comb,factorial
def count(w):return factorial(6)//prod(factorial(v) for v in Counter(w).values())
def types(n):
    for h in cwr(range(n+1),6):
        t=tuple(n-i for i in reversed(h))
        if h<=t:yield h,count(h)*(1 if h==t else 2)
def classes():
    cols=COLS+[tuple(1-u for u in v) for v in COLS]
    words=np.array(cols)@(1<<np.arange(6))
    rank=np.array([[comb(i+j,j+1) for i in range(20)] for j in range(6)],np.int32)
    def encode(s):return rank[np.arange(6),np.sort(s)].sum(-1)
    lut=np.full(comb(25,6),-1,np.int32)
    code=np.full(64,-1,np.int32)
    code[words]=np.arange(20)
    trans=[]
    for a,b,c,d in permutations([0,1,3,4]):
        for i,j in [(2,5),(5,2)]:
            w=np.array(cols)[:,[a,b,i,c,d,j]]@(1<<np.arange(6))
            trans.extend([code[w],code[63-w]])
    T=np.array(trans)
    inds=orbits()[1]
    R=[];N=[]
    for v in cwr(range(20),6):
        j=sum(int(rank[k,x]) for k,x in enumerate(v))
        if lut[j]>=0:continue
        g=np.unique(encode(T[:,v]))
        check(np.all(lut[g]==-1))
        lut[g]=len(R)
        R.append(C[inds[tuple(sorted(i%10 for i in v))]])
        N.append(sum(count(w) for w in np.unique(np.sort(T[:,v]),axis=0)))
    check(lut.min()>=0 and sum(N)==20**6)
    def index(x):
        check(np.all(code[x]>=0))
        return lut[encode(code[x])]
    return np.array(R,np.int64),np.array(N,np.int64),index
def mainblocks(index):
    for h,k in types(3):
        D=np.array(list(product(*[[i for i in range(8) if i.bit_count()==v] for v in h])),np.int16)
        E=(D&4)|((D&1)<<1)|((D&2)>>1)
        a=D@(8**np.arange(6))<=E@(8**np.arange(6))
        W=D[a];m=1+(W!=E[a]).any(1)
        p,q=np.tril_indices(len(W))
        I=index(W[p]+8*(7-W[q]))
        yield h,k,m,p,q,I
def smallblocks(index):
    Z=(np.arange(64)[:,None]>>np.arange(6))&1
    for h,k in types(2):
        D=np.array(list(product(*[[i for i in range(4) if i.bit_count()==v] for v in h])),np.int16)
        p,q=np.tril_indices(len(D))
        T=2*D[p]+16*(3-D[q])
        j=index(T[:,None,:]+Z+8*(1-Z))
        yield h,k,len(D),p,q,j
if __name__=='__main__':
    r,n,index=classes()
    print('classes',len(r),flush=True)
    counts=np.zeros_like(n)
    for h,k,m,p,q,I in mainblocks(index):
        np.add.at(counts,I,k*m[p]*m[q]*(1+(p!=q)))
    print(np.max(abs(n-counts)))
    print(sum(len(z[-1]) for z in smallblocks(index)))
