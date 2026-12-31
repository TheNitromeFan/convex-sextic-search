"""Check the obstruction for all complex coordinate powers in the base."""
import json,gzip
from pathlib import Path
from itertools import combinations, product, combinations_with_replacement as multisets
import numpy as np
from product_verify import oct,sex,check,column,basis,count,norm,C

SHIFT=60000
def certificate(classes,L):
    with gzip.open(Path(__file__).with_name("powers.json.gz"),"rt") as f:
        data=json.load(f)
    check(len(data)==4237)
    for s,v in data:
        check(len(s)==6 and all(type(j)==int and 0<=j<35 for j in s))
        check(type(v)==int and abs(v)<2**28)
    J=np.array([u[0] for u in data],np.int64)
    t=classes(J)
    check(len(np.unique(t))==4237)
    z=np.empty(4237,np.int64)
    z[t]=[u[1] for u in data]
    labels=np.array(column(8),np.int64)[J].transpose(0,2,1)@(1<<np.arange(6))
    B=(np.arange(64)[:,None]>>np.arange(6))&1
    table=np.full(256,-1,np.int64)
    for col,k in L.items():
        a=sum(v<<i for i,v in enumerate(col))
        table[a]=table[255-a]=k
    slots=[0,1,2,4,5,6]
    for a,b in combinations(slots,2):
        ii=np.flatnonzero(labels[:,a]+labels[:,b]==63)
        q=labels[ii].copy()
        for c in range(32):
            q[:,a]=c
            q[:,b]=63-c
            D=table[B[q].transpose(0,2,1)@(1<<np.arange(8))]
            check((D>=0).all() and np.array_equal(z[classes(D)],z[t[ii]]))
    a=np.sort(labels[:,slots],axis=1)
    Y=np.empty(4237,np.int64)
    Y[t]=(a+a[:,::-1]==63).all(1)&(labels[:,3]+labels[:,7]==63)
    return z,Y

def positive(A):
    check(A.dtype==np.int64 and np.array_equal(A,A.T) and len(A)<=715)
    M=A*(2**21)
    L=np.linalg.cholesky(M-(SHIFT*2**20)*np.eye(len(M)))
    check(abs(L).max()<2**31)
    L=np.rint(L).astype(np.int64)
    check(max(sum(int(v)**2 for v in row) for row in L)<2**60)
    R=M-L@L.T
    d=R.diagonal().copy()
    np.fill_diagonal(R,0)
    check(abs(R).max()<2**52)
    check((d>abs(R).sum(axis=1)).all())

def verify():
    classes,L=oct(6)
    z,Y=certificate(classes,L)
    S,index=sex()
    pad=np.array([L[v[:3]+(v[4],v[3],0,1,v[5])] for v in S])
    M=z+6*SHIFT*Y
    pairing=total=0
    for s in multisets(range(10),6):
        j=classes(pad[list(s)])
        pairing+=count(s)*C[index[s]]*int(M[j])
        total+=count(s)
    check(total==20**6 and type(pairing)==int and pairing<0)
    print("Pairing with 10^12 B",pairing,flush=True)
    table=np.full((16,16),-1,np.int64)
    for v in column(8):
        a,b=[sum(x<<(3-j) for j,x in enumerate(k)) for k in (v[:4],v[4:])]
        table[a,b]=table[15-a,15-b]=L[v]
    k=0
    for t in multisets(range(4),6):
        W=basis(t)@np.array([8,4,2,1])
        n=len(W)
        p,q=np.tril_indices(n)
        vals=np.zeros(len(p),np.int64)
        for e in product(*[(0,1) if j<2 else (0,) for j in t]):
            D=table[W[p],np.where(e,W[q],15-W[q])]
            check((D>=0).all())
            sign=(-1)**sum(a for a,b in zip(e,t) if b==1)
            vals+=sign*z[classes(D)]
        A=np.empty((n,n),np.int64)
        A[p,q]=A[q,p]=vals
        A[np.diag_indices(n)]+=SHIFT
        positive(A)
        k+=1
        if k%12==0:print('Checked',k,'blocks',flush=True)
    check(k==84)
    print("PASS no joint SOS after any base coordinate powers")
if __name__=='__main__':verify()
