"""Curvature in directions supported on two real tensor coordinates.
Run from the proof directory with Python 3.10+ and NumPy 2.x.
Floating point suggests integer factors. All proof checks are exact.
"""
from fractions import Fraction as Q
from itertools import permutations,product
from math import comb
import numpy as np
from exact import orbits,COLS,check
from data import C
def rank(k):
    return np.array([[comb(i+j,j+1)for i in range(8)]for j in range(k)],np.int64)
def enc(A):
    k=A.shape[-1]
    if k==0:return np.zeros(A.shape[:-1],np.int64)
    return rank(k)[np.arange(k),np.sort(A,axis=-1)].sum(-1)
def setup():
    _,idx,_=orbits()
    keys=np.array(list(idx))
    vals=np.array([C[i] for i in idx.values()],np.int64)
    T=np.zeros((10,)*6,np.int64)
    for p in permutations(range(6)):
        T[tuple(keys[:,p].T)]=vals
    check(np.all(T!=0))
    return T
def prep(k,e,T):
    # Canonicalize first k active and final 6-k inactive bit columns.
    a=np.array(list(product((0,1),repeat=3)),np.int64)
    transform=[];codes=[]
    for w in (e,0):
        u=np.c_[a,(a.sum(1)+w)%2,np.zeros(8,int),np.full(8,w)]
        transform.append(1-2*((u.sum(1)[:,None]//2+u@np.array(COLS).T)%2))
        codes.append(np.array([u[:,p[:3]]@np.array([4,2,1])for p in permutations(range(4))]))
    B=T
    for A in [transform[0]]*k+[transform[1]]*(6-k):
        B=(A@B.reshape(10,-1)).T.reshape(B.shape[1:]+(8,))
    from itertools import combinations_with_replacement as cw
    U=[np.array(list(cw(range(8),j)),int)for j in (k,6-k)]
    for i in range(2):
        U[i]=U[i][np.argsort(enc(U[i]))]
    m,n=map(len,U)
    A=np.concatenate((np.repeat(U[0],n,axis=0),np.tile(U[1],(m,1))),axis=1)
    value=B[tuple(A.T)]
    left=enc(codes[0][:,U[0]])
    right=enc(codes[1][:,U[1]])
    if e:left=np.minimum(left,enc(7-codes[0][:,U[0]]))
    labels=np.min(n*left[:,:,None]+right[:,None,:],axis=0).ravel()
    check(np.array_equal(value,value[labels]))
    return labels,value
def problem(k,T,margin):
    d=(1<<k)-1
    P=[prep(k,e,T)for e in (0,1)]
    ids=np.array([z[0]for z in P]);co=np.array([z[1]for z in P])
    m=co.shape[1]
    I=[];R=[];W=[];blocks=[]
    for i,j in product(range(k//2+1),range(7-k)):
        h=(1<<i)-1+(((1<<j)-1)<<k)
        mult=comb(k,i)*comb(6-k,j)*(1+(2*i<k))
        a=np.tile(np.arange(64),2)
        c=np.repeat([0,d],64)
        b=a^h^c
        a,b,c=[u[a<=b]for u in (a,b,c)]
        n=len(a)
        u,v=np.tril_indices(n)
        e=(c[u]!=c[v]).astype(int)
        t=c[u]
        z=(np.stack((a[u]^t,b[u]^t,a[v]^t),axis=1)[:,:,None]>>np.arange(6))&1
        q=z.transpose(0,2,1)@np.array([4,2,1])
        key=ids[e,enc(q[:,:k])*comb(13-k,6-k)+enc(q[:,k:])]+m*e
        y=((a[u]==b[u])&(a[v]==b[v])).astype(int)+((a[u]==a[v])&(b[u]==b[v])).astype(int)+((a[u]==b[v])&(a[v]==b[u])).astype(int)
        r=y*(1-e)
        F=1+(a!=b)
        w=F[u]*F[v]*mult*(1+(u!=v))
        I.append(key);R.append(r);W.append(w)
        blocks.append((u,v,np.sqrt(1+(u!=v)),n,F*np.sqrt(mult)))
    keys,ix,inv=np.unique(np.concatenate(I),return_inverse=True,return_index=True)
    N=np.zeros(len(keys),np.int64)
    np.add.at(N,inv,np.concatenate(W))
    check(sum(N)==64**3*4)
    radial=np.concatenate(R)
    check(np.array_equal(radial[ix][inv],radial))
    check(radial[ix]@N==64**2*2*3)
    val=3*co.ravel()[keys]-512*10**6*margin*radial[ix]
    return inv,np.concatenate(W),N,val,blocks
def solve(k,T,margin,steps):
    inv,w,N,val,blocks=problem(k,T,margin)
    C=np.sqrt(w/N[inv])
    target=val/(3*512*1.e12)*np.sqrt(N)
    q=target[inv]*C
    for step in range(steps):
        z=np.empty_like(q)
        a=0
        for u,v,s,n,_ in blocks:
            b=a+len(u)
            A=np.zeros((n,n))
            A[u,v]=A[v,u]=q[a:b]/s
            e,V=np.linalg.eigh(A)
            U=V[:,e<0]
            z[a:b]=((U*e[e<0])@U.T)[u,v]*s
            a=b
        x=q-z
        g=target-np.bincount(inv,x*C)
        err=np.linalg.norm(g)

        if err<1e-8:break
        q=x+C*(g+np.bincount(inv,z*C))[inv]
    D=2**35
    aa=0
    coeff=np.zeros(len(N),dtype=object)
    for u,v,s,n,mass in blocks:
        bb=aa+len(u)
        H=np.zeros((n,n))
        H[u,v]=H[v,u]=x[aa:bb]/s
        e,V=np.linalg.eigh(H)
        W=V*np.sqrt(np.maximum(e,0))*np.sqrt(mass[:,None])
        # Only these resulting integer matrices are used in the proof.
        L=np.array([[int(t)for t in row]for row in np.rint(D*W)],dtype=object)
        check(L.shape==(n,n) and all(type(t) is int for t in L.flat))
        G=L@L.T
        weights=np.where(u==v,1,2).astype(object)
        np.add.at(coeff,inv[aa:bb],G[u,v]*weights)
        aa=bb
    check(aa==len(inv))
    residual=sum((Q(int(d)*int(t),3*512*10**12)-Q(int(b),D**2))**2/int(d)
                 for d,t,b in zip(N,val,coeff))
    check(residual<Q(1,10**12))
    print("k",k,"orbits",len(N),"iterations",step+1,
          "squared residual %.7g"%float(residual),"proved",(margin-1),"/ 10^6",flush=True)

def verify():
    check(len(C)==27 and max(abs(v)for v in C)<10**10)
    T=setup()
    for k in range(1,7):
        solve(k,T,850 if k<6 else 200,350)
    U=Q(889863609913,6400000000000)
    check(Q(849,10**6)>U*Q(61,10000))
    check(Q(199,10**6)>U*Q(143,100000))
    print("PASS all two-coordinate real tensor direction spaces")

if __name__=='__main__':
    verify()
