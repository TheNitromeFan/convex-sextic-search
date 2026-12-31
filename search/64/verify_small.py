"""Exact verification on small supports. Floating point only proposes factors."""
import itertools as it
import numpy as np
from exact import C,orbits,COLS,check
bits=np.arange(64,dtype=np.int64)[:,None]>>np.arange(6)&1
def det(M):
    if len(M)==1:return int(M[0,0])
    return sum((-1)**j*int(z)*det(np.delete(M[1:],j,axis=1)) for j,z in enumerate(M[0]) if z)
def simplex():
    A=np.array([bits[:32,p]@(1<<np.arange(6)) for p in it.permutations(range(6))])
    A=np.minimum(A,63-A)
    powers=1<<np.arange(0,30,5,dtype=np.int64)
    seen=set()
    for b in it.combinations(range(1,32),5):
        u=(0,)+b
        c=np.array(u)
        if int(c@powers) in seen:continue
        z=A[:,c]
        T=z[:,:,None]^z[:,None,:]
        keys=np.unique(np.sort(T,axis=2)@powers)
        seen.update(map(int,keys))
        v=bits[c,0:5][1:]
        yield c,len(keys),abs(det(v))

def extend(families):
    A=np.array([bits[:32,p]@(1<<np.arange(6)) for p in it.permutations(range(6))])
    A=np.minimum(A,63-A)
    seen=set()
    powers=1<<np.arange(0,5*(len(families[0])+1),5,dtype=np.int64)
    for U in families:
        for k in range(1,32):
            if k in U:continue
            V=np.sort(np.r_[U,k])
            if int(V@powers) in seen:continue
            z=A[:,V]
            T=z[:,:,None]^z[:,None,:]
            keys=np.unique(np.sort(T,axis=2)@powers)
            seen.update(map(int,keys))
            yield V

def inv_table():
    lab=np.full(64,-1,np.int64)
    for j,a in enumerate(COLS):
        i=sum(int(b)<<k for k,b in enumerate(a))
        lab[i]=lab[63-i]=j
    look=np.zeros(10**6,np.int64)
    for s,i in orbits()[1].items():look[np.array(s)@(10**np.arange(6))]=C[i]
    return lab,look
def build(U,lab,look,directions=False,margin=100):
    X=np.r_[U,63-U]
    Y=np.arange(64)
    if directions:X,Y=Y,X
    check(type(margin)==int and 0<margin<=3000)
    p,q=np.triu_indices(len(X))
    W=np.column_stack([np.repeat(X[p],len(Y)),np.repeat(X[q],len(Y)),np.tile(Y,len(p))])
    charge=bits[W].sum(1)@(4**np.arange(6))
    take=np.flatnonzero(charge<2048)
    W=W[take]
    code=charge[take]
    il=np.argsort(code,kind='stable')
    freq=np.unique(code,return_counts=True)[1]
    sizes,ct=np.unique(freq,return_counts=True)
    L=[]
    keys=[];mult=[];start=0
    for n,m in zip(sizes,ct):
        row_starts=np.r_[0,np.cumsum(freq)[:-1]][freq==n]
        states=W[il[row_starts[:,None]+np.arange(n)]]
        f=1+(states[:,:,0]!=states[:,:,1])
        p,q=np.tril_indices(n)
        a=states[:,p].reshape(-1,3)
        b=63-states[:,q].reshape(-1,3)
        M=np.column_stack((a[:,:2],b[:,:2],a[:,2],b[:,2]))
        M[:,:4].sort(axis=1);M[:,4:].sort(axis=1)
        w=1+(p!=q)
        mul=(2*f[:,p]*f[:,q]*w).ravel()
        mult.append(mul)
        P=1<<np.arange(0,36,6,dtype=np.int64)
        keys.append(np.minimum(M@P,(63-M[:,[3,2,1,0,5,4]])@P))
        L.append((n,m,p,q,np.sqrt(w),f,slice(start,start+len(mul))))
        start+=len(mul)
    a,ind=np.unique(np.concatenate(keys),return_inverse=True)
    ind=ind.ravel()
    weights=np.concatenate(mult)
    D=np.zeros(len(a),np.int64)
    np.add.at(D,ind,weights)
    M=(a[:,None]>>np.arange(0,36,6,dtype=np.int64))&63
    cols=lab[bits[M].transpose(0,2,1)@(1<<np.arange(6))]
    check(cols.min()>=0)
    coeff=look[np.sort(cols,axis=1)@(10**np.arange(6))]
    r=(M[:,0]+M[:,3]==63)&(M[:,1]+M[:,2]==63)&(M[:,4]+M[:,5]==63)
    h=24*coeff-r*(1+(M[:,0]==M[:,1]))*(margin*10**6)
    return h,ind,D,np.sqrt(weights/D[ind]),L
def candidate(H,ind,N,Z,L,num):
    h=H*np.sqrt(N)/(24*10**12)
    u=h[ind]*Z
    for j in range(num):
        y=np.zeros_like(u)
        for n,m,p,q,w,f,s in L:
            A=np.empty((m,n,n))
            A[:,p,q]=u[s].reshape(m,-1)/w
            e,V=np.linalg.eigh(A)
            B=(V*np.maximum(0,e)[:,None,:])@V.transpose(0,2,1)
            y[s]=(B[:,p,q]*w).ravel()
        g=h-np.bincount(ind,y*Z)
        if np.linalg.norm(g)<1.e-11:return j,y
        u=y+Z*(g+np.bincount(ind,(u-y)*Z))[ind]
    return np.linalg.norm(g),None
def certificate(H,ind,N,Z,L,copies=2,max_iterations=250):
    iters,y=candidate(H,ind,N,Z,L,max_iterations)
    check(y is not None)
    result=np.zeros(len(N),object)
    scale=2**40
    for n,m,p,q,w,f,s in L:
        A=np.empty((m,n,n))
        A[:,p,q]=y[s].reshape(m,-1)/w
        e,V=np.linalg.eigh(A)
        T=V*np.sqrt(np.maximum(0,e))[:,None,:]*np.sqrt(f*np.sqrt(float(copies)))[:,:,None]
        check(np.max(np.abs(T))<1000.)
        R=np.rint(T*scale).astype(np.int64).astype(object)
        B=R@R.transpose(0,2,1)
        numbers=B[:,p,q]*(1+(p!=q)).astype(object)
        np.add.at(result,ind[s],numbers.ravel())
    ref=24*10**12
    err=sum(abs(int(a)*int(c)*scale**2-ref*int(b)) for a,c,b in zip(H,N,result))
    check(err*10**6<ref*scale**2)
    return err/(ref*scale**2)
def verify():
    lab,look=inv_table()
    parents=[U for U,n,k in simplex() if k==1]
    check(len(parents)==39)
    for families in (parents,list(extend(parents))):
        print('Size',len(families[0]),'number of cases',len(families),flush=True)
        worst=0
        for i,U in enumerate(families):
            try:
                worst=max(worst,certificate(*build(U,lab,look)))
            except Exception as exc:
                print('case',i,U,flush=True)
                raise
            if (i+1)%25==0:print('checked',i+1,worst,flush=True)
        print('PASS',len(families),'cases, maximum residual',worst,flush=True)
if __name__=='__main__':verify()
