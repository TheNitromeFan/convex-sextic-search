"""Verify the lower bound for three complex direction coordinates."""
import numpy as np
import itertools as it
from verify_small import bits,check,inv_table,det,certificate


def labelsets():
    for t in it.combinations_with_replacement(range(7),4):
        if sum(t)!=6 or t[1]==0:continue
        mark=np.repeat(np.arange(4),t)
        yield t,np.array([sum(1<<i for i,a in enumerate(mark) if a==b) for b in range(1,4)])

def gauge(Y):
    S=1-2*bits[Y]
    for t in it.combinations(range(6),3):
        P=S[:,t]
        if abs(det(P))!=4:continue
        R=np.rint(4*np.linalg.inv(P)).astype(np.int64)
        check(np.array_equal(P@R,4*np.eye(3,dtype=int)))
        break
    else:raise ArithmeticError('dependent directions')
    p,q=np.triu_indices(64)
    W=np.column_stack([np.repeat(p,len(Y)),np.repeat(q,len(Y)),np.tile(Y,len(p))])
    T=3-2*bits[W].sum(1)
    a=T[:,t]@R
    tag=np.c_[a%8,4*T-a@S]
    _,idx=np.unique(tag,axis=0,return_inverse=True)
    return W,idx.ravel()

def build3(Y,lab,look,margin):
    W,code=gauge(Y)
    il=np.argsort(code,kind='stable')
    freq=np.bincount(code)
    sizes,ct=np.unique(freq,return_counts=True)
    L=[]
    keys=[];mult=[];start=0
    for n,m in zip(sizes,ct):
        pos=np.r_[0,np.cumsum(freq)[:-1]][freq==n]
        V=W[il[pos[:,None]+np.arange(n)]]
        f=1+(V[:,:,0]!=V[:,:,1])
        p,q=np.tril_indices(n)
        a=V[:,p].reshape(-1,3)
        b=V[:,q].reshape(-1,3)
        M=np.column_stack((a[:,:2],63-b[:,:2],a[:,2],b[:,2]))
        M[:,:4].sort(axis=1);M[:,4:].sort(axis=1)
        w=1+(p!=q)
        mul=(f[:,p]*f[:,q]*w).ravel()
        mult.append(mul)
        P=1<<np.arange(0,36,6,dtype=np.int64)
        J=M[:,[3,2,1,0,4,5]]
        J[:,:4]=63-J[:,:4]
        keys.append(np.minimum(M@P,J@P))
        L.append((n,m,p,q,np.sqrt(w),f,slice(start,start+len(mul))))
        start+=len(mul)
    a,ind=np.unique(np.concatenate(keys),return_inverse=True)
    ind=ind.ravel()
    weights=np.concatenate(mult)
    D=np.zeros(len(a),np.int64)
    np.add.at(D,ind,weights)
    M=(a[:,None]>>np.arange(0,36,6,dtype=np.int64))&63
    h=np.zeros(len(D),np.int64)
    for sign in it.product([0,63],repeat=2):
        A=M.copy()
        A[:,4:]^=sign
        cols=lab[bits[A].transpose(0,2,1)@(1<<np.arange(6))]
        ok=cols.min(1)>=0
        h[ok]+=12*look[np.sort(cols[ok],axis=1)@(10**np.arange(6))]
    r=(M[:,0]+M[:,3]==63)&(M[:,1]+M[:,2]==63)&(M[:,4]==M[:,5])
    h-=r*(1+(M[:,0]==M[:,1]))*(margin*10**6)
    return 2*h,ind,D,np.sqrt(weights/D[ind]),L
def verify():
    lab,look=inv_table()
    n=0
    for t,Y in labelsets():
        err=certificate(*build3(Y,lab,look,10),copies=1)
        print(t,'residual',err,flush=True)
        n+=1
    check(n==5)
    print('PASS three direction labels 9/1000000')
if __name__=='__main__':verify()
