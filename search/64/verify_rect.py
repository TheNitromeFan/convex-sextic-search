"""Exact coefficient test for one direction family of four complex coordinates.
Run verify_three.py as well for the zero-ratio endpoint.
"""
from pathlib import Path
import itertools
import numpy as np
from verify_small import check, bits, inv_table

def rows():
    # Each of (a,b,c) represents z_a z_b w_c with w_1 replaced by t*w_0.
    a,b=np.triu_indices(64)
    c=[0,2,3,63,61,60]
    mon=np.stack((np.repeat(a,6),np.repeat(b,6),np.tile(c,len(a))),axis=1)
    charge=bits[mon].sum(1)[:,1:]@(4**np.arange(5))
    blocks=[mon[charge==q] for q in range(4**5) if (charge==q).any()]
    exponents=1 << np.arange(0,36,6,dtype=np.int64)
    keys=[]
    weights=[]
    meta=[]
    for n in sorted({len(block) for block in blocks}):
        W=np.stack([block for block in blocks if len(block)==n])
        i,j=np.tril_indices(n)
        f=1+(W[:,:,0]!=W[:,:,1])
        sym=1+(i!=j)
        weights.append((f[:,i]*f[:,j]*sym).ravel())
        left=W[:,i].reshape(-1,3)
        right=63-W[:,j].reshape(-1,3)
        T=np.column_stack((left[:,:2],right[:,:2],left[:,2],right[:,2]))
        T[:,:4].sort(axis=1)
        T[:,4:].sort(axis=1)
        dual=63-T[:,[3,2,1,0,5,4]]
        keys.append(np.minimum(T@exponents,dual@exponents))
        meta.append((len(W),n,i,j,sym))
    U,idx=np.unique(np.concatenate(keys),return_inverse=True)
    idx=idx.ravel()
    N=np.zeros(len(U),np.int64)
    np.add.at(N,idx,np.concatenate(weights))
    check(len(U)==26160 and int(N.max())<=96)
    return (U[:,None]>>np.arange(0,36,6))&63,idx,N,meta

def target(M):
    lab,lookup=inv_table()
    G=np.zeros((3,len(M)),np.int64)
    for p,q in itertools.product(range(2),repeat=2):
        T=M.copy()
        ok=np.ones(len(M),bool)
        for j,v in [(4,p),(5,q)]:
            if v:
                ok&=(M[:,j]==0)|(M[:,j]==63)
                T[:,j]^=1
        cols=lab[bits[T].transpose(0,2,1)@(1<<np.arange(6))]
        ok&=cols.min(1)>=0
        coeff=lookup[np.sort(cols[ok],axis=1)@(10**np.arange(6))]
        rad=(T[:,0]+T[:,3]==63)&(T[:,1]+T[:,2]==63)&(T[:,4]+T[:,5]==63)
        d=rad[ok]*(1+(T[ok,0]==T[ok,1]))
        G[p+q,ok]+=24*coeff-10**7*d
    return G

def verify():
    M,index,N,meta=rows()
    G=target(M)
    print('Number of classes',len(M),flush=True)
    tests={(0,1),(1,2),(2,4)}
    tests.update((j,j) for j in (1,2,4))
    for a,b in sorted(tests):
        H=32*G[0]+4*(a+b)*G[1]+2*a*b*G[2]
        file=Path(__file__).with_name('ratio0_%d%d.npz'%(a,b))
        S=np.zeros(len(M),dtype=object)
        start=0
        with np.load(file,allow_pickle=False) as records:
            check(len(records.files)==len(meta))
            for k,(m,n,i,j,sym) in enumerate(meta):
                L=records['arr_%d'%k]
                check(L.dtype.kind=='i' and L.shape==(m,n,n))
                L=L.astype(object)
                D=(L@L.transpose(0,2,1))[:,i,j]*sym.astype(object)
                end=start+D.size
                np.add.at(S,index[start:end],D.ravel())
                start=end
        check(start==len(index))
        scale=32*24*10**12
        error=sum(abs(int(g)*int(n)*2**80-int(v)*scale) for g,n,v in zip(H,N,S))
        check(error*10**6<scale*2**80)
        print('control',a,b,'residual',error/(scale*2**80),flush=True)
    print('PASS six controls for the four-label direction family.')

if __name__=='__main__':verify()
