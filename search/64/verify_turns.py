"""Quarter-turns on three to six chosen bits. Exact residual tests."""
import gzip, json, itertools as it, math
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from exact import COLS, C, label, orbits, representatives, pattern, check
from verify_positive import RANK, LAB, COL8, STATES

def encode(a):
    return RANK[np.arange(6),a].sum(axis=-1,dtype=np.int32)

def make_table():
    perm=np.array(list(it.permutations(range(8))),np.int16)
    bits=(np.array(COL8,dtype='int16')[:,None]>>np.arange(7,-1,-1,dtype='int16'))&1
    P=LAB[(bits[:,perm].transpose(1,0,2))@(1<<np.arange(7,-1,-1,dtype='int16'))].astype(np.uint8)
    table=np.full(math.comb(40,6),-1,dtype=np.int32)
    equiv=[]
    for i in range(len(table)):
        if table[i]>=0: continue
        a=i
        u=[]
        for row in RANK[::-1]:
            b=int(np.searchsorted(row,a,side='right'))-1
            u.append(b)
            a-=int(row[b])
        u=u[::-1]
        check(a==0)
        H=P[:,u]
        idx=encode(np.sort(H,axis=1))
        check(idx.min()==i and (table[idx]<0).all())
        p=np.argsort(H,axis=1,kind="stable").astype(np.int32)
        table[idx]=len(equiv)*46656+p@(6**np.arange(6,dtype=np.int32))
        A=np.unique(p[idx==i],axis=0).tolist()
        for j in range(5):
            if u[j]==u[j+1]:
                a=list(range(6))
                a[j],a[j+1]=a[j+1],a[j]
                A.append(a)
        A=np.array(A)
        link=np.arange(64)
        arrows=(((np.arange(64)[:,None]>>np.arange(6))&1)@(1<<A.T))
        while True:
            ref=np.minimum(link,link[arrows].min(1))
            if np.array_equal(ref,link):break
            link=ref
        equiv.append(link)
    check(len(equiv)==310 and table.min()>=0)
    p=np.arange(46656,dtype='int32')[:,None]//(6**np.arange(6,dtype='int32'))%6
    P=np.array([(1<<p)@((u>>np.arange(6,dtype='int32'))&1) for u in range(64)],dtype=np.uint16)
    return table,np.array(equiv),P

def octic_keys(tab,s):
    T,E,P=tab
    M=np.flatnonzero([i.bit_count()==s for i in range(64)])
    eq=64*np.arange(310)[:,None]+E
    Z=np.full_like(E,-1,dtype='int32')
    Z[:,M]=np.unique(eq[:,M],return_inverse=True)[1].reshape(310,-1)
    def key(a,mask):
        q=np.argsort(a,axis=-1,kind='stable')
        tag=((mask>>q)&1)@(1<<np.arange(6))
        ids=T[encode(np.take_along_axis(a,q,axis=-1))]
        result=Z[ids//46656,P[tag,ids%46656]]
        check(result.min()>=0)
        return result
    return int(Z.max())+1,key

def sextic_keys(s):
    acts=np.array([[label([v[i] for i in p])for v in COLS]for p in it.permutations(range(6))])
    idx=np.full(10**6,-1,np.int32)
    def key(a,mask):
        check(mask==(1<<s)-1)
        return np.concatenate([np.sort(a[...,:s],axis=-1),np.sort(a[...,s:],axis=-1)],axis=-1)@(10**np.arange(6))
    k=0
    for a,b in pairs(s):
        if idx[key(np.array(a+b),(1<<s)-1)]>=0:continue
        u=np.unique(key(acts[:,a+b],(1<<s)-1))
        check((idx[u]<0).all())
        idx[u]=k
        k+=1
    def lookup(a,mask):
        result=idx[key(a,mask)]
        check(result.min()>=0)
        return result
    return k,lookup

def pairs(s):
    return it.product(it.combinations_with_replacement(range(10),s),
                      it.combinations_with_replacement(range(10),6-s))

def target(s,size,key,mu,D):
    _,index,_=orbits()
    ext=np.array([[LAB[sum(b<<(7-i)for i,b in enumerate(v+(a,1-a)))]for a in (0,1)]for v in COLS])
    bits=np.array(list(it.product(range(2),repeat=6)))
    T=np.zeros(size,dtype=object)
    mask=(1<<s)-1
    for a,b in pairs(s):
        n=64*math.factorial(s)*math.factorial(6-s)//math.prod(math.factorial(t) for u in (a,b)for t in Counter(u).values())
        m=int(np.sum(1-2*(np.sum(np.array(COLS)[list(a)],axis=0)%2)))
        val=C[index[tuple(sorted(a+b))]]*n*((m*m-6)*(-1)**s)
        if s%2:
            ids=key(ext[np.array(a+b),bits],mask)
            np.add.at(T,ids,val)
        else:
            T[key(np.array(a+b),mask)]+=val
    if s%2:
        choices=[LAB[(i<<4)+15-i] for i in range(8)]
        a=np.array(list(it.product(choices,repeat=6)),dtype=np.int16)
        for b in np.array_split(a,20):
            np.add.at(T,key(b,mask),-mu*(D//(8*10**6)))
    else:
        choices=[label(v+tuple(1-t for t in v))for v in it.product(range(2),repeat=3) if not v[0]]
        a=np.array(list(it.product(choices,repeat=6)),dtype=np.int16)
        np.add.at(T,key(a,mask),-8*mu*(D//10**6))
    return T

def weights(H,n):
    A=np.array(H,dtype=object)
    check(A.ndim==2 and A.shape[0]==n and all(type(i) is int for i in A.flat))
    G=A@A.T
    i,j=np.tril_indices(n)
    return i,j,G[i,j]*np.where(i==j,1,2).astype(object)

def squares(s,key,size,records):
    T=np.zeros(size,dtype=object)
    if s%2:
        for t,mask,words,H in records:
            check(len(t)==6 and all(type(v) is int and 0<=v<4 for v in t))
            check(type(mask) is int and 0<=mask<=63 and mask.bit_count()==s)
            check(all(len(a)==6 and all(type(i) is int and 0<=i<len(STATES[k]) for k,i in zip(t,a)) for a in words))
            A=np.array([[STATES[k][i] for k,i in zip(t,a)] for a in words])
            i,j,c=weights(H,len(A))
            for m in it.product(*[((0,1) if k<2 else (0,)) for k in t]):
                sign=(-1)**sum(a for k,a in zip(t,m) if k==1)
                labels=LAB[16*A[i]+(A[j]^((1-np.array(m))*15))]
                np.add.at(T,key(labels,mask),sign*c)
    else:
        K=np.array([[pattern(i,j)for j in range(3)]for i in range(3)])
        for p,q,H in records:
            check(type(p) is int and type(q) is int and 0<=p<=s and 0<=q<=6-s)
            W=np.array(representatives(p+q),int)
            i,j,c=weights(H,len(W))
            t=K[W[i],W[j]]
            a=np.column_stack((t[:,:p],np.full((len(i),s-p),pattern(-1,-1),int),
                              t[:,p:],np.full((len(i),6-s-q),pattern(-1,-1),int)))
            np.add.at(T,key(a,(1<<s)-1),c)
    return T

def verify(s,tab=None):
    with gzip.open(Path(__file__).with_name('turns%d.json.gz'%s),'rt') as f:
        mu,records=json.load(f)
    check(type(mu) is int)
    size,key=octic_keys(tab,s) if s%2 else sextic_keys(s)
    check(size=={3:2731,4:109,5:1072,6:27}[s])
    D=30*10**12*(64 if s%2 else 1)
    T=target(s,size,key,mu,D)
    G=squares(s,key,size,records)
    err=Q(sum(abs(int(t)*2**90-int(g)*D)for t,g in zip(T,G)),2**90*D)
    if s%2:err*=32
    print('bits',s,'classes',size,'squares blocks',len(records),'scaled residual',err,flush=True)
    check(err<Q(1,10**6) and mu>=100)
    if s%2:check(mu>=200)

if __name__=='__main__':
    verify(4)
    verify(6)
    tab=make_table()
    verify(5,tab)
    verify(3,tab)
    print('PASS quarter-turn products of three to six bits')

