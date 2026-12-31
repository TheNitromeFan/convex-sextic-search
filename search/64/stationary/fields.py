"""The 363 invariant gradient pairings and their seven Euler relations."""
import numpy as np
from scipy import sparse
from itertools import combinations, combinations_with_replacement, permutations
from fractions import Fraction
from blocks import check,bits
from exact import orbits,COLS
from data import C

DROP = [26,43,9,49,54,48,24]
POW = 10**np.arange(6,dtype=np.int64)

def euler(reps):
    quartics = [v for v in combinations_with_replacement(range(7),3) if sum(v)==6]
    # Five inputs have bit sum 2. The missing derivative label is zero.
    rows = []
    for j in DROP:
        w = [bits(2)[d] for d in reps[j]]
        r = [0]*7
        for a in range(5):
            if any(x>>a&1 for x in w):
                continue
            labels=[k for k in range(5) if k!=a]
            col=[sum(((x>>k)&1)<<i for i,k in enumerate(labels)) for x in w]
            b=[min(t,15-t) for t in col]
            v=tuple(sorted(b.count(k) for k in (3,5,6)))
            r[quartics.index(v)]+=1
        rows.append(list(map(Fraction,r)))
    for i in range(7):
        pivots=[j for j in range(i,7) if rows[j][i]]
        check(len(pivots)>0,"Euler relations")
        j=pivots[0]
        rows[i],rows[j]=rows[j],rows[i]
        for j in range(i+1,7):
            f=rows[j][i]/rows[i][i]
            rows[j]=[a-b*f for a,b in zip(rows[j],rows[i])]

def lookup(y,B):
    tab = np.full(10**6,-1,np.int32)
    acts = []
    for u in permutations(range(5-y)):
        v = u+(4,) if y else u
        acts.append([B[sum(((x>>i)&1)<<j for j,i in enumerate(v))] for x in bits(2)])
    A = np.array(acts)
    reps = []
    for h in combinations_with_replacement(range(10),6):
        if tab[np.array(h)@POW]!=-1:
            continue
        tab[np.sort(A[:,h],axis=1)@POW]=len(reps)
        reps.append(h)
    check(len(reps)==(287 if y else 76))
    if not y:
        euler(reps)
    return tab,len(reps)

def field_system(ids):
    n=len(ids)
    t=ids[:,None]>>(9*np.arange(6))&511
    a=t[:,:,None]>>np.array([0,1,2,3,4,5,6,7,9,8])&1
    check((a.sum(2)==5).all())
    T=np.full(64,-1,np.int32)
    for i,v in enumerate(COLS):
        j=sum(x<<k for k,x in enumerate(v))
        T[j]=T[63-j]=i
    B=np.full(32,-1,np.int32)
    for i,j in enumerate(bits(2)):
        B[j]=B[31-j]=i
    c=np.zeros(10**6,np.int64)
    check(max(map(abs,C))<10**10)
    for s,p in orbits()[1].items():
        c[np.array(s)@POW]=C[p]
    SG=[]
    for y in range(2):
        L,l=lookup(y,B)
        ixs,jxs,sxs=[],[],[]
        for u0 in combinations(range(8),3+y):
            for u1 in combinations((8,9),2-y):
                u=u0+u1
                v=tuple(i for i in range(10) if i not in u)
                b=sum(a[:,:,i] for i in u)
                r=np.flatnonzero(((b==2)|(b==3)).all(1))
                if not len(r):
                    continue
                w=a[r]
                g=w[:,:,u]@(1<<np.arange(5))+(3-b[r])*32
                h=w[:,:,v]@(1<<np.arange(5))
                check(B[h].min()>=0 and T[g].min()>=0)
                j=L[np.sort(B[h],axis=1)@POW]
                check(j.min()>=0)
                p=c[np.sort(T[g],axis=1)@POW]
                ixs.append(r.astype(np.int32))
                jxs.append(j)
                sxs.append(p)
        M=sparse.coo_matrix((np.concatenate(sxs),(np.concatenate(ixs),np.concatenate(jxs))),shape=(n,l)).tocsr()
        SG.append(M)
    S=sparse.hstack(SG,format='csr')
    check(S.shape==(n,363))
    return S[:,np.delete(np.arange(363),DROP)].tocsc()
