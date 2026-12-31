"""Integer verification on base points fixed by a circle of bit rotations."""
from pathlib import Path
from itertools import combinations,permutations,product
from fractions import Fraction
from collections import defaultdict
import gzip,json
import numpy as np
from exact import C,check
from evaluate64 import terms

BITS=np.arange(64)[:,None]>>np.arange(6)&1
NORMALS=('001111','011112','111111','111113','111122','111223')
DEN=15*10**12
SCALE=2**45

def group(t):
    # Flip any zero positions, permute equal positions, negate nonzero positions.
    out=[]
    for p in permutations(range(6)):
        if not np.array_equal(t[list(p)],t):continue
        for mask in product(*[(0,1) if x==0 else (0,) for x in t]):
            for j in [0,1]:
                out.append((BITS[:,p]^mask^((t!=0)*j))@(1<<np.arange(6)))
    return np.array(out,np.int64)

def pack(w):
    return sum(int(a)<<(6*i) for i,a in enumerate(w))
def key(a,b):
    return pack(sorted(a)+sorted(b))

def sum_orbits(D,K,d):
    # For each representative remove all its translates still present.
    powers=1<<np.arange(0,12*(d+1),6,dtype=np.int64)
    err=0
    while D:
        j,v=D.popitem()
        if not v:continue
        a=K[:,(j//powers)&63]
        a[:,:-2].sort(axis=1)
        a[:,-2:].sort(axis=1)
        for b in np.unique(a@powers):
            v+=D.pop(int(b),0)
        err+=abs(v)
    return err

def polynomial(speed,src,modulus=None):
    H=defaultdict(lambda:defaultdict(int))
    for w,m,i in src:
        X=[j for j,a in enumerate(w) if speed[a]!=0]
        if len(X)>2:continue
        if len(X)==0:pairs=combinations(range(6),2)
        elif len(X)==2:pairs=[X]
        else:continue
        for a,b in pairs:
            pair=speed[w[a]]+speed[w[b]]
            check((pair if modulus is None else pair%modulus)==0)
            x=tuple(w[j] for j in range(6) if j!=a and j!=b)
            H[abs(int(speed[w[a]]))][(x,(w[a],w[b]))]+=m*C[i]
    return H

def check_sector(t,s,speed,K,h,d,records,margin=100,expand=None):
    check(d in (2,3))
    check(type(margin)==int and margin in (10,100))
    U=[j for j in range(32) if not speed[j]]
    V=[j for j in range(32) if abs(speed[j])==s]
    D=defaultdict(int)
    for (x,y),c in h.items():
        if d==2:D[key(x,y)]+=c*SCALE**2
        else:
            for j in U:D[key(x+(j,63-j),y)]+=c*SCALE**2
    for cols in product(U,repeat=d):
        x=tuple(cols)+tuple(63-j for j in cols)
        for j in V:D[key(x,(j,63-j))]-=margin*(DEN//10**6)*SCALE**2
    for rows,factors in records:
        check(all(len(row)==d+1 and all(type(v)==int and 0<=v<64 for v in row) for row in rows))
        W=np.array(rows,np.int64)
        check((speed[W[:,:d]]==0).all() and (abs(speed[W[:,d]])==s).all())
        sums=BITS[W].sum(1)
        check((sums==sums[0]).all())
        if expand is None:
            L=np.asarray(factors,object)
            check(L.ndim==2 and len(L)==len(W) and all(type(v)==int for v in L.flat))
            G=L@L.T
        else:
            G=expand(len(W),factors)
        # The group contains simultaneous complementation.
        p,q=np.tril_indices(len(W))
        A=np.column_stack([W[p,:d],63-W[q,:d],W[p,d],63-W[q,d]])
        A[:,:-2].sort(axis=1)
        A[:,-2:].sort(axis=1)
        keys=A@(1<<np.arange(0,12*(d+1),6,dtype=np.int64))
        for j,z in zip(keys.tolist(),(G[p,q]*np.where(p==q,1,2).astype(object)).tolist()):
            D[j]-=DEN*z
    err=sum_orbits(D,K,d)
    check(type(err)==int)
    bound=Fraction(err,DEN*SCALE**2)
    print(t,s,'degree',2*d+2,'residual',float(bound),flush=True)
    check(bound<Fraction(1,10**6))

def verify():
    with gzip.open(Path(__file__).with_name('planes.json.gz'),'rt') as f:cases=json.load(f)
    src=list(terms())
    check(sum(w for a,w,i in src)==20**6)
    for t in NORMALS:
        k=np.array(list(map(int,t)))
        speed=(1-2*BITS)@k
        K=group(k)
        H=polynomial(speed,src)
        for s in sorted(set(map(abs,speed.tolist()))):
            d,records=cases.pop(t+'_'+str(s))
            check_sector(t,s,speed,K,H[s],d,records)
    check(not cases)
    U=Fraction(889863609913,6400000000000)
    for speed_floor,pair_bound in [(178,99),(898,499)]:
        s=Fraction(speed_floor,10**6)
        check(4*U*s*(1-s)<Fraction(pair_bound,10**6))
    print("PASS lower bound 99/1000000 on all six listed families.")
if __name__=='__main__':verify()
