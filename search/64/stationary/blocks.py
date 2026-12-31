"""Integer Fourier blocks of a real invariant moment matrix."""
from collections import defaultdict
from functools import lru_cache
from itertools import permutations, combinations_with_replacement
from math import factorial
import numpy as np

def check(ok, message="invariant failed"):
    if not ok:
        raise ArithmeticError(message)

def bits(w):
    return [v for v in range(32) if v.bit_count() == w]

S = np.array([[sum(1 << j for j, i in enumerate(s+(4,)) if x >> i & 1)
               for x in range(32)] for s in permutations(range(4))], np.uint8)

def group(k, l):
    return np.array([a+b+tuple(range(k+l, 6)) for a in permutations(range(k))
                     for b in permutations(range(k,k+l))], np.int32)

def rows(k, l, G):
    A = np.array([u+v+(0,)*(6-k-l)
                  for u in combinations_with_replacement(bits(2),k)
                  for v in combinations_with_replacement(bits(1),l)], np.uint8)
    Z = S[:,A]
    W = np.concatenate([np.sort(Z[:,:,:k]),np.sort(Z[:,:,k:k+l]),Z[:,:,k+l:]], axis=2)
    code = W @ np.array([32**(5-i) for i in range(6)], dtype=np.int64)
    D = defaultdict(list)
    for i in np.flatnonzero(code[0]==np.min(code,axis=0)):
        c = A[i]
        t = code[:,i]==code[0,i]
        m = int(sum((Z[t,i,:]==c).all(axis=1)))
        u = c[G]
        h = tuple(np.where(np.any((u[None]==Z[t,i,None,:]).all(axis=2),axis=0))[0])
        D[h].append((tuple(c),24//m))
    check(sum(len(G)//len(h)*sum(w for _,w in vs) for h,vs in D.items()) == 10**k*5**l)
    return D

def parts(n, top=6):
    if n==0:
        yield ()
    for v in range(1,min(top,n)+1):
        for p in parts(n-v,v):
            yield (v,)+p

def standard(p):
    if not p:
        yield ()
        return
    for i,r in enumerate(p):
        if i+1<len(p) and p[i+1]==r:
            continue
        for w in standard(tuple(c-(j==i) for j,c in enumerate(p) if c-(j==i))):
            yield w+(i,)

def polytabloid(w):
    # w[j] is the row containing entry j
    cols = defaultdict(list)
    for j,i in enumerate(w):
        cols[w[:j].count(i)].append(j)
    a = {w:1}
    for col in cols.values():
        b = {}
        for p in permutations(col):
            s = (-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])
            for v,m in a.items():
                u = list(v)
                for i,j in zip(col,p):
                    u[i] = v[j]
                b[tuple(u)] = s*m
        a = b
    return a

@lru_cache(None)
def reps(n):
    # Integral matrix coefficients U^T rho(g) U of the irreducibles.
    out = []
    for p in parts(n):
        v = tuple(i for i,r in enumerate(p) for _ in range(r))
        tabs = sorted(set(permutations(v)))
        idx = {t:i for i,t in enumerate(tabs)}
        u = [polytabloid(t) for t in standard(p)]
        A = np.array([[col.get(t,0) for col in u] for t in tabs],np.int32)
        B = np.array([[idx[tuple(t[j] for j in g)] for t in tabs]
                      for g in permutations(range(n))],np.int32)
        # Permuting by g sends basis vector t to t[g].
        R = A[B].transpose(0,2,1) @ A
        check(abs(R).max()<=factorial(n))
        out.append(R)
    check(sum(R.shape[1]**2 for R in out)==factorial(n))
    return out

def coefficients(k,l):
    return [np.einsum("pij,qab->pqiajb",R,T).reshape(
            len(R)*len(T),len(R[0])*len(T[0]),-1)
            for R in reps(k) for T in reps(l)]

def select(A):
    # Choose a candidate principal basis. Passing definiteness and total
    # dimension checks certify the choices, regardless of rounding.
    a = A.astype(float)
    v = []
    while np.max(a.diagonal())>1.e-6:
        i = int(np.argmax(a.diagonal()))
        v.append(i)
        a -= np.outer(a[:,i],a[:,i])/a[i,i]
        check(len(v)<=len(A))
    return np.array(v, np.int32)

def assemble(k,l,T,z,counts,shift):
    G = group(k,l)
    L = len(G)
    D = rows(k,l,G)
    F = coefficients(k,l)
    dim = np.zeros(len(F),np.int64)
    mult = 64*factorial(6)//(factorial(k)*factorial(l)*factorial(6-k-l))
    powers = (6**np.arange(6)).astype(np.int32)
    labels = np.empty(6**6,np.int32)
    labels[G@powers] = np.arange(L)
    P = labels[G[:,G]@powers]
    sub = []
    for h,v in D.items():
        a = np.array(h,dtype=np.int32)
        b = dim.copy()
        U = [select(Y[a].sum(0)) for Y in F]
        dim += len(v)*np.array(list(map(len,U)))
        W = np.array([w for w,_ in v],np.uint8)
        wt = np.array([c for _,c in v],np.int64)*(L//len(h))
        sub.append((a,W,wt,U,b))
    size = sum(L//len(h)*len(v) for h,v in D.items())
    check(size<=42699 and size==sum(d*len(Y[0]) for d,Y in zip(dim,F)), "dimension")
    out = [np.zeros((n,n),np.int64) for n in dim]
    for i,(a,W,w,U,b) in enumerate(sub):
        for j,(c,Z,v,V,d) in enumerate(sub[:i+1]):
            # Index the double cosets by their least elements.
            g = np.min(P[:,a],axis=1)
            g = np.min(g[P[c,:]],axis=0)
            r,m = np.unique(g,return_counts=True)
            J = np.ascontiguousarray(G[r])
            T.stdin.write(np.array([len(w),len(v),len(r)],np.int32).tobytes())
            for arr in (W,Z,J):
                T.stdin.write(arr.tobytes())
            T.stdin.flush()
            nc = np.frombuffer(T.stdout.read(4),dtype=np.int32)[0]
            ids = np.frombuffer(T.stdout.read(4*len(w)*len(v)*len(r)),dtype=np.int32)
            ids = ids.reshape(len(w)*len(v),len(r))
            check(nc<=len(z) and ids.min()>=0 and ids.max()<nc)
            occ = np.outer(w,v).reshape(-1,1)*m[None,:]
            check((occ%L==0).all())
            np.add.at(counts,ids,occ//L*mult*(1 if i==j else 2))
            values = z[ids].copy()
            if i==j:
                check(r[0]==0)
                values[np.arange(len(w))*(len(w)+1),0] -= shift
            # Sum matrix coefficients over a double coset.
            inv = np.searchsorted(r,g)
            for e,(p,q,Y,M) in enumerate(zip(U,V,F,out)):
                x,y = len(p),len(q)
                if not x*y:
                    continue
                A = np.zeros((len(r),x*y),np.int64)
                np.add.at(A,inv,Y[:,p[:,None],q].reshape(L,x*y))
                N = (values@A).reshape(len(w),len(v),x,y).transpose(
                    0,2,1,3).reshape(len(w)*x,len(v)*y)
                left = slice(b[e],b[e]+len(w)*x)
                right = slice(d[e],d[e]+len(v)*y)
                M[left,right] = N
                if i!=j:
                    M[right,left] = N.T
    return [M for M in out if len(M)]
