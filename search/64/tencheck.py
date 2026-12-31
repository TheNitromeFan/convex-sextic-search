"""Check rational Gram matrices of a bidegree (8,2) form by permutation symmetry."""
import os
for env in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[env]="1"
from pathlib import Path
import sys, subprocess, tempfile, time, gzip, math
from itertools import combinations,product
from fractions import Fraction as Q
import numpy as np

ROOT=Path(__file__).resolve().parent
O=ROOT/'obstruction'
sys.path.insert(0,str(O))
from blocks import group, rows, coefficients, select, check, factorial
from exact import C,orbits,COLS
from verify import positive

def target(ids,counts):
    n=len(ids)
    check(len(np.unique(ids))==n==114937)
    t=ids[:,None]>>(9*np.arange(6))&511
    a=t[:,:,None]>>np.array([0,1,2,3,4,5,6,7,9,8])&1
    check(np.all(a.sum(2)==5))
    _,index,nums=orbits()
    check(max(map(abs,C))<10**10)
    coef=np.zeros((10,)*6,np.int64)
    for w,i in index.items():coef[w]=C[i]
    B=np.full(64,-1,np.int64)
    for i,v in enumerate(COLS):
        j=sum(b<<k for k,b in enumerate(v))
        B[j]=B[63-j]=i
    H=np.zeros(n,np.int64)
    R=np.zeros(n,np.int64)
    labels=a.transpose(0,2,1)@(1<<np.arange(6))
    def ways(u):
        b,c,d,e=map(lambda i:labels[:,i],u)
        return ((b+c==63)&(d+e==63)).astype(np.int64)+((b+d==63)&(c+e==63))+((b+e==63)&(c+d==63))
    for u in combinations(range(8),4):
        w=ways(u)
        I=np.flatnonzero(w)
        if not len(I):continue
        v=tuple(i for i in range(8) if i not in u)
        cols=B[a[I][:,:,v+(8,9)]@(1<<np.arange(6))]
        check(cols.min()>=0)
        H[I]+=w[I]*coef[tuple(np.sort(cols,axis=1).T)]
        R+=w*ways(v)*(labels[:,8]+labels[:,9]==63)
    check(sum(int(c)*int(r) for c,r in zip(counts,R))==32**5*70*288)
    check(sum(int(c)*int(h) for c,h in zip(counts,H))==32**2*70*12*sum(p*q for p,q in zip(nums,C)))
    return H,R

def residual(ids,counts,acc,scale,rho,base=1):
    H,R=target(ids,counts)
    c=base*Q(1,70*12*10**12)
    d=rho/(70*288)
    L=math.lcm(c.denominator,d.denominator,scale)
    cc,dd,b=int(c*L),int(d*L),L//scale
    val=0
    for n,h,r,f in zip(counts,H,R,acc):
        n=int(n)
        diff=n*(cc*int(h)+dd*int(r))-b*int(f)
        val+=(diff**2+n-1)//n
    return Q(32**2*val,L**2)

def assemble(k,l,T,fp,counts,acc):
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
            check(nc<=len(counts) and ids.min()>=0 and ids.max()<nc)
            occ = np.outer(w,v).reshape(-1,1)*m[None,:]
            check((occ%L==0).all())
            factor=occ//L*mult*(1 if i==j else 2)
            np.add.at(counts,ids,factor)
            values=np.frombuffer(fp.read(8*ids.size),dtype='<i8').reshape(ids.shape)
            check(values.min()>=-2*10**12 and values.max()<=2*10**12)
            if i==j:
                inv=np.searchsorted(r,g[np.argmin(P[r],axis=1)])
                check(np.array_equal(values,values.reshape(len(w),len(w),-1).transpose(1,0,2)[:,:,inv].reshape(values.shape)))
            np.add.at(acc,ids,factor.astype(object)*values.astype(object))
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


def verify(file,scale,rho,goal,base):
    counts=np.zeros(114937,dtype=np.int64)
    acc=np.zeros(len(counts),dtype=object)
    n=0
    start=time.perf_counter()
    loader=gzip.open if file.endswith('.gz') else open
    with tempfile.TemporaryDirectory() as tmp,loader(file,'rb') as fp:
        f=str(Path(tmp)/("canonical.exe" if os.name=="nt" else "canonical"))
        flags=["-static"] if os.name=="nt" else []
        subprocess.run(["g++","-O3","-std=c++17",*flags,str(O/"canonical.cpp"),"-o",f],check=True)
        with subprocess.Popen([f],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as T:
            for k in range(7):
                for l in range(7-k):
                    blocks=assemble(k,l,T,fp,counts,acc)
                    for M in blocks:positive(M)
                    n+=len(blocks)
                    print(k,l,len(blocks),max(map(len,blocks)),round(time.perf_counter()-start,2),flush=True)
            T.stdin.write(bytes(12))
            T.stdin.close()
            ids=np.frombuffer(T.stdout.read(),dtype=np.uint64)
            check(T.wait()==0 and len(ids)==len(counts))
        check(fp.read(1)==b'')
    check(counts.min()>0 and sum(map(int,counts))==252**6 and n==130)
    print('All Gram blocks pass',n,flush=True)
    error=residual(ids.astype(np.int64),counts,acc,scale,rho,base)
    print('squared residual',error,'upper error',float(error)**.5,flush=True)
    check(goal>rho and error<(goal-rho)**2)
    print('PASS',base,'times B is greater than',-goal)

if __name__=='__main__':
    verify(sys.argv[1],2**int(sys.argv[2]),Q(sys.argv[3]),Q(sys.argv[4]),int(sys.argv[5]))

