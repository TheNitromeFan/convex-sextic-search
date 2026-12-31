"""Exact verifier for the 32-variable even-parity sector."""
from pathlib import Path
import itertools as it
from math import factorial,prod
from fractions import Fraction
from collections import Counter
from tempfile import TemporaryDirectory
import subprocess,os,sys,ctypes as ct
import numpy as np
from product_verify import sex,check,C
root=Path(__file__).resolve().parent

def orbit(keys):
    check(keys.ndim==1 and keys.dtype==np.uint64 and len(keys)==32712)
    X=((keys[:,None]>>(np.arange(7,-1,-1,dtype=np.uint64)*5))&31).astype(int)
    b=((keys>>40)&31).astype(int)
    check((X==np.sort(X,axis=1)).all())
    check(((((X[:,:,None]>>np.arange(5))&1).sum(1)+((b[:,None]>>np.arange(5))&1))==5).all())
    V=[]
    powers=32**np.arange(7,-1,-1,dtype=np.int64)
    for u in it.permutations(range(4)):
        L=np.array([sum(((j>>p)&1)<<i for i,p in enumerate(u+(4,))) for j in range(32)],dtype=np.int64)
        for h in [0,b[:,None]]:
            V.append((L[b]<<40)+np.sort(L[X^h],axis=1)@powers)
    V=np.array(V,dtype=np.uint64)
    m=1+(np.diff(np.sort(V,axis=0),axis=0)!=0).sum(0)
    W=[int(d)*32*factorial(8)//prod(factorial(t) for t in Counter(v).values()) for d,v in zip(m,X)]
    check(sum(W)==252**5)
    return X,b,W,V

def numbers(X,b,sector):
    cols,cls=sex()
    code=np.full(64,-1,dtype=int)
    for j,v in enumerate(cols):
        i=sum(a<<h for h,a in enumerate(v))
        code[i]=code[63-i]=j
    check(max(map(abs,C))<10**10)
    def value(w):
        extra=[(sum(cols[i][j] for i in w)+int(j>=4)*sector)%2 for j in range(6)]
        if sum(extra)!=3:return 0
        return C[cls[tuple(sorted(w+(cols.index(tuple(extra)),)))]]
    Ctab=np.array([value(w) for w in it.product(range(10),repeat=5)],dtype=np.int64)
    totals=np.zeros(len(X),dtype=np.int64)
    for p,q in it.combinations(it.combinations(range(8),2),2):
        if len(set(p+q))!=4:continue
        j=np.flatnonzero((X[:,p[0]]+X[:,p[1]]==31)&(X[:,q[0]]+X[:,q[1]]==31))
        if len(j)==0:continue
        used=sorted(set(range(8))-set(p+q))
        M=np.column_stack((X[j][:,used],np.zeros(len(j),int),b[j]))
        T=code[((M[:,:,None]>>np.arange(5))&1).transpose(0,2,1)@(2**np.arange(6))]
        check(T.min()>=0)
        totals[j]+=Ctab[T@(10**np.arange(4,-1,-1))]
    radial=[]
    for y,t in zip(b,X):
        m=Counter(t)
        if y==31 and m==Counter(31-j for j in t):
            radial.append(prod(factorial(c) for j,c in m.items() if j<16))
        else:radial.append(0)
    return list(map(int,totals)),radial

def gram(L):
    d=len(L)
    check(L.dtype==np.int64 and 0<d<=1500 and L.shape==(d,d))
    check(L.min()>=-2**38 and L.max()<2**38)
    a,b=np.divmod(L,2**21)
    cross=a@b.T
    cross+=cross.T.copy()
    G=((a@a.T)<<16)+(cross>>5)+((((cross%32)<<21)+b@b.T)>>26)
    G.flat[::d+1]+=d
    return np.ascontiguousarray(G)


def verify():
    with TemporaryDirectory() as folder:
        libpath=Path(folder)/('align.dll' if os.name=='nt' else 'align.so')
        subprocess.run(['g++','-O3','-std=c++17','-shared',*(['-static-libstdc++','-static-libgcc'] if os.name=='nt' else ['-fPIC']),str(root/'parity.cpp'),'-o',str(libpath)],check=True)
        # Keep the library loaded through worker shutdown. The parent then removes the temporary files.
        subprocess.run([sys.executable,'-B','-O',str(Path(__file__).resolve()),str(libpath)],check=True)

def worker(libpath):
    for sector in range(2): verify_sector(libpath,sector)

def verify_sector(libpath,sector):
    lib=ct.CDLL(str(libpath))
    lib.setup.argtypes=[ct.c_int]*2+[ct.c_void_p]*2
    lib.expand.argtypes=[ct.c_int]*2+[ct.c_void_p]*5
    lib.finish.argtypes=[ct.c_void_p];lib.finish.restype=None
    def ptr(*x):
        check(all(a.flags.c_contiguous for a in x))
        return [a.ctypes.data for a in x]
    with np.load(root/('parity%d.npz'%sector),allow_pickle=False) as cert:
        X,b,m,V=orbit(cert['keys'])
        idx=np.tile(np.arange(len(X),dtype=np.int32),len(V))
        check(lib.setup(len(X),len(idx),*ptr(V,idx))==0)
        T,R=numbers(X,b,sector)
        check(sum(s*t for s,t in zip(m,R))==16**5*32*105)
        check(int(cert['sector'])==sector and 0<int(cert['blocks'])<1000)
        for j in range(int(cert['blocks'])):
            W,ip,ix,u,L=[np.ascontiguousarray(cert['b%d_'%j+s]) for s in ['W','ip','ix','u','L']]
            n=len(W);d=len(L)
            check(W.dtype==ip.dtype==ix.dtype==np.int32 and u.dtype==np.int64)
            check(0<n<5000 and W.shape==(n,5) and W.min()>=0 and W.max()<32)
            bit=((W[:,:,None]>>np.arange(5))&1).sum(1)
            check((bit==bit[0]).all())
            check(ip.shape==(d+1,) and ip[0]==0 and ip[-1]==len(ix) and (ip[:-1]<=ip[1:]).all())
            check(ix.ndim==1 and ix.shape==u.shape and ix.min()>=0 and ix.max()<n and len(ix)<10**7)
            G=gram(L)
            flag=lib.expand(n,d,*ptr(W,ip,ix,u,G))
            check(flag==0)
            if j%100==0:print('block',j,flush=True)
        out=np.zeros((len(X),2),dtype=np.uint64)
        lib.finish(*ptr(out))
    err=Fraction()
    for number,c,r,(lo,hi) in zip(m,T,R,out):
        val=int(lo)+(int(hi)<<64)
        if val>=2**127:val-=2**128
        target=number*(Fraction(c,840*10**12)-Fraction(10*r,3360*10**6))
        err+=(target-Fraction(val,2**114))**2/number
    print('residual',32*float(err)**0.5,flush=True)
    check(err*1024<Fraction(1,10**12))
    print('PASS parity direction sector',sector,'lower bound 9 millionths')

if __name__=='__main__':
    if len(sys.argv)==2:
        worker(Path(sys.argv[1]))
    else:
        verify()






