"""Check F(X) > (9/1000) ||X||^6 for X nonzero, using exact integers.
The Gram factors and determinant identities come from positive.json.gz.
This program makes no convexity test.
"""
from __future__ import annotations
import argparse, ctypes, gzip, hashlib, itertools, json, math, os, subprocess, sys, time
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path


import numpy as np
from operators import PP, PI, UNITS, SIZES, clean, sign
import non81

FACTOR_DENOMINATOR=2**40
IDENTITY_DENOMINATOR=2**48
INT64_MAX=2**63-1

def require(condition,message):
    if not condition:raise RuntimeError(message)

def local_audit():
    """Check the local PSD factor identities as actual 81 by 81 matrices."""
    coords=np.array(list(itertools.product(range(3),repeat=4)),np.int64)
    labels=np.concatenate((np.broadcast_to(coords[:,None,:],(81,81,4)),np.broadcast_to(coords[None,:,:],(81,81,4))),axis=2)
    op=np.array([np.logical_and.reduce([labels[:,:,a]==labels[:,:,b] for a,b in p]).astype(np.int64) for p in PP])
    denominators=[];records=[]
    for t,g00 in enumerate((9,3,3,2,1)):
        d=math.lcm(*(c.denominator for row in UNITS[t] for u in row for c in u.values()))
        denominators.append(d);matrices=[]
        for row in UNITS[t]:
            rr=[]
            for u in row:
                coeff=[int(c*d) for c in u.values()]
                require(sum(abs(c) for c in coeff)<=INT64_MAX,'Local matrix overflow bound failed.')
                M=np.zeros((81,81),np.int64)
                for (p,_),c in zip(u.items(),coeff):M+=c*op[p]
                rr.append(M)
            matrices.append(rr)
        for r in range(SIZES[t]):
            for s in range(SIZES[t]):
                A=matrices[r][0];B=matrices[0][s];M=matrices[r][s]
                require(np.array_equal(M.T,matrices[s][r]),'Local adjoint identity failed.')
                require(81*int(np.max(abs(A)))*int(np.max(abs(B)))<=INT64_MAX,'Local product overflow bound failed.')
                require(g00*d*int(np.max(abs(M)))<=INT64_MAX,'Local right-side overflow bound failed.')
                require(np.array_equal(A@B,g00*d*M),'Local PSD factorization failed.')
        records.append({'type':t,'g00':g00,'pairs_checked':SIZES[t]**2})
    return denominators,records

class IntegerEngine:
    def __init__(self,backend,compiler):
        self.backend=backend;self.lib=None
        if backend=='cpp':
            root=Path(__file__).resolve().parent;build=root/'.build';build.mkdir(exist_ok=True)
            path=build/('exact_engine.dll' if os.name=='nt' else 'exact_engine.so')
            command=[compiler,'-O3','-std=c++17','-shared']
            if os.name!='nt':command.append('-fPIC')
            else:command.append('-static')
            subprocess.run(command+['-o',str(path),str(root/'exact_engine.cpp')],check=True)
            self.lib=ctypes.CDLL(str(path))
            self.p16=ctypes.POINTER(ctypes.c_int16);self.p32=ctypes.POINTER(ctypes.c_int32);self.p64=ctypes.POINTER(ctypes.c_int64)
            self.lib.build_orbit_lookup.argtypes=[self.p16,self.p32,self.p32];self.lib.build_orbit_lookup.restype=ctypes.c_int
            self.lib.contract4_integer.argtypes=[self.p16,self.p32,self.p32,self.p64,self.p64]
    def orbits(self):
        gens=[]
        for a,b in zip(range(7),range(1,8)):
            p=list(range(8));p[a],p[b]=p[b],p[a]
            gens.append([PI[clean((p[u],p[v]) for u,v in matching)] for matching in PP])
        gens=np.array(gens,np.int32);lookup=np.full(105**4,-1,np.int16)
        if self.lib:
            reps=np.empty((6000,4),np.int32)
            n=self.lib.build_orbit_lookup(lookup.ctypes.data_as(self.p16),gens.ctypes.data_as(self.p32),reps.ctypes.data_as(self.p32))
            require(0<n<6000,'Orbit builder failed.');reps=reps[:n]
        else:
            def code(p):return ((p[0]*105+p[1])*105+p[2])*105+p[3]
            reps=[];gg=gens.tolist()
            for p in itertools.combinations_with_replacement(range(105),4):
                cp=code(p)
                if lookup[cp]>=0:continue
                i=len(reps);require(i<32767,'Orbit label overflow.');reps.append(p);queue=[p];lookup[cp]=i
                for q in queue:
                    for g in gg:
                        r=tuple(sorted(g[t] for t in q));cr=code(r)
                        if lookup[cr]<0:lookup[cr]=i;queue.append(r)
            reps=np.array(reps,np.int32)
        require(len(reps)==299,'Unexpected number of exact contraction orbits.')
        self.lookup=lookup;self.nv=len(reps)
        self.lengths=np.zeros(4,np.int32);self.ids=np.zeros((4,105),np.int32);self.weights=np.zeros((4,105),np.int64)
        return reps
    def index(self,p):
        a,b,c,d=sorted(p);k=int(self.lookup[((a*105+b)*105+c)*105+d])
        require(k>=0,'Unassigned contraction orbit.');return k
    def contract(self,local):
        bound=math.prod(sum(abs(int(v)) for v in w) for ids,w in local)
        require(bound<=INT64_MAX,'Contraction integer overflow bound failed.')
        out=np.zeros(self.nv,np.int64)
        if self.lib:
            for j,(ids,w) in enumerate(local):
                n=len(ids);self.lengths[j]=n;self.ids[j,:n]=ids;self.weights[j,:n]=w
            self.lib.contract4_integer(self.lookup.ctypes.data_as(self.p16),self.lengths.ctypes.data_as(self.p32),self.ids.ctypes.data_as(self.p32),self.weights.ctypes.data_as(self.p64),out.ctypes.data_as(self.p64))
        else:
            lengths=[len(ids) for ids,w in local];total=math.prod(lengths)
            for start in range(0,total,65536):
                ix=np.arange(start,min(start+65536,total),dtype=np.int64);p=np.empty((len(ix),4),np.int32);v=np.ones(len(ix),np.int64)
                for j in range(3,-1,-1):
                    digit=ix%lengths[j];ix//=lengths[j];p[:,j]=local[j][0][digit];v*=local[j][1][digit]
                p.sort(axis=1);codes=((p[:,0]*105+p[:,1])*105+p[:,2])*105+p[:,3];indices=self.lookup[codes]
                require(np.all(indices>=0),'Missing orbit during contraction.');np.add.at(out,indices,v)
        return out,bound

def sos_coefficients(cert,engine,denominators):
    localD=math.lcm(*denominators)**4;D=localD*FACTOR_DENOMINATOR**2;result=np.zeros(engine.nv,dtype=object)
    units={}
    for t in range(5):
        for r in range(SIZES[t]):
            for s in range(SIZES[t]):
                u=UNITS[t][r][s];units[t,r,s]=(np.array(list(u),np.int32),np.array([int(c*denominators[t]) for c in u.values()],np.int64))
    seen=set();max_bound=0;factor_entries=0
    for k,block in enumerate(cert['gram_blocks']):
        typ=tuple(block['type']);require(typ==tuple(sorted(typ)) and all(type(t) is int and 0<=t<5 for t in typ) and len(typ)==4,'Invalid type.')
        require(typ not in seen,'Duplicate Gram group.');seen.add(typ)
        states=block['states'];require(all(len(st)==4 and all(type(r) is int and 0<=r<SIZES[t] for r,t in zip(st,typ)) for st in states),'Invalid raw state.')
        H=np.array(block['factor'],dtype=object)
        require(H.ndim==2 and H.shape[0]==len(states) and H.shape[1]>0 and all(type(v) is int for v in H.flat),'Invalid integer factor.')
        require(int(block['factor_denominator'])==FACTOR_DENOMINATOR,'Wrong factor denominator.')
        factor_entries+=H.size;Q=H@H.T;fac=localD//math.prod(denominators[t] for t in typ)
        for r in range(len(states)):
            for s in range(r,len(states)):
                q=int(Q[r,s])*(1 if r==s else 2)*fac
                if not q:continue
                row,bound=engine.contract([units[t,states[r][j],states[s][j]] for j,t in enumerate(typ)])
                max_bound=max(max_bound,bound);nz=np.flatnonzero(row);result[nz]+=row[nz].astype(object)*q
        if k%10==0 or k==69:print('Exact Gram groups checked:',k+1,flush=True)
    require(seen==set(itertools.combinations_with_replacement(range(5),4)),'Gram group inventory mismatch.')
    return [int(v) for v in result],D,max_bound,int(factor_entries)


def target_coefficients(engine):
    m=[PI[clean(tuple(a)+((6,7),))] for a in non81.M]
    target=[0]*engine.nv
    for c,rep in zip(non81.COEFFICIENTS,non81.orbits()[0]):
        target[engine.index([m[i] for i in rep])]+=c
    return target,non81.DENOMINATOR,engine.index([m[0]]*4)

def identity_row(w,engine):
    left=tuple(w['left']);require(len(left)==4 and len(set(left))==4 and all(type(i) is int and 0<=i<8 for i in left),'Bad determinant left slots.')
    right=tuple(i for i in range(8) if i not in left);others=w['other_pairings']
    require(len(others)==3 and all(type(i) is int and 0<=i<105 for i in others),'Bad determinant other pairings.')
    row=defaultdict(int)
    for perm in itertools.permutations(range(4)):
        p=PI[clean((left[i],right[perm[i]]) for i in range(4))];row[engine.index((p,*others))]+=sign(perm)
    return row.items()

def run(args):
    path=Path(__file__).with_name('positive.json.gz')
    with gzip.open(path,'rt') as fp:cert=json.load(fp)
    den,local=local_audit()
    print('Local operator identities checked for all 5 families.',flush=True)
    engine=IntegerEngine(args.backend,args.compiler)
    reps=engine.orbits()
    print('Eight-slot orbits:',len(reps),flush=True)
    sn,sd,max_bound,entries=sos_coefficients(cert,engine,den)
    tn,td,ni=target_coefficients(engine)
    margin=F(cert['margin'],10**12)
    D=math.lcm(sd,td,margin.denominator,IDENTITY_DENOMINATOR)
    residual=[a*(D//td)-b*(D//sd) for a,b in zip(tn,sn)]
    residual[ni]-=margin.numerator*(D//margin.denominator)
    for w in cert['zero_identities']:
        z=int(w['numerator'])*(D//IDENTITY_DENOMINATOR)
        for i,c in identity_row(w,engine):residual[i]-=z*c
    error=F(sum(abs(x) for x in residual),D)
    lower=margin-error
    print('Gram factor entries:',entries,'determinants:',len(cert['zero_identities']))
    print('Maximum integer contraction bound:',max_bound)
    print('Margin:',margin,'residual l1 norm:',error)
    print('Certified lower bound:',lower)
    require(lower>F(9,1000),'The exact error consumes the margin.')
    print('PASS: F >= (9/1000) ||X||^6. Convexity is untested here.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend',choices=['numpy','cpp'],default='numpy')
    parser.add_argument('--compiler',default='g++')
    run(parser.parse_args())

