"""Numerical counterexample search, never a proof of convexity.
Requires NumPy, SciPy and g++ (MinGW on Windows).
Usage: python probe.py 180 --seed 127
"""
import argparse
import ctypes
from itertools import permutations
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from scipy.optimize import minimize
from exact import check, orbits, label
from data import C

def ptr(a):
    return a.ctypes.data_as(ctypes.c_void_p)

def compile_and_run():
    with tempfile.TemporaryDirectory() as t:
        lib = Path(t).resolve()/'kernel.dll'
        flags = ['-static'] if sys.platform == 'win32' else ['-fPIC']
        subprocess.run(['g++', '-O3', '-std=c++17', '-shared', *flags,
                        str(Path(__file__).with_name('tc.cpp')), '-o', str(lib)], check=True)
        # Let the child process exit before the temporary library is removed.
        subprocess.run([sys.executable, str(Path(__file__).resolve()), *sys.argv[1:],
                        '--lib',str(lib)],check=True)

class Kernel:
    def __init__(self,h):
        self.h = h
        _,index,sizes = orbits()
        keys = np.array(list(index))
        vals = np.array(list(index.values()),dtype=np.int16)
        Y = np.full((10,)*6,-1,dtype=np.int16)
        for p in permutations(range(6)):
            Y[tuple(keys[:,p].T)] = vals
        check(np.all(Y>=0))
        patterns = np.full(64,-1,dtype=np.int32)
        for i in range(64):
            bits = [(i>>k)&1 for k in range(6)]
            if sum(bits)==3:
                patterns[i]=label(bits)
        counts = np.zeros(27,dtype=np.int64)
        n = h.init(ptr(Y),ptr(patterns),ptr(counts))
        check(n==50304 and counts.tolist()==sizes)
        self.weights = np.array(C,dtype=float)*counts/1e12

    def fun(self,z):
        a = z.reshape(2,64)
        s = np.linalg.norm(a,axis=1,keepdims=True)
        u = np.ascontiguousarray(a/s)
        g = np.zeros_like(u)
        self.h.calc(ptr(u),ptr(self.weights),None,ptr(g))
        e = (u*g).sum(axis=1,keepdims=True)
        value = e[0,0]/4
        check(abs(value-e[1,0]/2)<1e-10)
        # The objective has bidegree (4,2) before unit normalization.
        return value,((g-e*u)/s).ravel()

    def validate(self):
        rng = np.random.default_rng(7571)
        z,d = rng.normal(size=(2,128))
        val,g = self.fun(z)
        e = 1e-5
        diff = (self.fun(z+e*d)[0]-self.fun(z-e*d)[0])/(2*e)
        check(abs(g@d-diff)<1e-8)
        # At x = y = e_0 there are 20 balanced ordered words, all of type 0.
        z = np.zeros(128)
        z[0] = z[64] = 1
        check(abs(self.fun(z)[0]-30*20*C[0]/(48*1e12))<1e-12)

def search(K,N,seed):
    rng = np.random.default_rng(seed)
    best = float('inf')
    for i in range(N):
        start = rng.normal(size=128)
        if i%4==0:
            k = (i//4)%6
            sel = rng.choice(32,1<<k,replace=False)
            sel2 = sel^rng.integers(32)
            keep = np.zeros(128)
            keep[sel] = keep[sel+32] = keep[sel2+64] = keep[sel2+96] = 1
            start *= keep
        if i%4==1:
            start[32:64] = start[96:] = 0
        if i%4==2:
            q = rng.integers(1,6)
            k = rng.integers(0,1<<q)
            ix = np.arange(64) % 2**q
            start[:64][ix!=k] = 0
            start[64:][ix!=rng.integers(0,1<<q)] = 0
        res = minimize(K.fun,start,method='L-BFGS-B',jac=True,
                       options={'maxiter':180,'ftol':1e-14,'gtol':1e-10})
        u = res.x.reshape(2,64)
        u /= np.linalg.norm(u,axis=1,keepdims=True)
        val = K.fun(u)[0]
        if val<best:
            best = val
            print('start',i,'new minimum',best,flush=True)
            if val<0:
                print('Possible convexity counterexample. Please recheck exactly.')
                print('x,y =',u.tolist())
                return
    print('Smallest sampled D^2 F(x)[y,y] / (48 * 10^12) =',best)
    print('Convexity remains unproved.')

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('count',type=int,nargs='?',default=20)
    ap.add_argument('--seed',type=int,default=127)
    ap.add_argument('--lib',type=Path,help=argparse.SUPPRESS)
    args = ap.parse_args()
    if args.lib is None:
        compile_and_run()
    else:
        kernel = ctypes.CDLL(str(args.lib))
        kernel.init.argtypes = [ctypes.c_void_p]*3
        kernel.calc.argtypes = [ctypes.c_void_p]*4
        kernel.calc.restype = None
        K = Kernel(kernel)
        K.validate()
        search(K,args.count,args.seed)
