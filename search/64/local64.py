"""Verify existence of a genuine nearby minimum modulo the six rotations.

No optimization assumptions. Uses only NumPy and the published 64-variable
coefficient and sextic inventory routines. Run in this folder.
"""
import json
from pathlib import Path
from fractions import Fraction
from itertools import combinations
import numpy as np
from evaluate64 import terms, coords
from exact import check,C,pd

def second(U,V):
    # Compute K_h, h=0,1,2, by expanding the four undifferentiated slots.
    # Entries are complex integers. The two derivative slots are unordered
    # here, then both orientations are added in the real-coordinate step.
    X,Y = coords(U),coords(V)
    four = {}
    for a in range(64):
        ar,ai = X[a]
        br,bi = Y[a]
        for b in range(a,64):
            cr,ci = X[b]
            dr,di = Y[b]
            four[a,b] = (ar*cr-ai*ci, ar*ci+ai*cr,
                         ar*dr-ai*di+br*cr-bi*ci, ar*di+ai*dr+br*ci+bi*cr,
                         br*dr-bi*di, br*di+bi*dr)
    M = [[[0]*6 for _ in range(64)] for _ in range(64)]
    split = [(i,j,*(k for k in range(6) if k!=i and k!=j)) for i,j in combinations(range(6),2)]
    count=0
    for w,m,i in terms():
        count+=m
        coeff=m*C[i]
        for p,q,a,b,c,d in split:
            r,s,u,v,h,k=four[w[a],w[b]]
            R,S,U,V,H,K=four[w[c],w[d]]
            o=M[w[p]][w[q]]
            o[0]+=coeff*(r*R-s*S)
            o[1]+=coeff*(r*S+s*R)
            o[2]+=coeff*(r*U-s*V+u*R-v*S)
            o[3]+=coeff*(r*V+s*U+u*S+v*R)
            o[4]+=coeff*(r*H-s*K+u*U-v*V+h*R-k*S)
            o[5]+=coeff*(r*K+s*H+u*V+v*U+h*S+k*R)
    check(count==20**6)
    out=[]
    for h in range(3):
        A=np.zeros((64,64),object)
        for i in range(64):
            a,e = (i,1) if i<32 else (63-i,-1)
            for j in range(i,64):
                b,f = (j,1) if j<32 else (63-j,-1)
                u,v = M[i][j][2*h:2*h+2]
                A[a,b]+=u
                A[a+32,b+32]-=u*e*f
                A[a+32,b]-=v*e
                A[a,b+32]-=v*f
        out.append(A+A.T)
    W,L,Z=out
    return 2*np.block([[Z,L],[L,W]])

def spd(H,d):
    # H/d positive definite by rigorously bounding an integer Gram residual.
    check(d>0 and np.array_equal(H,H.T))
    n=len(H)
    L=np.linalg.cholesky(np.asarray(H/d,dtype=float)-.0001*np.eye(n))
    k=2**37
    A=np.rint(k*L).astype(np.int64).astype(object)
    R=k*k*H-d*(A@A.T)
    check(np.all(2*R.diagonal()>abs(R).sum(axis=1)))

def verify():
    D,raw=json.loads(Path(__file__).with_name('center.json').read_text())
    check(type(D)==int and D>0 and all(type(q)==int for row in raw for q in row))
    U,V=np.array(raw,object)
    check(U.shape==V.shape==(64,))
    a,b=U@U,V@V
    check(max(abs(c-D*D) for c in (a,b))*10000<D*D and 8*max(a,b)<16*D*D)
    check(729*8*max(map(abs,C))<40*10**12)
    N=second(U,V)
    K=30*10**12*D**4
    t=V@N[64:,64:]@V
    check(U@N[:64,64:]@V==4*t)
    check(U@N[:64,:64]@U==6*t)
    beta=Fraction(t,60*10**12*a*a*b)
    print('Central normalized curvature',beta,float(beta),flush=True)
    check(Fraction(32824538,10**11)<beta<Fraction(32824539,10**11))
    # Gradient of B-beta R, with denominator 2 a b D K.
    g=np.r_[a*b*(N[:64,64:]@V)-4*b*t*U,
            2*a*b*(N[64:,64:]@V)-2*a*t*V]
    gd=2*a*b*D*K
    check((g@g)*10**24<gd**2)
    # Normals to the affine slice.
    Z=np.zeros((8,128),object)
    Z[0,:64],Z[1,64:]=U,V
    for j in range(6):
        bits=np.array([(-1)**((k>>j)&1) for k in range(32)],object)
        Z[j+2]=np.r_[-bits*U[32:],bits*U[:32],-bits*V[32:],bits*V[:32]]
    pd((10**5*(Z@Z.T)-D**2*np.eye(8,dtype=object)).tolist())
    # Restricted Hessian of B-beta R plus the normal Gram, minus 1/1000 I.
    T=a*b*N-t*np.diag(np.array([2*b]*64+[a]*64,object))
    h=a*b*K
    H=1000*(D**2*T+h*(Z.T@Z))-h*D**2*np.eye(128,dtype=object)
    spd(H,1000*D**2*h)
    print('PASS local minimum on the slice within radius 1e-8')

if __name__=='__main__':verify()
