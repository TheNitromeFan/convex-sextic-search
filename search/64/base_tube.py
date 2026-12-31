"""Check two extra central matrices and the rational base-tube estimates."""
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import json
from local64 import second,spd
from exact import check

def matrices(D,U,V,N,K,spd):
    a,b=U@U,V@V
    I=np.eye(64,dtype=object)
    A=a*I-np.outer(U,U)
    B=b*I-np.outer(V,V)
    # 10 (C(x_0) + y_0 y_0^T - 0.003 I).
    d=2*K*a*a*b
    H=1000*(b*D**4*N[64:,64:]+2*K*a*a*np.outer(V,V))-3*d*I
    spd(10*H,1000*d)
    # The projected mixed derivative at the unnormalized center.
    M=A@N[:64,64:]@B
    d=K*a*b
    H=np.block([[259*d*I,10000*M],[10000*M.T,259*d*I]])
    spd(H,10000*d)
    check(Q(259,10000)*Q(10000,9999)**2<Q(26,1000))
    print('PASS transverse eigenvalue and mixed derivative bounds',flush=True)

def constants():
    L=Q(-4120,10**6)
    U=Q(889863609913,6400000000000)
    b=Q(3282,10**7)
    h=Q(3,1000)
    err=Q(2,10**12)
    check(Q(32824538,10**11)-err>b)
    check(Q(26,1000)**2<(2*Q(132,10))**2*b*h)
    check(16*U<Q(273,10)**2*h)
    check(Q(328,10)*(Q(328,10)-Q(273,10))>Q(132,10)**2)
    check(Q(328,10)*(b+err)+err<33*b)
    check(U<21**2*b)
    r=Q(563,10000)
    check(Q(56,1000)**2<r**2/(1+r**2))
    check(33*r+42*r*r<2)
    print('PASS global base exclusion',flush=True)
    check(16*(U-L)*(h-L)<Q(426,10)**2*h*h)
    r=Q(211,10000)
    check(Q(21,1000)**2<r**2/(1+r**2))
    a=b*(1-5*r*r)
    d=h*(1-5*r*r-Q(426,10)*r)
    e=Q(13,1000)*r
    k=Q(37,10**6)
    check(a>k and (a-k)*(d-k)>e*e)
    loss=((U-L)/5-7*L)*r*r-L*r**4+err*(1+r)
    check(k-loss>Q(10,10**6)*(1+r*r)**2)
    print('PASS uniform base tube',float((k-loss)/(1+r*r)**2),flush=True)

def verify():
    D,raw=json.loads(Path(__file__).with_name('center.json').read_text())
    check(type(D)==int and D>0 and all(type(q)==int for row in raw for q in row))
    U,V=np.array(raw,object)
    check(U.shape==V.shape==(64,))
    a,b=U@U,V@V
    check(max(abs(c-D*D) for c in (a,b))*10000<D*D)
    N=second(U,V)
    K=30*10**12*D**4
    t=V@N[64:,64:]@V
    check(U@N[:64,64:]@V==4*t and U@N[:64,:64]@U==6*t)
    beta=Q(t,60*10**12*a*a*b)
    check(Q(32824538,10**11)<beta<Q(32824539,10**11))
    g=np.r_[a*b*(N[:64,64:]@V)-4*b*t*U,
            2*a*b*(N[64:,64:]@V)-2*a*t*V]
    check((g@g)*10**24<(2*a*b*D*K)**2)
    matrices(D,U,V,N,K,spd)
    constants()
if __name__=='__main__':verify()
