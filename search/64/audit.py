"""Independent exact checks of the block decomposition and a negative control."""
from verify_slice import check, P, modes, six, grouped, target
from evaluate64 import evaluate
from itertools import product
from math import prod
from pathlib import Path
import json
import numpy as np
import restriction

def realvec(h, s=None):
    z=h+h[::-1]
    return [int(z[k])*(1 if s is None else int(s[i])) for i,k in enumerate(P[:32])]+[0]*32

def direct(x,y):
    # All imaginary components are zero in this cross-check.
    R,c=six()
    xx=np.array(x[:32]+x[31::-1],dtype=object)
    yy=np.array(y[:32]+y[31::-1],dtype=object)
    r=c.copy();s=np.zeros(len(R),dtype=object);t=s.copy()
    for j in range(6):
        u=xx[R[:,j]];v=yy[R[:,j]]
        t=t*u+s*v
        s=s*u+r*v
        r=r*u
    return int(t.sum())

def main():
    a=[1,2,-1,0,3,-3,2,4]
    b=[-2,1,3,1,0,4,-2,-3]
    x=realvec(a)
    h=0;ysum=[0]*64
    for flag in [(0,0),(0,1),(1,0),(1,1)]:
        s,_=modes(flag)
        y=realvec(b,s)
        ysum=[r+t for r,t in zip(ysum,y)]
        q=direct(x,y)
        h+=q
        if flag==(1,0):continue
        rows,keys,_=grouped(flag)
        f=target(flag,keys)
        A=a+a[::-1];B=b+b[::-1]
        score=0;size=0
        for mask in (0,3,12,15):
            for swap in range(1+(flag[0]==flag[1])):
                size+=1
                def act(i):
                    return ((i%4)*4+i//4 if swap else i)^mask
                for k,v in zip(keys,f):
                    u=[act((int(k)>>(4*j))&15) for j in range(8)]
                    score+=int(v)*B[u[0]]*B[u[1]]*prod(A[i] for i in u[2:])
        check(score==size*sum(v*v for v in x)*q,"compressed target mismatch")
    check(evaluate(x,ysum)[1]==2*h,"nonzero cross term")
    print("PASS raw target evaluation and cancellation of mixed terms on integer test data.")
    z=json.loads(Path(__file__).with_name('scalar.json').read_text())['Z']
    try:restriction.check_hessian([-v for v in z])
    except ArithmeticError as err:
        if str(err)!="separation":raise
    else:raise ArithmeticError("reversed sign escaped detection")
    print("PASS rejected sign reversal in the restricted Hessian separator.")
if __name__=="__main__":
    main()

