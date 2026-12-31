"""Verify the sharp scalar minimum with exact arithmetic and no SDP solver."""
import numpy as np
from itertools import product
from pathlib import Path
import gzip, json
from fractions import Fraction
from exact import C, check, orbits
import verify_positive as vp
from verify_positive import STATES, LAB, encode
M=22975962415

def simple_records(records):
    tab={tuple(b['t']):b for b in records}
    for signs in [(),(0,),(1,),(0,0),(0,1),(1,1)]:
        if not signs:
            key=(2,2,2,3,3,3)
            words=[[0,0,0,0,0,0],[0,0,1,0,0,0],[0,1,2,0,0,0]]
        elif len(signs)==1:
            key=signs+(2,2,3,3,3)
            words=[[0,0,3,0,0,0]]
        else:
            key=signs+(2,2,3,3)
            words=[[0,0,0,0,0,0]]
        r=tab[key]
        check(np.array_equal(r['N'],np.eye(len(r['states']),dtype=int)))
        check(all(w in r['states'] for w in words))
    r=tab[(2,2,3,3,3,3)]
    check(r['states']==[[0]*6,[0,1,0,0,0,0]] and r['N']==[[-1],[1]])
    _,idx,_=orbits()
    for n in range(3):
        # n free bits, 6-n tied bits, 2^n independent equal coordinates.
        v=sum(2**(n+1)*C[idx[tuple(sorted(cols[:-1]+(cols[-1],)*(6-n)))]]
              for cols in product(range(10),repeat=n+1))
        val=Fraction(v,2**(3*n))
        check(val==M if n==2 else val>M)
        print('Free bits',n,'F',val)
    print('PASS equality cases')

def positive(Y,D):
    # The numerical proposal is checked with Python integers.
    L=np.linalg.cholesky(np.array(Y,float)/D-1.e-9*np.eye(len(Y)))
    s=2**48
    W=[[round(float(a)*s) for a in row] for row in L]
    for i,row in enumerate(Y):
        margin=0
        for j,v in enumerate(row):
            h=s*s*v-D*sum(W[i][k]*W[j][k] for k in range(min(i,j)+1))
            margin+=h if i==j else -abs(h)
        check(margin>0)

def verify():
    _,index,_=orbits()
    # Four high bits tied together, two low bits free, z = 1/2 on the support.
    # Each of the three columns has two choices of orientation.
    value=sum(8*C[index[tuple(sorted([a,b,c,c,c,c]))]]
              for a,b,c in product(range(10),repeat=3))
    check(value==64*M)
    print('Attained value',Fraction(M,vp.D),flush=True)
    vp.M=M
    table=vp.lookup()
    target,den=vp.target(table)
    sums=np.zeros(310,dtype=object)
    with gzip.open(Path(__file__).with_name('minimum.json.gz'),'rt') as f:
        D,records=json.load(f)
    check(type(D) is int and D>0)
    count=0
    for rec in records:
        t=rec['t']
        check(len(t)==6 and all(type(v) is int and 0<=v<4 for v in t))
        words=rec['states']
        check(all(len(a)==6 and all(type(i) is int and 0<=i<len(STATES[k]) for k,i in zip(t,a)) for a in words))
        A=np.array([[STATES[k][i] for k,i in zip(t,a)] for a in words])
        N=np.array(rec['N'],dtype=object)
        Y=rec['Y']
        check(N.shape==(len(A),len(Y)) and all(type(a) is int for a in N.flat))
        check(len(Y)>0 and all(len(a)==len(Y) and all(type(u) is int for u in a) for a in Y))
        check(all(tuple(row)==col for row,col in zip(Y,zip(*Y))))
        positive(Y,D)
        count+=len(Y)
        G=N@np.array(Y,dtype=object)@N.T
        i,j=np.tril_indices(len(A))
        coeff=G[i,j]*np.where(i==j,1,2).astype(object)
        for m in product(*[((0,1) if k<2 else (0,)) for k in t]):
            sign=(-1)**sum(a for k,a in zip(t,m) if k==1)
            labels=LAB[16*A[i]+(A[j]^((1-np.array(m))*15))]
            check((labels>=0).all() and (labels<35).all())
            np.add.at(sums,table[encode(labels)],sign*coeff)
    check(len(target)==310 and all(type(x) is int and int(t)*D==x*den for t,x in zip(target,sums)))
    print('Positive matrices',len(records),'sum of orders',count,'denominator',D)
    print('Exact equality in all 310 octic classes')
    print('PASS sharp scalar minimum',Fraction(M,vp.D))
    simple_records(records)
if __name__=='__main__':verify()
