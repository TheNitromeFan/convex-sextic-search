"""Prove F(x) > 0.017*10^12*||x||^6 for x != 0 by integer arithmetic."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import comb, prod, factorial, lcm
from collections import Counter
from pathlib import Path
import gzip, json
import numpy as np
from exact import check, orbits, COLS
from data import C

D=10**12
S=2**46
M=19143088889
COL8=[i for i in range(128) if bin(i).count("1")==4]
LAB=np.full(256,-1,dtype=int)
for i,j in enumerate(COL8):LAB[j]=LAB[255-j]=i
RANK=np.array([[comb(i+j,j+1) for i in range(35)] for j in range(6)],np.int32)
def encode(a):
    return RANK[np.arange(6),np.sort(a,axis=-1)].sum(axis=-1)

def lookup():
    perm=np.array(list(permutations(range(8))),dtype=np.int32)
    bits=(np.array(COL8)[:,None]>>np.arange(7,-1,-1))&1
    P=LAB[((bits[:,perm].transpose(1,0,2)) @ (1<<np.arange(7,-1,-1)))].astype(np.uint8)
    table=np.full(comb(40,6),-1,dtype=np.int32)
    k=0
    for i in range(len(table)):
        if table[i]>=0:continue
        a=i;u=[]
        for row in RANK[::-1]:
            b=int(np.searchsorted(row,a,side="right"))-1
            u.append(b)
            a-=int(row[b])
        check(a==0)
        idx=np.unique(encode(P[:,u]))
        check(idx[0]==i and (table[idx]<0).all())
        table[idx]=k
        k+=1
    check(k==310 and (table>=0).all())
    return table

def target(table):
    # Coefficients for ||x||^2 (F - M ||x||^6) / (32 D).
    _,index,_=orbits()
    ext=np.array([[LAB[sum(b<<(7-i) for i,b in enumerate(v+(a,1-a)))] for a in (0,1)] for v in COLS])
    bits=np.array(list(product(range(2),repeat=6)))
    out=[0]*310
    for s,j in index.items():
        mult=64*720//prod(factorial(t) for t in Counter(s).values())
        for row in table[encode(ext[np.array(s),bits])]:
            out[row]+=mult*C[j]
    # ||x||^8/32 = 32^-1 * (sum_j z_j z_(63-j)/2)^4.
    # Four complementary pairs, modulo column complements (2^6 choices).
    choices=[LAB[(i<<4)+15-i] for i in range(8)]
    u=np.array(list(product(choices,repeat=6)))
    for row in table[encode(u)]:
        out[row]-=8*M
    # Last coefficient is 64*64/(32*16) in denominator 64 D.
    return out,64*D

STATES=((6,10,12),(6,10,12),(8,4,2,1),(0,))
def expansion(table):
    with gzip.open(Path(__file__).with_name("positive.json.gz"),"rt") as f:
        records=json.load(f)
    result=np.zeros(310,dtype=object)
    count=0
    for b in records:
        t=b["t"]
        check(len(t)==6 and all(type(v) is int and 0<=v<4 for v in t))
        words=b["states"]
        check(all(len(a)==6 and all(type(i) is int and 0<=i<len(STATES[k]) for k,i in zip(t,a)) for a in words))
        A=np.array([[STATES[k][i] for k,i in zip(t,a)] for a in words])
        H=np.array(b["factor"],dtype=object)
        check(H.ndim==2 and H.shape[0]==len(words) and all(type(v) is int for v in H.flat))
        count+=H.size
        G=H@H.T
        i,j=np.tril_indices(len(A))
        coeff=G[i,j]*np.where(i==j,1,2).astype(object)
        for m in product(*[((0,1) if k<2 else (0,)) for k in t]):
            s=(-1)**sum(a for k,a in zip(t,m) if k==1)
            labels=LAB[16*A[i]+(A[j]^((1-np.array(m))*15))]
            ids=table[encode(labels)]
            np.add.at(result,ids,s*coeff)
    print("Gram records",len(records),"integer factor entries",count)
    return [int(x) for x in result],S**2

def verify():
    table=lookup()
    print("Octic orbits verified",310,flush=True)
    a,p=target(table)
    b,q=expansion(table)
    t=lcm(p,q)
    residual=Q(sum(abs(x*(t//p)-y*(t//q)) for x,y in zip(a,b)),t)
    lower=Q(M,D)-residual
    print("Residual l1 norm",residual)
    print("Certified lower bound for F/(10^12 ||x||^6)",lower)
    check(lower>Q(17,1000))
    print("PASS positive definite. No convexity conclusion.")
if __name__=="__main__":
    verify()

