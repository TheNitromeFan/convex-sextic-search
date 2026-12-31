"""Exact verification of two scalar inequalities for the opposite bit sectors."""
from itertools import product, permutations, combinations_with_replacement
from collections import Counter
from math import factorial,prod
import numpy as np
from fractions import Fraction
from pathlib import Path
import json,gzip
from product_verify import sex,check

def atlas():
    cols,original=sex()
    rho=np.array(list(permutations(range(6))))
    table=np.array(cols)[:,rho].transpose(1,0,2)
    flip=table[:,:,0]
    def index(v):return cols.index(tuple(int(u)^int(v[0]) for u in v))
    perm=np.array([[index(v) for v in row] for row in table])
    label={};tag=[];mon=[]
    for s in combinations_with_replacement(range(10),4):
        for b,c,e in product(range(10),range(10),range(2)):
            key=s+(b,c,e)
            if key in label:continue
            ix=len(tag)
            ct=sum(u^v^e for u,v in zip(cols[b],cols[c]))
            check(ct in (0,2,4,6))
            tag.append(ct//2)
            mon.append(original[tuple(sorted(s+(b,c)))])
            orbit=np.column_stack((np.sort(perm[:,s],axis=1),perm[:,b],perm[:,c],flip[:,b]^flip[:,c]^e))
            for t in np.unique(orbit,axis=0):
                t=tuple(map(int,t))
                check(t not in label)
                label[t]=ix
    check(len(label)==143000 and len(tag)==316)
    return index,label,tag,mon

def triples(k):
    def canonical(w):
        names={}
        return tuple(names.setdefault(v,len(names)) for v in w)
    return sorted({canonical(w) for w in product(range(3),repeat=k)})

def verify():
    col,label,tag,mon=atlas()
    from data import C
    def letter(i,j):
        return col([int(i==k) for k in range(3)]+[int(j!=k) for k in range(3)])
    g=letter(-1,-1)
    with gzip.open(Path(__file__).with_name("transport.json.gz"),"rt") as f:
        certificates=json.load(f)
    check(len(certificates)==2 and all(len(M)==40 for M in certificates))
    tables=[[0]*316 for _ in certificates]
    total=[0]*316
    radial=[0]*316
    for step,(k,e,f,h) in enumerate(product(range(5),range(2),range(2),range(2))):
        word=triples(k+e+f)
        n=len(word)
        rows=[]
        for M in certificates:
            L=np.array(M[step],dtype=object)
            check(L.shape==(n,n) and all(type(u)==int for u in L.flat))
            rows.append(L@L.T)
        def mult(w):
            return 6//factorial(3-len(set(w)))
        from math import comb
        for i,w in enumerate(word):
            for j in range(i+1):
                z=word[j]
                s=tuple(sorted([g]*(4-k)+[letter(a,b) for a,b in zip(w[:k],z[:k])]))
                b=letter(w[k],z[k]) if e else g
                c=letter(w[k+e],z[k+e]) if f else g
                sign=h^int(e and w[k]==0)^int(f and w[k+e]==0)
                ix=label[s+(b,c,sign)]
                copies=2 if i!=j else 1
                size=32*comb(4,k)*mult(w)*mult(z)*copies
                total[ix]+=size
                for a,R in zip(tables,rows):
                    a[ix]+=copies*int(R[i,j])
    check(sum(total)==20**6 and min(total)>0)
    digits=[col([0,p,q,1,1-p,1-q]) for p,q in product(range(2),repeat=2)]
    for w in product(digits,repeat=6):
        for e in [0,1]:
            radial[label[tuple(sorted(w[:4]))+w[4:]+(e,)]]+=32
    check(sum(radial)==64**3)
    for (k,l),M in zip([(5,5),(2,6)],tables):
        err=Fraction()
        for i,t in enumerate(tag):
            H=Fraction(C[mon[i]]*total[i]*[75,-k,-l,75][t],75*10**12)
            R=Fraction(478*radial[i],8*10**6)
            err+=abs(H-R-Fraction(M[i],2**88))
        print("weights",k,l,"over 5, residual",float(err))
        check(err<Fraction(1,10**6))
    print("PASS two scalar inequalities, margin 477 millionths")
if __name__=="__main__":
    verify()

