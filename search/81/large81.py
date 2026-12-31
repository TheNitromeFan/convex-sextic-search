"""Exact SOS check for Hessians based at a family with three vector parameters.

Requires Python 3.9+ and non81.py in the same directory. No SDP software
or external libraries are needed to check the integer Gram certificate.
This does not prove convexity outside the stated family and its orbit.
"""
import json
from itertools import product, permutations, combinations_with_replacement
from functools import lru_cache
from collections import Counter
from math import factorial,prod,lcm,gcd
from fractions import Fraction
from pathlib import Path

from non81 import orbits, M, COEFFICIENTS,DENOMINATOR,positive,require

MARGIN=8308

WORDS=list(product(range(3),repeat=4))
WID={t:i for i,t in enumerate(WORDS)}
DEG2=list(combinations_with_replacement(range(6),2))
DEG4=list(combinations_with_replacement(range(6),4))

def family():
    yield (0,0,0,0),0,1
    for j in (1,2):
        for p in sorted(set(permutations((0,j,j)))):
            for k in range(j+1):
                yield p+(k,),j*(j+1)//2+k,1

def table():
    # Return the integer matrices of D h_(F - MARGIN*R/10^9) for D given below.
    reps,ids=orbits()
    sizes=Counter(ids.values())
    scale=lcm(*sizes.values())
    require(DENOMINATOR%10**9==0 and DENOMINATOR>0,"positive denominator")
    coefficients=list(COEFFICIENTS)
    coefficients[0]-=MARGIN*(DENOMINATOR//10**9)
    weights=[coefficients[i]*(scale//sizes[i])*5 for i in range(len(reps))]
    @lru_cache(None)
    def weight(q):
        return sum(weights[ids[u]] for u in product(*q))
    @lru_cache(None)
    def finish(first):
        # All possible last two (direction) indices and compatible matchings.
        values=[]
        for y in range(3):
            for z in range(3):
                w=first+(y,z)
                ok=tuple(h for h,m in enumerate(M) if all(w[i]==w[j] for i,j in m))
                if ok:
                    values.append((y,z,ok))
        return values
    H={}
    # Symmetry of the six slots permits a multinomial count for the first four.
    for batch in combinations_with_replacement(family(),4):
        words,letters,signs=zip(*batch)
        mult=prod(signs)*factorial(4)//prod(factorial(n) for n in Counter(words).values())
        d=tuple(sorted(letters))
        for out in product(*(finish(w) for w in zip(*words))):
            p,q,r=zip(*out)
            i,j=WID[p],WID[q]
            k=d,i,j
            # Order the mode signatures only for caching, by mode symmetry.
            H[k]=H.get(k,0)+mult*weight(tuple(sorted(r)))
    require(all(v==H[d,j,i] for (d,i,j),v in H.items()),"Hessian symmetry")
    return H,scale*DENOMINATOR

def connected(n,pairs):
    parent=list(range(n))
    def root(i):
        while i!=parent[i]:
            i=parent[i]
        return i
    for i,j in pairs:
        parent[root(i)]=root(j)
    blocks={}
    for i in range(n):
        blocks.setdefault(root(i),[]).append(i)
    return list(blocks.values())


def orthogonal_basis():
    # Integer Gram-Schmidt within orbits of permutations of the first three axes.
    basis=[]
    for i,j,k,l in WORDS:
        if i>j or j>k:
            continue
        group=sorted(set(permutations((i,j,k))))
        ids=[WID[p+(l,)] for p in group]
        n=len(ids)
        columns=[[1]*n]
        if n==6:
            columns.append([(-1)**int((p>q)+(p>r)+(q>r)) for p,q,r in group])
        for s in [1,-1]:
            for x,y,z in group:
                columns.append([int(p==(x,y,z))+s*int(p==(y,x,z)) for p in group])
        done=[]
        for u in columns:
            for v in done:
                d=sum(a*a for a in v)
                e=sum(a*b for a,b in zip(u,v))
                u=[d*a-e*b for a,b in zip(u,v)]
                g=gcd(*u)
                if g:
                    u=[a//g for a in u]
            if any(u):
                done.append(u)
                basis.append({i:a for i,a in zip(ids,u) if a})
    require(len(basis)==81 and all(basis) and all(sum(a*v.get(i,0) for i,a in u.items())==0
               for j,u in enumerate(basis) for v in basis[:j]),"basis")
    return basis

def blocks(H):
    basis=orthogonal_basis()
    C={}
    for i,u in enumerate(basis):
        for j,v in enumerate(basis):
            for d in DEG4:
                t=sum(a*b*H.get((d,p,q),0) for p,a in u.items() for q,b in v.items())
                if t:
                    C[d,i,j]=t
    groups=connected(81,[(i,j) for d,i,j in C])
    require(all(any(i in b and j in b for b in groups) for d,i,j in C),"cross term")
    return basis,groups,C


def terms(block):
    Z=[(i,q) for i in block for q in DEG2]
    clauses={}
    for s,(i,p) in enumerate(Z):
        for t,(j,q) in enumerate(Z[:s+1]):
            # Distinct direction coordinates have factor two on BOTH sides.
            key=tuple(sorted(p+q)),i,j
            clauses.setdefault(key,[]).append((s,t,1 if s==t or i!=j else 2))
    require(set(clauses)=={(d,i,j) for i in block for j in block if i>=j
                          for d in DEG4},"missing coefficient")
    return len(Z),clauses

def check_one(gram,block,C):
    n,clauses=terms(block)
    require(len(gram)==n*(n+1)//2 and all(type(z)==int for z in gram),"Gram size or type")
    G=[[0]*n for _ in range(n)]
    values=iter(gram)
    for i in range(n):
        for j in range(i+1):
            G[i][j]=G[j][i]=next(values)
    for key,eq in clauses.items():
        require(sum(G[s][t]*w for s,t,w in eq)==2*C.get(key,0),"coefficient identity")
    groups=connected(n,[(i,j) for i,row in enumerate(G) for j,v in enumerate(row) if v])
    pos={i:k for k,g in enumerate(groups) for i in g}
    require(all(pos[i]==pos[j] or G[i][j]==0 for i in range(n) for j in range(n)),"split")
    for group in groups:
        positive([[G[i][j] for j in group] for i in group])


    return [len(g) for g in groups]

def ratio_bound(H,D):
    def vector(arg):
        w=[0]*81
        for word,k,s in family():
            w[WID[word]]=s*arg[k]
        return w
    abc=(833339,-190441,121065,-190441,-121065,0)
    x=vector(abc)
    y=vector((-456570,-296934,209175,-296934,-209175,0))
    xx=sum(a*a for a in x)
    yy=sum(a*a for a in y)
    xy=sum(a*b for a,b in zip(x,y))
    radial=xx*(xx*yy+4*xy*xy)
    h=sum(v*y[i]*y[j]*prod(abc[k] for k in d) for (d,i,j),v in H.items())
    ratio=Fraction(MARGIN,10**9)+Fraction(h,D*radial)
    require(Fraction(MARGIN,10**9)<ratio<Fraction(83080751,10**13),"ratio")
    print("Upper bound on the minimum from a single pair =",ratio)

def check():
    H,D=table()
    basis,groups,C=blocks(H)
    certificate=Path(__file__).with_name("large_gram.json")
    grams=json.loads(certificate.read_text(encoding="ascii"))
    require(len(grams)==len(groups)==13,"block count")
    sizes=[]
    for b,g in zip(groups,grams):
        sizes.extend(check_one(g,b,C))
    print("Positive definite Gram blocks by order =",dict(Counter(sizes)))
    print("PASS  h_F(V(A,B,C),Y) >= 8308/10^9 h_R(V(A,B,C),Y) for all vectors A,B,C and all tensors Y.")
    ratio_bound(H,D)
    print("Convexity away from this family and its symmetry orbit remains unverified.")

if __name__=="__main__":
    check()



