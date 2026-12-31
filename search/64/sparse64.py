"""Exact curvature check for base points with at most three nonzero complex coordinates."""
from itertools import combinations_with_replacement, permutations, product, combinations
from collections import Counter
from math import factorial,prod
from exact import orbits,check,COLS
from data import C

def canonical(w):
    def counts(u):
        cc=[0]*4
        a,b,c=u
        for j in range(6):
            cc[((a^b)>>j&1)*2+((a^c)>>j&1)]+=1
        return tuple(cc)
    return min(counts(u) for u in permutations(w))
def base():
    reps={}
    for w in combinations(range(32),3):
        reps.setdefault(canonical(w),w)
    return list(reps.values())
def labels(t):
    return tuple((t>>j)&1 for j in range(6))
def codes(v):
    z=sum(x<<i for i,x in enumerate(v))
    return z^63 if z&1 else z
COLMAP={codes(v):j for j,v in enumerate(COLS)}
_,O,_=orbits()
def matrix(freq):
    # K_{ij}(a,b,c) for D^2F/30 - margin * ||x||^4 ||y||^2
    K={}
    rows=list(freq)+[63-i for i in freq]
    for h in combinations_with_replacement(range(6),4):
        alpha=tuple(h.count(i)+h.count(i+3) for i in range(3))
        mult=24//prod(factorial(t) for t in Counter(h).values())
        col=[sum(((rows[i]>>j)&1)<<l for l,i in enumerate(h)) for j in range(6)]
        need=[3-bin(b).count("1") for b in col]
        if min(need)<0 or max(need)>2:continue
        for u in product(*[range(max(0,n-1),min(1,n)+1) for n in need]):
            v=[n-a for n,a in zip(need,u)]
            i=sum(a<<j for j,a in enumerate(u))
            j=sum(a<<k for k,a in enumerate(v))
            x=min(i,63-i);y=min(j,63-j)
            if x>y:continue
            labs=[c+16*a+32*b for c,a,b in zip(col,u,v)]
            r=tuple(sorted(COLMAP[b^63 if b&1 else b] for b in labs))
            weight=C[O[r]]*mult
            for l,k,d in [(x,y,1),(32+x,32+y,1 if (i>=32)!=(j>=32) else -1)]:
                f=K.setdefault((l,k),Counter())
                f[alpha]+=d*weight
    for i in range(64):
        for j,k in product(range(3),repeat=2):
            K[i,i][tuple((j,k).count(t)*2 for t in range(3))]-=MARGIN
    return K
def split(K):
    todo=set(range(64))
    while todo:
        group=[min(todo)]
        todo.remove(group[0])
        for a in group:
            for b in sorted(todo):
                if any(K.get(tuple(sorted((a,b))),{}).values()):
                    todo.remove(b);group.append(b)
        yield sorted(group)
MARGIN=100000000

def mul(p,q):
    h=Counter()
    for (a,b,c),x in p.items():
        for (d,e,f),y in q.items():
            h[a+d,b+e,c+f]+=x*y
    return {a:b for a,b in h.items() if b}
def det(K,g):
    d=Counter()
    for p in permutations(g):
        s=(-1)**sum(b<a for j,a in enumerate(p) for b in p[j+1:])
        term={(0,0,0):s}
        for a,b in zip(g,p):
            term=mul(term,K.get(tuple(sorted((a,b))),{}))
        d.update(term)
    return {a:b for a,b in d.items() if b}
def run():
    degrees=Counter()
    for f in base():
        K=matrix(f)
        for g in split(K):
            for n in range(1,len(g)+1):
                H=det(K,g[:n])
                check(all(all(k%2==0 for k in a) for a in H))
                for i in range(80):
                    if min(H.values())>0:break
                    H=mul(H,{(2,0,0):1,(0,2,0):1,(0,0,2):1})
                check(min(H.values())>0)
                check(all(tuple((4*n+2*i if j==k else 0) for j in range(3)) in H for k in range(3)))
                degrees[i]+=1
    print('Base classes',len(base()),'leading minors by added power',dict(degrees))
    print('PASS D^2F/30 >=',MARGIN,'* ||x||^4 ||y||^2 for support at most 3 complex coordinates, all y.')
if __name__=='__main__':
    run()

