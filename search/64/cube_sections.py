"""Exact linear sections of the six-dimensional sign cube. Standard library only."""
from collections import Counter, deque
from itertools import combinations_with_replacement, permutations, product
from math import gcd, comb
from pathlib import Path
import json

def check(ok):
    if not ok:raise ArithmeticError("cube incidence mismatch")

V=tuple(tuple(1-2*((j>>i)&1) for i in range(6)) for j in range(32))
ALL=(1<<32)-1
def members(m):
    while m:
        b=m&-m
        yield b.bit_length()-1
        m-=b

def rank(rows):
    echelon=[]
    for v in rows:
        for i,w in echelon:
            if v[i]:
                v=[w[i]*a-v[i]*b for a,b in zip(v,w)]
        if any(v):
            i=next(j for j,a in enumerate(v) if a)
            echelon.append((i,v))
    return len(echelon)

def section(n):
    a,b,c,d,e,f=n
    return sum(1<<j for j,(p,q,r,s,t,u) in enumerate(V) if a*p+b*q+c*r+d*s+e*t+f*u==0)

def image(j,k):
    if k<0:return j^1
    if ((j>>k)^(j>>(k+1)))&1:j^=3<<k
    return j if j<32 else j^63

GENERATORS=[[1<<image(j,k) for j in range(32)] for k in range(-1,5)]
def orbit(mask):
    group={mask}
    todo=[mask]
    while todo:
        m=todo.pop()
        r=list(members(m))
        for g in GENERATORS:
            a=sum(g[i] for i in r)
            if a not in group:
                group.add(a);todo.append(a)
    return group

def hyperplanes():
    types={}
    masks={}
    for n in combinations_with_replacement(range(4),6):
        if gcd(*n)!=1:continue
        h=section(n)
        if rank(V[j] for j in members(h))!=5:continue
        name=''.join(map(str,n))
        cls={}
        for a in sorted(set(permutations(n))):
            nz=[i for i,v in enumerate(a) if v]
            for signs in product((1,-1),repeat=len(nz)-1):
                v=list(a)
                for j,s in zip(nz[1:],signs):v[j]*=s
                m=section(v)
                check(m not in masks)
                masks[m]=name
                cls[m]=tuple(v)
        check(set(cls)==orbit(h))
        types[name]=cls
    return types,masks

def classify(masks):
    # Intersect representatives with every hyperplane. No choice of embedding is lost.
    rep={ALL:ALL}
    size={ALL:1}
    depth={ALL:0}
    todo=deque([ALL])
    while todo:
        m=todo.popleft()
        for h in masks:
            f=m&h
            if f in rep:continue
            images=orbit(f);u=min(images)
            check(not any(g in rep for g in images))
            rep.update(dict.fromkeys(images,u))
            size[u]=len(images)
            depth[u]=1+depth[m]
            todo.append(u)
    return rep,size,depth

def normals(rep,size):
    # Minimal max coefficient, then lexicographically first, up to signs and permutations.
    first={}
    top=0
    while len(first)<len(size)-1:
        top+=1
        for v in combinations_with_replacement(range(top+1),5):
            n=v+(top,)
            if gcd(*n)==1:first.setdefault(rep[section(n)],n)
    return first

def verify_rank_counts(rep):
    # Independently recover the orbit list by enumerating generating subsets.
    # Use a fixed vertex and the action of all flips to simplify the count.
    from itertools import combinations
    seen=set()
    for r in range(1,6):
        for tail in combinations(range(1,32),r-1):
            nodes=(0,)+tail
            rows=[V[j] for j in nodes]
            # Intersect rational nullspace equations of the chosen vertex matrix.
            piv=[]
            for i in range(6):
                k=len(piv)
                j=next((l for l in range(k,r) if rows[l][i]),None)
                if j is None:continue
                rows[k],rows[j]=rows[j],rows[k]
                piv.append(i)
                for l in range(k+1,r):
                    if rows[l][i]:
                        rows[l]=[x*rows[k][i]-y*rows[l][i] for x,y in zip(rows[l],rows[k])]
            if len(piv)!=r:continue
            mask=ALL
            for i in range(6):
                if i in piv:continue
                n=[int(s==i) for s in range(6)]
                for j in range(r-1,-1,-1):
                    c=piv[j]
                    dot=sum(a*b for a,b in zip(n,rows[j]))
                    n=[a*rows[j][c] for a in n]
                    n[c]=-dot
                mask&=section(n)
            check(all(mask>>j&1 for j in nodes))
            seen.add(rep[mask])
    check(seen==set(rep.values())-{0,ALL})

def classify_sections():
    types,masks=hyperplanes()
    rep,size,depth=classify(masks)
    first=normals(rep,size)
    records=[]
    for canonical,n in first.items():
        mask=section(n)
        entries=list(members(mask))
        r=rank(V[i] for i in entries)
        contain={};examples={}
        allnorm=[]
        for name,H in types.items():
            normals_here=[v for h,v in H.items() if h&mask==mask]
            contain[name]=len(normals_here)
            if normals_here:examples[name]=normals_here[0]
            allnorm.extend(normals_here)
        check(rank(allnorm)==6-r and depth[canonical]<=6-r)
        check(all(int(j in entries)==int(rank([V[i] for i in entries]+[V[j]])==r) for j in range(32)))
        records.append(dict(rank=r,pairs=len(entries),orbit=size[canonical],depth=depth[canonical],
                            normal=n,labels=entries,contains=contain,examples=examples))
    records.sort(key=lambda a:(-a['rank'],-a['pairs'],a['normal']))
    for i,row in enumerate(records):row['id']=i+1
    idmap={rep[section(row['normal'])]:row['id'] for row in records}
    paircounts=Counter()
    # For the first hyperplane use transitivity within its type. Distinct pairs
    # of the same type occur twice among the resulting ordered pairs.
    for u,v in combinations_with_replacement(types,2):
        h=next(iter(types[u]))
        for k in types[v]:
            if k!=h:
                paircounts[idmap[rep[h&k]],u,v]+=len(types[u])
        if u==v:
            for j in idmap.values():
                if (j,u,v) in paircounts:
                    check(paircounts[j,u,v]%2==0)
                    paircounts[j,u,v]//=2
    for row in records:
        pairs={u+' + '+v:k//row['orbit'] for (j,u,v),k in sorted(paircounts.items()) if j==row['id']}
        row['pair_intersections']=pairs
        check(all(k%row['orbit']==0 for (j,u,v),k in paircounts.items() if j==row['id']))
    check(sum(r['orbit']*sum(r['pair_intersections'].values()) for r in records)==comb(len(masks),2))
    check(sum(r['orbit'] for r in records)==len(rep)-1)
    check(len(masks)==3254 and len(rep)==12364 and len(records)==25)
    check(all(a['depth']==2 for a in records if a['rank']<5))
    check(all(a['contains']['000011'] or a['contains']['001111'] for a in records if a['rank']<5))
    check(all(a['contains']['000011']>=2 for a in records if a['rank']<4))
    check([a['id'] for a in records if a['rank']<5 and all(k[:6]==k[-6:] for k in a['pair_intersections'])]==[8])
    print('hyperplanes',len(masks),'proper sections',len(rep)-1,'orbits',len(records))
    print('rank, orbit count, actual count')
    for r in range(5,-1,-1):
        print(r,sum(a['rank']==r for a in records),sum(a['orbit'] for a in records if a['rank']==r))
    print('ID rank pairs orbit depth  minimal-normal  incidence vector')
    print('incidence order',*types)
    for a in records:
        print(a['id'],a['rank'],a['pairs'],a['orbit'],a['depth'],','.join(map(str,a['normal'])),*a['contains'].values())
    return records,rep

if __name__=='__main__':
    import sys
    path=Path(__file__).with_name('cube_sections.json')
    records,rep=classify_sections()
    if '--write' in sys.argv:
        with path.open('w') as fp:json.dump(records,fp,indent=1)
    if path.exists():
        with path.open() as fp:check(json.load(fp)==json.loads(json.dumps(records)))
        print('PASS incidence archive')
    if '--independent' in sys.argv:
        verify_rank_counts(rep)
        print('PASS independent generation check')
