"""Prime-index tests and all full-rank finite stabilizers of the six-bit sign cube."""
from itertools import product,combinations,combinations_with_replacement
from collections import Counter
from pathlib import Path
import json

def check(ok):
    if not ok:raise ArithmeticError('section check failed')

def labels(mask):
    return [j for j in range(32) if mask>>j&1]

C=tuple(tuple(1-2*(j>>i&1) for i in range(6)) for j in range(32))
L=tuple((1,)+tuple((v-1)//2 for v in w[:5]) for w in C)

def rank(mask):
    echelon=[]
    for j in labels(mask):
        v=L[j]
        for k,u in echelon:
            v=[u[k]*a-v[k]*b for a,b in zip(v,u)]
        if any(v):
            i=next(i for i,c in enumerate(v) if c)
            echelon.append((i,v))
    return len(echelon)

def det(B):
    A=list(map(list,B))
    d=sign=1
    for i in range(5):
        if not A[i][i]:
            j=next((k for k in range(i+1,6) if A[k][i]),None)
            if j is None:return 0
            sign=-sign
            A[i],A[j]=A[j],A[i]
        for j in range(i+1,6):
            for k in range(i+1,6):
                q,r=divmod(A[j][k]*A[i][i]-A[j][i]*A[i][k],d)
                check(r==0)
                A[j][k]=q
        d=A[i][i]
    return sign*A[5][5]

def bases(mask,index):
    for choice in combinations(labels(mask),6):
        B=[L[i] for i in choice]
        if abs(det(B))==index:return choice
    raise ArithmeticError('no determinant witness')

def coords(mask,basis):
    B=[L[i] for i in basis]
    D=det(B)
    Z={}
    for j in labels(mask):
        u=tuple(det(B[:i]+[L[j]]+B[i+1:])//D for i in range(6))
        check(tuple(sum(a*b for a,b in zip(u,w)) for w in zip(*B))==L[j])
        Z[j]=u
    return Z

def primes(p,Z):
    for i in range(6):
        for tail in product(range(p),repeat=5-i):
            n=(0,)*i+(1,)+tail
            yield sum(1<<j for j,v in Z.items() if sum(a*b for a,b in zip(n,v))%p==0)

def cuts(p):
    if p==2:
        yield (0,0,0,0,0,2),0
        for w in (2,4,6):
            n=(0,)*(6-w)+(1,)*w
            yield n,sum(1<<j for j,v in enumerate(C) if sum(v[6-w:])%4==0)
    else:
        for n in combinations_with_replacement(range(1+p//2),6):
            if not any(n) or n.count(2)>n.count(1):continue
            yield n,sum(1<<j for j,v in enumerate(C) if sum(a*b for a,b in zip(n,v))%p==0)

def sections_of(n,p):
    freq=[sum(a*b for a,b in zip(n,v)) for v in C]
    if p%2==0:
        check(not any(a%2 for a in freq))
        freq=[a//2 for a in freq]
    dims=[2*sum(min(t%p,-t%p)==r for t in freq) for r in range(1+p//2)]
    return sum(1<<j for j,v in enumerate(freq) if v%p==0),dims

def permute(j,i):
    if i<0:return j^1
    if ((j>>i)^(j>>(i+1)))&1:j^=3<<i
    return j if j<32 else j^63

GEN=tuple(tuple(1<<permute(j,i) for j in range(32)) for i in range(-1,5))
def orbit(m):
    seen={m}
    todo=[m]
    while todo:
        entries=labels(todo.pop())
        for g in GEN:
            t=sum(g[j] for j in entries)
            if t not in seen:seen.add(t);todo.append(t)
    return seen

def run():
    candidates=[];allcuts=set()
    for p in (2,3,5):
        seen=set()
        for n,m in cuts(p):
            images=orbit(m)
            seen.update(images)
            if m:candidates.append((p,n,m,rank(m),images))
        raw=list(primes(p,dict(enumerate(L))))
        check(len(raw)==(p**6-1)//(p-1) and set(raw)==seen)
        allcuts.update(seen)
    maximal=[]
    for m in sorted(allcuts,key=int.bit_count,reverse=True):
        if not any(m&h==m for h in maximal):maximal.append(m)
    top=set(maximal)
    print('Distinct prime cuts',len(allcuts),'maximal',len(top))
    records=[];cover={};parents=[]
    for p,n,m,r,images in candidates:
        if not (m in top and (p==2 or r==6)):continue
        name=str(p)+'-'+''.join(map(str,n))
        row=dict(type=name,labels=labels(m),rank=r,images=len(images))
        s,dims=sections_of(n,p)
        check(s==m and sum(dims)==64)
        row['sector_dimensions']=dims
        if r==6:
            indices=bases(m,p)
            row.update(index=p,basis=indices)
            parents.append((p,m,indices))
        records.append(row)
        for h in images:
            check(h in top and h not in cover)
            cover[h]=name
        print(name,len(images),row['labels'],'basis',row.get('basis'))
    check(set(cover)==top and len(top)==510 and len(records)==6)
    check(all(any(m&h==m for h in top) for m in allcuts))
    lower=[];seen=set()
    for p,m,basis in parents:
        Z=coords(m,basis)
        for q in (2,3):
            if p*q>6:continue
            for n in primes(q,Z):
                if n in seen or n.bit_count()<6 or rank(n)<6:continue
                images=orbit(n)
                check(not seen.intersection(images))
                seen.update(images)
                f=min(images)
                types=Counter(t for h,t in cover.items() if f&h==f)
                row=dict(index=p*q,labels=labels(f),basis=bases(f,p*q),images=len(images),contains=dict(types))
                lower.append(row)
    lower.sort(key=lambda r:(r['index'],r['labels']))
    print('Composite-index full-rank sections',len(seen),'in',len(lower),'orbits')
    expected=set()
    for order,normals in [(2,['111100','001111']),(4,['111122']),(4,['111113'])]:
        z=(1<<32)-1
        for n in normals:z&=sections_of(tuple(map(int,n)),order)[0]
        v=labels(min(orbit(z)))
        matching=[r for r in lower if r['labels']==v]
        check(len(matching)==1 and matching[0]['index']==4)
        expected.add(tuple(v))
        matching[0].update(generator_order=order,generator_normals=normals,generator_labels=labels(z))
    check(len(expected)==len(lower)==3 and len(seen)==332)
    for row in lower:print(row)
    return dict(maximal=records,composite=lower)

if __name__=='__main__':
    import sys
    path=Path(__file__).with_name('finite_sections.json')
    output=run()
    if '--write' in sys.argv:
        with path.open('w') as f:json.dump(output,f,indent=1)
    if path.exists():
        with path.open() as f:check(json.load(f)==json.loads(json.dumps(output)))
        print('PASS finite section data')
