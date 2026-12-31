"""Recount the angle-dependent upper bound by ordering all three inner products directly."""
from verify_tilt import *
from collections import Counter
W,I,N=classes()
for mode in range(2):
    c=Counter()
    for a in product(range(4),repeat=6):
        keys=[]
        for h in a:
            p=h&1;q=h>>1
            keys.append(label((0,1,p,1-p,q,1-q)if not mode else (0,1,p,q,1-p,1-q)))
        c[I[tuple(sorted(keys))]]+=8
    for i,u in enumerate(W):
        check(c[i]==N[i]*target(u,Q(1-mode),Q(1),0))
    check(sum(c.values())==32768)
    print('radial arrays',mode,'occupied',len(c),sum(c.values()))
# Direct word total check of the conjugated pair counts in each class.
def col(i,j):
    return label((int(i==0),int(i==1),int(j!=0),int(j!=1),int(i==2),int(j!=2)))
c=Counter()
for k in range(7):
    for r in product(range(3),repeat=k):
        for s in product(range(3),repeat=k):
            key=tuple(sorted([col(i,j)for i,j in zip(r,s)]+[col(-1,-1)]*(6-k)))
            c[I[key]]+=64*factorial(6)//(factorial(k)*factorial(6-k))
check([c[i] for i in range(177)]==N)
print('PASS both radial expansions and monomial count',sum(c.values()))
