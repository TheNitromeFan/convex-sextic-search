"""64-variable torus-invariant sextic. Only the non-SOS claim is certified."""
from itertools import permutations, product
from math import factorial,prod
from collections import Counter
from data import C, Y

def check(flag):
    if not flag:
        raise ArithmeticError("failed check")

# Column labels identify complementary pairs of balanced 6-bit words.
COLS = sorted(v for v in product([0,1],repeat=6) if sum(v)==3 and v[0]==0)
def label(v):
    return COLS.index(tuple(1-a for a in v) if v[0] else tuple(v))

def orbits():
    from itertools import combinations_with_replacement
    actions=[[label([v[i] for i in p]) for v in COLS] for p in permutations(range(6))]
    index={}
    sizes=[]
    reps=[]
    for s in combinations_with_replacement(range(10),6):
        if s in index:continue
        H={tuple(sorted(a[j] for j in s)) for a in actions}
        size=0
        for u in H:
            check(u not in index)
            index[u]=len(reps)
            size+=64*720//prod(factorial(k) for k in Counter(u).values())
        reps.append(s)
        sizes.append(size)
    check(len(reps)==27 and len(index)==5005 and sum(sizes)==20**6)
    return reps,index,sizes

def pattern(i,j):
    return label([int(i==k) for k in range(3)]+[int(j!=k) for k in range(3)])

def representatives(k):
    # Canonical words under permutations of the three letters.
    def norm(w):
        names={}
        return tuple(names.setdefault(i,len(names)) for i in w)
    return sorted({norm(w) for w in product(range(3),repeat=k)})

def pd(A):
    check(all(a==list(b) for a,b in zip(A,zip(*A))))
    d=1
    for k in range(len(A)):
        p=A[k][k]
        check(p>0)
        for i in range(k+1,len(A)):
            for j in range(i,len(A)):
                q,r=divmod(p*A[i][j]-A[k][i]*A[k][j],d)
                check(r==0)
                A[i][j]=q
        d=p

def run():
    reps,index,sizes=orbits()
    check(len(C)==len(Y)==len(reps))
    code=[[pattern(i,j) for j in range(3)] for i in range(3)]
    orders=[]
    for k in range(7):
        R=representatives(k)
        tail=[pattern(-1,-1)]*(6-k)
        def value(a,b):
            s=tuple(sorted([code[i][j] for i,j in zip(a,b)]+tail))
            return Y[index[s]]
        A=[[value(a,b) for b in R] for a in R]
        pd(A)
        orders.append(len(A))
    print('Positive reduced block orders',orders)
    pair=sum(c*y*m for c,y,m in zip(C,Y,sizes))
    print('L(F) =',pair)
    check(pair<0)
    print('PASS  non-SOS only. Convexity remains unproved.')
if __name__=='__main__':run()

