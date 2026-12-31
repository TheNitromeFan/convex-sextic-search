"""Exact one-row exchange lemma for six-dimensional signs. Standard library only."""
from itertools import combinations_with_replacement, product
from math import gcd, comb

def check(ok):
    if not ok:
        raise ArithmeticError("sign exchange check failed")

def rank(rows):
    """Rational rank by denominator-free elimination."""
    a=list(map(list,rows))
    r=0
    for j in range(7):
        k=next((i for i in range(r,len(a)) if a[i][j]),None)
        if k is None:continue
        a[k],a[r]=a[r],a[k]
        for i in range(r+1,len(a)):
            if a[i][j]:
                a[i]=[a[r][j]*x-a[i][j]*y for x,y in zip(a[i],a[r])]
        r+=1
    return r

def verify():
    vectors=[(1,)+w for w in product((1,-1),repeat=6)]
    all_count=primitive_count=0
    accepted=[]
    for n in combinations_with_replacement(range(7),7):
        all_count+=1
        if gcd(*n)!=1:continue
        primitive_count+=1
        orthogonal=[v for v in vectors if sum(a*b for a,b in zip(n,v))==0]
        d=rank(orthogonal)
        check(d<=6)
        if d==6:
            check(n.count(1)>=2)
            accepted.append(''.join(map(str,n)))
    check(all_count==comb(13,7) and len(accepted)==21)
    print('Sorted tuples',all_count,'primitive',primitive_count,'rank six',len(accepted))
    print(' '.join(accepted))
    print('PASS every primitive normal has at least two unit entries')

if __name__=='__main__':
    verify()
