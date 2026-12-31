"""Evaluate F and D^2 F(x)[y,y] exactly for integer x, y (standard library).
A complex integer is stored as (real, imaginary). No compiled extension needed.
"""
from collections import Counter
from math import factorial, prod
from data import C
from exact import check
from sparse64 import O, COLMAP

def terms():
    def walk(a,h):
        k=len(a)
        if k==5:
            j=sum((3-n)<<b for b,n in enumerate(h))
            if j<a[-1]:return
            rows=a+(j,)
            cols=[]
            for b in range(6):
                w=sum(((r>>b)&1)<<i for i,r in enumerate(rows))
                cols.append(COLMAP[w^63 if w&1 else w])
            i=O[tuple(sorted(cols))]
            yield rows,720//prod(factorial(t) for t in Counter(rows).values()),i
            return
        ban=sum(1<<b for b,n in enumerate(h) if n==3)
        need=sum(1<<b for b,n in enumerate(h) if n==k-3)
        for r in range(a[-1] if a else 0,64 if a else 32):
            if (r&ban) or (r&need)!=need:continue
            yield from walk(a+(r,),tuple(v+((r>>b)&1) for b,v in enumerate(h)))
    yield from walk((),(0,)*6)

def coords(x):
    v=[int(a) for a in x]
    check(len(v)==64 and all(a==b for a,b in zip(v,x)))
    return list(zip(v[:32],v[32:]))+[(v[i],-v[i+32]) for i in reversed(range(32))]

def mul(x,y):
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c
def add(x,y):
    return x[0]+y[0],x[1]+y[1]

def evaluate(x,y):
    X,Y=coords(x),coords(y)
    p=q=(0,0)
    count=0
    for rows,m,i in terms():
        count+=m
        r=(m*C[i],0)
        s=t=(0,0)
        for j in rows:
            t=add(mul(t,X[j]),mul(s,Y[j]))
            s=add(mul(s,X[j]),mul(r,Y[j]))
            r=mul(r,X[j])
        p=add(p,r);q=add(q,t)
    check(count==20**6 and p[1]==q[1]==0)
    return p[0],2*q[0]

if __name__=="__main__":
    from sparse64 import matrix,MARGIN
    x=[0]*64
    x[0],x[1],x[6]=1,-2,3
    y=[(7*i*i+13*i+4)%17-8 for i in range(64)]
    K=matrix((0,1,6))
    def value(v):
        a=0
        for (i,j),terms0 in K.items():
            for (r,s,t),w in terms0.items():
                a+=w*x[0]**r*x[1]**s*x[6]**t*v[i]*v[j]*(1 if i==j else 2)
        return a+MARGIN*sum(b*b for b in x)**2*sum(b*b for b in v)
    f,h=evaluate(x,y)
    check(f==value(x) and h==30*value(y))
    print('PASS exact sparse cross-check. F =',f,'D^2 F =',h)

