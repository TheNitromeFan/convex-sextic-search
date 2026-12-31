"""Exact constants for the two orbit tubes. Python standard library."""
from fractions import Fraction as Q
from math import prod

def check(flag):
    if not flag:raise ArithmeticError

U=Q(889863609913,6400000000000)
L=Q(-4120,10**6)
b=Q(3282453,10**10)
e=Q(3,10**8)
def radius(t):
    return (1+t*t)**2 if abs(t)<=1 else 4*(2+t*t)**3/27

def positive():
    r=Q(1,8)
    nodes=[Q(-12),Q(-8,5),Q(12,25),Q(8,3)]
    w=[(r/t)**3*prod((r-u)/(t-u) for u in nodes if u!=t) for t in nodes]
    for k in range(3,7):check(sum(v*t**k for v,t in zip(w,nodes))==r**k)
    a=1-sum(w)
    d=r*r-sum(v*t*t for v,t in zip(w,nodes))
    check(a>0 and d>0)
    h=b*a+sum(v*radius(t)*(L if v>0 else U) for v,t in zip(w,nodes))
    print('positive numerator',h,'normalized lower bound',float(h/radius(r)))
    check(h/radius(r)>Q(19,10**6))
    check((Q(124,1000)+e)**2<r*r/(1+r*r))

def exclusion():
    r=Q(24,100)
    check((Q(233,1000)+e)**2<r*r/(1+r*r))
    left=1+12/r**2
    right=32*U/b*r*r*(r*r+4)/(4-r*r)**2
    print('necessary left',float(left),'right',float(right))
    check(left>right)

if __name__=='__main__':
    positive()
    exclusion()
    print('PASS tube constants')
