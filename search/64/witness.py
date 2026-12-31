"""Evaluate one pair exactly via the ordered sextic formula."""
from fractions import Fraction as F
from evaluate64 import evaluate
P=[4*(i&7).bit_count()+(i>>3).bit_count() for i in range(64)]
def check(test,msg):
    if not test:raise ArithmeticError(msg)
a=[(-2607175,344194),(577813,240726),(155024,-834473),(-7748907,-1771472),
   (607272,151777),(-578745,-1457649),(-347056,-26049),(-98219,843048)]
b=[(-3446827,-3492968),(832470,272033),(486792,-1560281),(163244,37319),
   (863749,144721),(-1488212,1911981),(-517709,-38857),(4506,1634450)]

def vector(h):
    v=h+[(r,-s) for r,s in reversed(h)]
    return [v[i][j] for j in range(2) for i in P[:32]]

if __name__=="__main__":
    x,y=vector(a),vector(b)
    f,h=evaluate(x,y)
    q=F(h,30*10**12*sum(z*z for z in x)**2*sum(z*z for z in y))
    print('Exact quotient',q)
    print('Approximation',float(q))
    check(F(32824538,10**11)<q<F(32824539,10**11),"unexpected quotient")
    print("PASS upper bound for both restricted and unrestricted minima")

