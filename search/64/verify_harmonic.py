"""Check scalar comparisons and polynomial identities in HARMONIC.md."""
from fractions import Fraction as Q
from math import comb
from itertools import product

def check(v):
    if not v:raise ArithmeticError('identity mismatch')

def coefficients():
    # Each odd column lists the imaginary coefficient, each even column the real one.
    expected=[
        [1,0,3,0,3,0,1],
        [1,-2,1,-4,-1,-2,-1],
        [1,-4,-5,0,-5,4,1],
        [1,-6,-15,20,15,-6,-1],
    ]
    for j in range(4):
        for r in range(7):
            v=sum(comb(3+j,k)*comb(3-j,r-k)*(-1)**(k+r//2)
                  for k in range(min(3+j,r)+1))
            check(v==expected[j][r])
    # A degree-two polynomial in the cosine is determined by three values.
    for k,c in [(4,Q(5,3)),(6,Q(5))]:
        for s in [-1,0,1]:
            g=c+s
            D=36*g*g-6*g*k*k*s-5*k*k*(1-s*s)
            check(D==(20*(1-s)**2 if k==4 else 720*(1-s)))

def scalar():
    L=Q(19143088889,10**12)-Q(1566449169705715320021813384258253,
                             1208925819614629174706176000000000000)
    U=Q(889863609913,6400000000000)
    c=Q(866,1000)
    check(4*c*c<3)
    for h,t in [(Q(17,1000),Q(389,1000)),(Q(17847,10**6),Q(381,1000))]:
        check(L>h and h*(1+c*t)**3>U*(1-c*t)**3)

def H(S,t):
    # Normalized Hessian on a binary restriction at (1,t).
    return [sum(comb(4,k)*S[j+k]*t**k for k in range(5)) for j in range(3)]

def stationary():
    # Turn a monomial into its coefficient pair modulo t²-3.
    # The identities below are linear in a,b,c,e,m and degree at most 4 in d.
    for d in map(Q,range(5)):
        for i in range(5):
            a,b,c,e,m=[int(i==j) for j in range(5)]
            S=[a,m*d,m,m*d,c,e,b]
            val=[Q(0),Q(0)]
            for k,j in product(range(5),range(3)):
                u=k+j
                val[u%2]+=comb(4,k)*comb(2,j)*Q(-1,3)**j*S[u]*3**(u//2)
            for i,j,k in product(range(3),repeat=3):
                u=i+j+k
                def base(h):return [1,2*d,1][h]
                val[u%2]-=m*base(i)*base(j)*base(k)*Q(-1,3)**k*3**(u//2)
            check(val==[a+3*b-9*c-(11-16*d*d)*m,-2*(e+m*d*(3-4*d*d))])
            left=sum(comb(6,k)*S[k] for k in range(7))
            check(left==a+b+15*(m+c)+26*m*d+6*e)

def correction():
    # By homogeneity use s=1. Set d >= 0 or d <= 0 separately to remove |d|.
    # Maximum degrees in d,t on either branch are 4 and 8 respectively.
    for sign,j,t in product([1,-1],range(5),range(9)):
        d=sign*Q(j)
        k=1+4*(1-d*d)*(1+abs(d))
        u,v,w=H([k,d,1,d,1,d,k],t)
        r=(1+2*d*t+t*t)**2
        p=1+abs(d)+t*t;q=t*(1+d*t+t*t);s=t*t+(1+abs(d))*t**4
        check([u-r,v-d*r,w-r]==[4*(1-d*d)*x for x in [p,q,s]])
        check(p*s-q*q==abs(d)*t*t*(1-sign*t)**2*(1+t*t))
    # The determinant has degree 8 in t and at most 2 in each coefficient.
    for a,b,c,t in product(range(3),range(3),range(3),range(9)):
        u,v,w=H([a,0,0,0,c,0,b],t)
        check(u*w-v*v==t*t*(6*a*c+a*b*t*t-10*c*c*t**4+b*c*t**6))

if __name__=='__main__':
    coefficients();scalar();stationary();correction()
    print('PASS harmonic, scalar, stationary and correction identities')
