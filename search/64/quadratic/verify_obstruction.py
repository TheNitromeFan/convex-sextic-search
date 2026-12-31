"""Negative integer witnesses for two multipliers of the Hessian of the sextic in ../data.py.
Run python verify_obstruction.py. Requires NumPy. No optimization software is used.
"""
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path
from collections import Counter
from math import factorial, prod, comb
import sys
import numpy as np

base = Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent))
from exact import check, orbits, COLS
from data import C

# First case uses x x x y x x x y. Second case uses x x y y x x y y. Encode a bit column as a byte, high bit first.
XPOS = (0,1,2,4,5,6)
YPOS = (3,7)
COL8 = [i for i in range(128) if bin(i).count('1')==4]
LABEL = np.full(256,-1,dtype=np.int32)
for i,c in enumerate(COL8):
    LABEL[c] = LABEL[c^255] = i
RANK = np.array([[comb(i+j,j+1) for i in range(35)] for j in range(6)],dtype=np.int32)

def encode(rows):
    return RANK[np.arange(6),np.sort(rows,axis=-1)].sum(axis=-1)

def lookup_table():
    actions = []
    for px,py in product(permutations(XPOS),permutations(YPOS)):
        s = [0]*8
        for i,j in zip(XPOS+YPOS,px+py):
            s[i]=j
        actions.append([LABEL[sum(((a>>(7-j))&1)<<(7-i)
                                  for i,j in enumerate(s))] for a in COL8])
    actions = np.array(actions,dtype=np.uint8)
    table = np.full(comb(40,6),-1,dtype=np.int32)
    k = 0
    for j in range(len(table)):
        if table[j]>=0:
            continue
        # Recover the sorted sextuple of ranks with combinadic number j.
        a = j
        u = []
        for row in RANK[::-1]:
            rank = int(np.searchsorted(row,a,side='right'))-1
            u.append(rank)
            a -= int(row[rank])
        check(a==0)
        ids = np.unique(encode(actions[:,u]))
        check(ids[0]==j and (table[ids]<0).all())
        table[ids]=k
        k+=1
    check(k==SIZE and (table>=0).all())
    return table

def pairing(table,z):
    # Apply the functional after inserting the extra conjugate pair.
    # Choose sextic slots 4 and 5 (zero based) as the two differentiated slots.
    _,index,_ = orbits()
    def extend(v,b):
        if YMODE:
            w = (v[0],v[1],v[4],b,v[2],v[3],v[5],1-b)
        else:
            w = (v[0],v[1],v[2],v[4],v[3],b,1-b,v[5])
        return LABEL[sum(a<<(7-i) for i,a in enumerate(w))]
    ext = np.array([[extend(v,b) for b in (0,1)] for v in COLS])
    bits = np.array(list(product(range(2),repeat=6)))
    ans = 0
    for s,i in index.items():
        ids = table[encode(ext[np.array(s),bits])]
        mult = 64*720//prod(factorial(k) for k in Counter(s).values())
        ans += C[i]*mult*int(z[ids].sum())
    return ans

# Local columns for charge two (even and odd), charge one and charge zero.
STATES = ((6,10,12),(6,10,12),(8,4,2,1),(0,))

def block(t,table,z):
    # Remove repeats from within-half slot symmetries, allowing signs.
    A = np.indices(tuple(len(STATES[k]) for k in t),dtype=np.int16).reshape(6,-1).T
    if YMODE:
        codes = np.zeros((4,len(A)),dtype=np.int32)
        signs = np.ones_like(codes)
        for r,(x,y) in enumerate(product(range(2),repeat=2)):
            for j,h in enumerate(t):
                codes[r] *= 4
                i = A[:,j]
                if h==2:
                    codes[r] += i^np.where(i<2,x,y)
                if h<2:
                    codes[r] += i^((x^y)*(i<2))
                    if h==1 and y:
                        signs[r] *= np.where(i<2,-1,1)
        valid = ~np.any((codes[0]==codes)&(signs<0),axis=0)
        ix = np.flatnonzero((codes.min(0)==codes[0])&valid)
    else:
        perm = np.array([tuple(p)+(3,) for p in permutations(range(3))])
        codes = np.zeros((6,len(A)),dtype=np.int32)
        for j,k in enumerate(t):
            codes *= 4
            if k!=3:
                codes += perm[:,A[:,j]]
        _,ix = np.unique(codes.min(axis=0),return_index=True)
    W = np.array([np.array(STATES[k],dtype=np.int32)[A[ix,j]]
                  for j,k in enumerate(t)]).T
    n = len(ix)
    i,j = np.tril_indices(n)
    left,right = W[i]*16,W[j]
    vals = np.zeros(len(i),dtype=np.int64)
    for m in product(*[(0,1) if k<2 else (0,) for k in t]):
        flip = np.array([0 if b else 15 for b in m])
        labels = LABEL[left+(right^flip)]
        check((labels>=0).all())
        sign = (-1)**sum(b for b,k in zip(m,t) if k==1)
        vals += sign*z[table[encode(labels)]]
    M = np.empty((n,n),dtype=np.int64)
    M[i,j] = M[j,i] = vals
    return M

def positive(M):
    # Floating-point computations merely suggest an integer factor L.
    # The test itself is strict diagonal dominance of the exact residual.
    n = len(M)
    check(0<n<2048 and np.array_equal(M,M.T))
    a = int(np.abs(M).max())
    check(0<a<2**60)
    scale = 2**60//a
    P = M*scale
    shift = np.linalg.eigvalsh(P)[0]/2
    T = np.linalg.cholesky(P-shift*np.eye(n))
    check(np.max(np.abs(T))<2**31)
    L = np.rint(T).astype(np.int64)
    # Every partial sum of products is bounded by Cauchy-Schwarz.
    for row in L:
        check(sum(int(x)**2 for x in row)<2**61)
    E = P-L@L.T
    diagonal = np.diag(E).copy()
    np.fill_diagonal(E,0)
    check(int(np.abs(E).max())<2**50)
    check((diagonal>np.abs(E).sum(axis=1)).all())

def run():
    z = np.array([int(s) for s in (base/NAME).read_text().split()],dtype=np.int64)
    check(len(z)==SIZE and all(abs(int(i))<10**12 for i in z))
    table = lookup_table()
    val = pairing(table,z)
    print('Pairing with',MULT,'D^2 F / 15 =',val,flush=True)
    check(val<0)
    orders = []
    for t in combinations_with_replacement(range(4),6):
        A = block(t,table,z)
        positive(A)
        orders.append(len(A))
    check(len(orders)==84 and max(orders)==(1056 if YMODE else 715))
    print('Positive compressed blocks',len(orders),'largest order',max(orders))
    print('PASS ',MULT,'D^2 F is not SOS. This does not decide convexity.')

if __name__=='__main__':
    for YMODE in (False,True):
        if YMODE:
            XPOS,YPOS = (0,1,4,5),(2,3,6,7)
            SIZE,NAME,MULT = 9404,'zy.txt','||y||^2'
        else:
            SIZE,NAME,MULT = 4237,'z.txt','||x||^2'
        run()
