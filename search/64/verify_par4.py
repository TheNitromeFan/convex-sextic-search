"""Check both direction sectors on a four-bit parity section."""
from itertools import permutations
from verify_planes import BITS,check,terms,check_sector,polynomial
from pathlib import Path
import gzip,json
import numpy as np

def expand(n,parts):
    G=np.zeros((n,n),object)
    for i,j,s,raw in parts:
        L=np.array(raw,object)
        check(L.ndim==2 and all(type(v)==int for v in L.flat))
        check(len(i)==len(j)==len(s) and len(set(i))==len(i))
        check(all(type(v)==int and 0<=v<n for v in i))
        check(all(type(v)==int and 0<=v<len(L) for v in j))
        check(all(type(v)==int and abs(v)==1 for v in s))
        M=L@L.T
        signs=np.array(s,object)
        G[np.ix_(i,i)]+=M[np.ix_(j,j)]*signs[:,None]*signs[None,:]
    return G

def verify():
    with gzip.open(Path(__file__).with_name('par4.json.gz'),'rt') as f:
        data=json.load(f)
    src=list(terms())
    check(sum(w for a,w,i in src)==20**6)
    k=np.array([0,0,1,1,1,1])
    speed=(BITS@k)%2
    K=np.array([(BITS[:,p]^v)@(1<<np.arange(6)) for p in permutations(range(6))
                if np.array_equal(k[list(p)],k) for v in BITS[speed==0]],np.int64)
    check(K.shape==(1536,64))
    H=polynomial(speed,src,modulus=2)
    for s in (0,1):
        d,records=data.pop('001111_'+str(s))
        check(d==3)
        check_sector('parity 4',s,speed,K,H[s],d,records,10,expand)
    check(not data)
    print("PASS four-bit parity, lower bound 9/1000000")
if __name__=='__main__':verify()
