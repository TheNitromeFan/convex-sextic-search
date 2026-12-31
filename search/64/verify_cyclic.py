"""Additional sections with finite rotational symmetry."""
from verify_planes import BITS,group,check_sector,polynomial,check,terms
import numpy as np
import gzip,json
from pathlib import Path

def verify():
    with gzip.open(Path(__file__).with_name('cyclic.json.gz'),'rt') as f:
        data=json.load(f)
    src=list(terms())
    check(sum(w for a,w,i in src)==20**6)
    for t,p in [('011111',3),('111111',3),('111222',5)]:
        k=np.array(list(map(int,t)))
        speed=(((1-2*BITS)@k+p//2)%p)-p//2
        K=group(k)
        H=polynomial(speed,src)
        for s in sorted(set(abs(speed).tolist())):
            d,records,margin=data.pop(t+'_'+str(s))
            check(margin==(10 if t=='111111' and s==0 else 100))
            check_sector(t,s,speed,K,H[s],d,records,margin)
    check(not data)
    print("PASS odd prime sections, lower bound 9/1000000")
if __name__=='__main__':verify()
