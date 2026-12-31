"""Run all 678 eight-coordinate cases. NumPy, no optimization software."""
import time
import numpy as np
from verify_small import simplex,extend,inv_table,build,certificate,check

def verify():
    lab,look=inv_table()
    bases=[U for U,m,k in simplex() if k==1]
    families=list(extend(list(extend(bases))))
    check(len(families)==678)
    # Match the order used for the discovery log. Any permutation suffices.
    order=np.arange(len(families))
    np.random.default_rng(151).shuffle(order)
    worst=0.
    start=time.perf_counter()
    for i,j in enumerate(order):
        U=families[j]
        error=certificate(*build(U,lab,look))
        print(i,j,error,*U,flush=True)
        worst=max(worst,error)
    print("PASS all eight-coordinate cases. Largest residual",worst,"seconds",time.perf_counter()-start)
if __name__=='__main__':verify()
