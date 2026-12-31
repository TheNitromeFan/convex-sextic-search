"""Bound the norm of an exact correction to all first-order equations."""
import numpy as np
from math import isqrt
from fractions import Fraction
from blocks import check
from fields import field_system

def correct(ids,counts,z,shift):
    from verify import positive
    M=field_system(ids)
    check(M.shape==(len(z),356))
    print("PASS Euler relations. Entries of the sparse system",M.nnz,flush=True)
    check(M.nnz<4000000)
    norm2=Fraction(0)
    for j in range(356):
        s = slice(M.indptr[j],M.indptr[j+1])
        i = M.indices[s]
        # Exact entries before dividing, and their common divisor for scaling
        a = M.data[s].astype(object)*counts[i].astype(object)
        divisor = isqrt(sum(a*a))//(1<<23)
        check(divisor>0)
        b = Fraction(int(a@z[i].astype(object)),divisor)
        norm2 += b*b
        v = (a+divisor//2)//divisor
        check(sum(v*v)<(1<<48))
        M.data[s] = v.astype(np.int64)
    # Every absolute partial sum of products is < 2^48 by Cauchy-Schwarz.
    G = (M.T@M).toarray()
    check(G.dtype==np.int64)
    lower=2050000
    positive(G-lower**2*np.eye(356,dtype=np.int64))
    bound = norm2/(lower-1000)**2
    print("Squared norm of the exact correction is below",bound.numerator//bound.denominator+1)
    check(bound<23**2 and 42699*23<shift)
    print("PASS first-order obstruction at bidegree (8,2)")
