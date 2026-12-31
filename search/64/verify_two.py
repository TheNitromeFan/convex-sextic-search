"""Two-coordinate direction estimates, all base points."""
from verify_small import inv_table,certificate,build
from fractions import Fraction
import numpy as np
from exact import check

def verify():
    lab,look=inv_table()
    U=Fraction(889863609913,6400000000000)
    for d,(target,dist) in enumerate([(2000,14377),(1500,10780),(300,2150),(1000,7180)]):
        labels=np.array([0,(1<<d)-1] if d else [0])
        err=certificate(*build(labels,lab,look,directions=True,margin=target))
        check(U*dist<target-1)
        print('Distance type',d,'margin',target-1,'residual',err,flush=True)
    print('PASS four direction types')
if __name__=='__main__':verify()
