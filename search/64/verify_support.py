"""Run the exact support theorem checks sequentially to bound peak memory."""
import os
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

def verify():
    root=Path(__file__).resolve().parent
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    tests=['exact','finite_sections','exchange','verify_tangent','product_verify',
           'verify_align','verify_par4','verify_parity','verify_cyclic',
           'verify_small','verify_eight','verify_two','verify_three','verify_sharp',
           'verify_positive','verify_rect','verify_tilt']
    for name in tests:
        print('Running',name,flush=True)
        subprocess.run([sys.executable,'-B','-O',str(root/(name+'.py'))],cwd=root,env=env,check=True)
    U=Q(889863609913,6400000000000)
    if not 64*U<9: raise ArithmeticError("distance comparison")
    print('PASS support theorem and distance comparisons.')
    print('The unrestricted sign remains open.')
if __name__=='__main__':verify()
