"""Replay the exact checks using only Python 3.10+ and NumPy."""
from pathlib import Path
import subprocess
import sys
from fractions import Fraction as F

if __name__=='__main__':
    root=Path(__file__).resolve().parent
    for s in ('exact','witness','global_bounds','direction_verify','verify_ties','verify_mass','verify_coord'):
        subprocess.run([sys.executable,'-B','-O',str(root/(s+'.py'))],check=True,cwd=root)
    if F(19,100)*F(415,10000)**2>=F(32820,10**8):
        raise ArithmeticError('angle')
    print('PASS direction exclusion for nonpositive minimizers. Global convexity remains open.')
