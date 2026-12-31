"""Run the exact verification scripts on the common coefficient file."""
from pathlib import Path
from fractions import Fraction
import sys,subprocess,os

if __name__=="__main__":
    here=Path(__file__).resolve().parent
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
        os.environ[key]="1"
    for name in ("exact.py","verify.py","verify_co.py","real_verify.py","lower8.py","product_verify.py"):
        print("Verifying",name,flush=True)
        subprocess.run([sys.executable,"-B","-O",name],cwd=here,check=True)
    if Fraction(150001,1000000)>=Fraction(388,1000)**2:
        raise ArithmeticError("angle")
    print("All partial results passed. The sign of the global minimum remains unresolved.")
