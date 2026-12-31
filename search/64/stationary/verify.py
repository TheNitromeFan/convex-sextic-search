"""Check the degree-ten first-order stationarity obstruction."""
import os
for env in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[env]="1"
import subprocess, time, tempfile
from pathlib import Path
import numpy as np
from blocks import assemble,check

ROOT = Path(__file__).resolve().parent
SHIFT = 1000000

def positive(M):
    n = len(M)
    check(n<=1182 and np.array_equal(M,M.T) and min(M.diagonal())>0,"bad block")
    s = ((1<<60)-1)//int(abs(M).max())
    check(s>0)
    A = s*M
    # Floating arithmetic only proposes L.
    for exponent in [40,39,38,37,34,31]:
        B = A.astype(float)
        B[np.diag_indices(n)] -= 2.**exponent
        try:
            C = np.linalg.cholesky(B)
        except np.linalg.LinAlgError:
            continue
        check(np.all(np.isfinite(C)) and abs(C).max() < (1<<31))
        L = np.rint(C).astype(np.int64)
        check(all(sum(int(v)**2 for v in row)<(1<<61) for row in L),"row bound")
        E = A-L@L.T
        b = E.diagonal().copy()
        np.fill_diagonal(E,0)
        if abs(E).max() < (1<<52) and (b>abs(E).sum(1)).all():
            return
        if exponent==34 and max(abs(b).max(),abs(E).max()) < (1<<39):
            # Extra eight fractional bits for tightly conditioned blocks.
            W=np.rint(256*(C-L)).astype(np.int64)
            check(abs(W).max()<=128)
            X=L@W.T
            np.fill_diagonal(E,b)
            J=65536*E-256*(X+X.T)-W@W.T
            d=J.diagonal().copy()
            np.fill_diagonal(J,0)
            if abs(J).max() < (1<<52) and (d>abs(J).sum(1)).all():
                return
    raise ArithmeticError(("residual",len(M),np.linalg.eigvalsh(A)[0]))

def main():
    z = np.loadtxt(ROOT/"z.txt",dtype=np.int64)
    check(z.shape==(114937,) and z.min()>=-2000000000000 and z.max()<=2000000000000)
    counts = np.zeros_like(z)
    t = time.perf_counter()
    n = 0
    omitted = 0
    with tempfile.TemporaryDirectory() as tmp:
        f = str(Path(tmp)/("canonical.exe" if os.name=="nt" else "canonical"))
        flags = ["-static"] if os.name=="nt" else []
        subprocess.run(["g++","-O3","-std=c++17",*flags,
                        str(ROOT/"canonical.cpp"),"-o",f], check=True)
        with subprocess.Popen([f],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as T:
            for k in range(7):
                for l in range(7-k):
                    blocks = assemble(k,l,T,z,counts,SHIFT)
                    for A in blocks:
                        if k==6 and len(A)==287:
                            # Only the trivial S6 representation has this size.
                            A=np.delete(np.delete(A,145,axis=0),145,axis=1)
                            omitted+=1
                        positive(A)
                    n += len(blocks)
                    print(k,l,len(blocks),max(map(len,blocks)),round(time.perf_counter()-t,2),flush=True)
            T.stdin.write(bytes(12))
            T.stdin.close()
            ids = np.frombuffer(T.stdout.read(),dtype=np.uint64)
            check(T.wait()==0 and len(ids)==len(z))
    check(counts.min()>0 and sum(map(int,counts))==252**6)
    check(n==130 and omitted==1)
    print("PASS",n,"blocks with one coordinate removed. Ordered arrays",252**6,flush=True)
    from correction import correct
    correct(ids.astype(np.int64),counts,z,SHIFT)

if __name__=="__main__":
    main()
