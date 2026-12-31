"""Check all claims in the new notes, with no numerical optimization required."""
from pathlib import Path
import subprocess
import sys
if __name__=='__main__':
    root=Path(__file__).resolve().parent
    for name in ['exact','witness','verify_sub','verify_stat','product_verify','spin_verify',
                 'local64','power_verify','verify_positive','verify_sharp','verify_harmonic','verify_tangent',
                 'verify_transport','verify_ties','cube_sections','verify_planes']:
        print('Checking',name,flush=True)
        subprocess.run([sys.executable,'-B','-O',str(root/(name+'.py'))],cwd=root,check=True)
    print('PASS curvature bounds, local minimum, scalar estimates, rotations and substitution obstructions.')
    print('Global convexity remains open.')
