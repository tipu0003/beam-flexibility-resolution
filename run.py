"""Rebuild tables and figures, with optional regeneration of raw FE arrays."""
from pathlib import Path
import os,subprocess,sys
d=Path(__file__).resolve().parent
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[k]='1'
def call(name):
    print(name,flush=True)
    subprocess.run([sys.executable,name+'.py'],cwd=d,check=True)
if __name__=='__main__':
    if '--ansys' in sys.argv:
        for name in ['mapdl','pack','checks','transfer','fresh']:call(name)
    for name in ['analyse','audit','simulate','robustness','followup','resolution','geometry','figures']:call(name)
    subprocess.run([sys.executable,'run_scan.py']+sys.argv[1:],cwd=d,check=True)
