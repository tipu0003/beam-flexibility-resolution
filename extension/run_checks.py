"""Run from the extension directory or the repository root. Keep a clean archive copy."""
import os,sys,subprocess
from pathlib import Path
d=Path(__file__).resolve().parent
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[k]='1'
def run(s):subprocess.run([sys.executable,str(d/s)],cwd=d,check=True)
if __name__=='__main__':
    if '--ansys' in sys.argv:run('field_panels.py')
    if not (d/'ma2019_aggregate.csv').is_file():run('extract_ma_thesis.py')
    for part in ['transfer_test','independent','join','profiles','noise/summarize','replay','channels','image_plot','literature_geometry','workflow','model','audit_results']:
        run(part+'.py')
