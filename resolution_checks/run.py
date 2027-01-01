"""Reproduce from the 232 archived MAPDL solutions without calling the solver."""
import os,sys,subprocess
from pathlib import Path
root=Path(__file__).resolve().parent
source=root.parent/'extension'
if not (source/'ma2019_aggregate.csv').is_file():
    subprocess.run([sys.executable,str(source/'extract_ma_thesis.py')],cwd=source,check=True)
for name in ['check','audit','external','scan','direct','differences','registered','figures']:
    print('Running',name,flush=True)
    subprocess.run([sys.executable,str(root/(name+'.py'))],check=True,
                   env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1'})
import pandas as pd
a=pd.read_csv(root/'tables/registered_records.csv')
y=a[a.set=='state']
assert (y.scan>=y.historical).all()
assert tuple(y[['historical','scan']].sum())==(7,13) and y.iloc[:5].scan.sum()==0
v=a[(a.set=='increment')&(a.sites==1)]
assert len(v)==50 and v.scan.sum()==0 and v.historical.sum()==7
q=pd.read_csv(root/'tables/registered_sims.csv')
assert q.n.sum()==288000
assert q.groupby(['depth','rho']).joint.sum().to_list()==[0,131,0,145,0,262,1618,4760,22427,22628,22638,22996]
print('Checked experimental decisions, controls and final transfer totals.')
