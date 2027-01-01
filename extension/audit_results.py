"""Check response subtraction, data splits, and trial counts in the tables."""
from pathlib import Path
import numpy as np,pandas as pd
d=Path(__file__).resolve().parent
for key in ['uniform','pair','weak']:
    load=lambda s:np.loadtxt(d/'nodal'/('roi'+key+'_'+s+'.dat'))
    change=load(key)-load('reference')
    assert change.shape==(1201,) and abs(change-load('difference')).max()<1.5e-15
a=np.load(d/'noise/stationary.npz')
b=np.load(d/'noise/confirm.npz')
assert len(set(a['sha256'])|set(b['sha256']))==48
assert b['dx'].shape==(12,9,601) and np.isfinite(b['dx']).all()
assert list(b['x'])==list(range(1120,1377,32))
assert list(b['y'])==list(range(124,1925,3))
assert np.max(b['max_cond'])<34 and abs(np.mean(b['control'])-.03)<.001
pd.DataFrame(dict(frame=np.arange(24,48),pair=np.arange(24)//2,source_name=b['names'],sha256=b['sha256'])).to_csv(d/'noise/confirm_frames.csv',index=False)
read=lambda s:pd.read_csv(d/'tables'/(s+'.csv'))
g=read('independent')
assert g.groupby('group').spread.sum().tolist()==[0,2,5,5]
assert (g.spread==g.even).all() and (g.spread==g.odd).all()
assert g.guard_pass.sum()==14 and (g.spread*g.guard_pass).sum()==7
assert ((read('joins').iloc[:,3:]).values==g.spread.values[:,None]).all()
assert (read('notches').spread==read('notches').closure_call).all()
assert read('one_load').spread.sum()==0
assert read('image_replay').groupby(['model','kind']).spread.sum().tolist()==[78,1,146,1,385,66]
assert read('channel_check').groupby(['kind','channels']).reject.sum().tolist()==[67,185,192,192,8,3,2,1]
print('Verified 3 displacement subtractions, 48 distinct source images and the reported decisions.')
