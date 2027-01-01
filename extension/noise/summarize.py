"""Spatial dependence of residual displacement errors in nominally stationary images."""
from pathlib import Path
import csv, numpy as np
root=Path(__file__).resolve().parent
p=np.load(root/'stationary.npz',allow_pickle=False)
x=p['dx'].astype(float)
assert x.shape==(12,5,601) and np.isfinite(x).all()
assert np.unique(p['sha256']).size==24 and np.unique(p['names']).size==24
assert np.allclose(p['y'],124+3*np.arange(601))
assert np.allclose(p['x'],1120+64*np.arange(5))
m=np.mean(p['control']);rmse=np.mean((p['control']-.03)**2)**.5
print('prescribed 0.030 pixel shift, observed mean and RMSE',m,rmse)
assert abs(m-.03)<.001 and rmse<.001
print('maximum condition number of the photometric normal equations',p['max_cond'].max())
with open(root/'frame_index.csv','w',newline='') as f:
 w=csv.writer(f)
 w.writerow(['pair','frame','source_name','sha256'])
 for k,(n,h) in enumerate(zip(p['names'],p['sha256'])):
  w.writerow([k//2,k,n,h])
u=np.linspace(-1,1,x.shape[2]);X=np.column_stack((u,np.ones_like(u)))
Q=np.linalg.qr(X)[0]
r=x-(x@Q)@Q.T
def corr(v,h):
 a=v[:,:,:-h]; b=v[:,:,h:]
 a=a-a.mean(-1,keepdims=True);b=b-b.mean(-1,keepdims=True)
 return (a*b).sum(-1)/np.sqrt((a*a).sum(-1)*(b*b).sum(-1))
steps=[1,2,5,10,20]
M={'raw_mean_px':x.mean(-1),'residual_sd_px':np.sqrt((r*r).sum(-1)/(x.shape[-1]-2))}
M.update({f'lag_{h*3}px':corr(r,h) for h in steps})
with open(root/'trace_checks.csv','w',newline='') as f:
 w=csv.writer(f)
 w.writerow(['pair','column_px']+list(M))
 for i,j in np.ndindex(x.shape[:2]):
  w.writerow([i,p['x'][j]]+[f'{v[i,j]:.10g}' for v in M.values()])
with open(root/'summary.csv','w',newline='') as f:
 w=csv.writer(f)
 w.writerow(['metric','minimum','q25','median','q75','maximum','min_pair_median','max_pair_median'])
 for k,v in M.items():
  a=list(np.quantile(v,[0,.25,.5,.75,1]));b=np.median(v,axis=1)
  z=[k]+[f'{d:.8g}' for d in a+[min(b),max(b)]]
  w.writerow(z);print(*z)
