"""Simultaneous one-sided bounds over cells and a continuum of correlations."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
from adaptive import Adaptive
import numpy as np, pandas as pd
from scipy.stats import beta
from scipy.signal import lfilter
from pathlib import Path
import concurrent.futures as cf
out=Path(__file__).resolve().parent/'tables'
out.mkdir(exist_ok=True)
# Geometric spacing equalizes an upper bound on angular log-density curvature.
grid=1-4.**(-np.arange(29)/28)
N=40000

def one(j):
    rng=np.random.default_rng([17042196,j])
    m=Adaptive()
    r=grid[j]
    count=np.zeros(120,int)
    for _ in range(N//320):
        y=rng.standard_normal((320,241))
        y[:,0]/=np.sqrt(1-r*r)
        y=lfilter([1],[1,-r],y,axis=1)
        count+=m.cells(y)[0].sum(0)
    print(j,round(r,4),count.max(),flush=True)
    return count

def summary(X):
    upper=beta.isf(.01/X.size,X.max(axis=1)+1,N-X.max(axis=1))
    r=grid[1:]
    B=(1+r*r)/(1-r*r)**2+239/(1-r)**2
    fac=np.exp(B*np.diff(grid)**2/8)
    worst=fac*np.maximum(upper[:-1],upper[1:])
    pd.DataFrame(dict(rho=grid,draws=N,maximum=X.max(1),upper=upper,
                      factor=np.r_[fac,np.nan],interval_upper=np.r_[worst,np.nan])).to_csv(out/'certificate.csv',index=False)
    print('Maximum over intervals',worst.max())
if __name__=='__main__':
    with cf.ProcessPoolExecutor(int(os.getenv('WORKERS',4))) as pool:
        X=np.stack(list(pool.map(one,range(len(grid)))))
    pd.DataFrame(X,index=grid,columns=np.arange(300,900,5)).rename_axis('rho').to_csv(out/'null_cells.csv')
    summary(X)
