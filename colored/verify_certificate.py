"""Recompute the 99% simultaneous upper bound by exact binomial inversion."""
import sys
from pathlib import Path
import numpy as np
from scipy.stats import binom
from scipy.optimize import brentq

def verify(folder):
    data=np.loadtxt(folder/'null_cells.csv',delimiter=',',skiprows=1)
    reported=np.genfromtxt(folder/'certificate.csv',delimiter=',',skip_header=1)
    assert data.shape==(29,121) and reported.shape==(29,6)
    np.testing.assert_allclose(data[:,0],reported[:,0],atol=1.e-13)
    assert np.all(np.diff(data[:,0])>0) and data[0,0]==0 and data[-1,0]==.75
    M=data[:,1:].max(axis=1)
    assert np.all(M==reported[:,2])
    alpha=.01/data[:,1:].size
    upper=np.array([brentq(lambda p: binom.cdf(int(cnt),int(n),p)-alpha,0.,1.,xtol=2.e-15)
                    for cnt,n in zip(M,reported[:,1])])
    b=data[1:,0]
    gap=b-data[:-1,0]
    d2=239/(1-b)**2 + .5*((1-b)**(-2)+(1+b)**(-2))
    values=np.maximum(upper[1:],upper[:-1])*np.exp(d2*gap**2/8)
    np.testing.assert_allclose(upper,reported[:,3],atol=1.e-12,rtol=1.e-12)
    np.testing.assert_allclose(values,reported[:-1,5],atol=1.e-12,rtol=1.e-12)
    print('maximum upper bound', values.max())
    print('largest absolute discrepancy', abs(values-reported[:-1,5]).max())
if __name__=='__main__':
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'tables')
