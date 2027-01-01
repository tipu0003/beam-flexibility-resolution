"""Model-dependent stress test with physical stationary image noise. No per-trace fitting of amplitude."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
import numpy as np,pandas as pd
from scipy.linalg import toeplitz,cholesky,solve_triangular
from scipy.stats import t as student, f as fisher
from pivot_study import extra_cases
from adaptive import Pivot
from guard import acceptable
out=here/'tables'
x=np.arange(601)/600
aff=np.column_stack([np.ones_like(x),x])
def dense(b,obs,R):
    # Reorder exterior rows first. Whiten once with this order to preserve the
    # exterior-only variance estimate for general (non-Markov) covariances.
    order=np.r_[0:151,451:601,151:451]
    L=cholesky(R[order][:,order],lower=True)
    def whiten(A):return solve_triangular(L,A[order],lower=True)
    G=np.column_stack([aff,b])
    point=x[150:451]
    cand=np.minimum(x[:,None],point)-x[:,None]*point
    shape=-np.maximum(.0175-abs(x[:,None]-(point[1:]+point[:-1])/2),0)**2
    V=whiten(np.column_stack([G,cand,shape]))
    D=whiten(np.column_stack([G*(x[:,None]<=.25),G*(x[:,None]>=.75)]))[:301]
    y=whiten(obs.T)
    def res(A,B):
        q=np.linalg.qr(A)[0];return B-q@(q.T@B)
    e0=np.sum(res(D,y[:301])**2,axis=0)
    reject=np.ones(len(obs),bool)
    for j in range(300):
        A=V[:,[0,1,2,3+j,4+j]]
        v=res(A,V[:,304+j])
        e=(res(A,y)**2).sum(axis=0)
        u=v@y/np.linalg.norm(v)
        z=u*np.sqrt(595/np.maximum(1e-25,e-u*u))
        F=(e-e0)*295/(301*e0)
        reject&=((z>student.isf(.02,595))|(F>fisher.isf(.005,301,295)))
    return reject
def run():
    data=np.load(here/'noise'/'stationary.npz')['dx'].astype(float)
    assert data.shape==(12,5,601)
    A=data[:6].reshape(-1,601)
    A-=np.linalg.lstsq(aff,A.T,rcond=None)[0].T@aff.T
    acf=np.mean([np.correlate(v,v,'full')[600:]/601 for v in A],axis=0)
    scale=np.sqrt(acf[0]);acf/=acf[0]
    rho=acf[1]
    # Empirical covariance with a positive exponential taper. Length 60 stations.
    R=toeplitz(acf*np.exp(-np.arange(601)/60))
    print('RMS in pixels, rho, first lags',scale,rho,acf[:14])
    test=data[6:].reshape(-1,601)*(.20*2**.5/scale)
    pd.DataFrame(dict(lag=np.arange(601),empirical=acf,tapered=R[0])).to_csv(out/'image_acf.csv',index=False)
    allcases=list(extra_cases())
    result=[]
    for kind in ['external','null2']:
        subset=[z for z in allcases if z[0]==kind]
        b=subset[0][6][::2]
        assert all(np.allclose(b,z[6][::2],atol=1e-4) for z in subset)
        Y=np.vstack([test+z[7][::2] for z in subset])
        for model,r in [('iid',0.),('ar',rho),('band',None)]:
            if r is not None:
                P=Pivot(x,b,r)
                ok=P.run(Y)
                g=acceptable(Y,P)
                if kind=='external':assert (dense(b,Y[:30],toeplitz(r**np.arange(601)))==ok[:30]).all()
            else:
                ok=dense(b,Y,R)
                g=np.full(len(Y),np.nan)
            for k,i in enumerate(ok):
                result.append(dict(kind=kind,case=subset[k//30][1],model=model,pair=6+k%30//5,line=k%5,spread=int(i),pass_screen=g[k],calibration_rms_px=scale))
    d=pd.DataFrame(result)
    d.to_csv(out/'image_replay.csv',index=False)
    print(d.groupby(['model','kind']).spread.agg(['sum','count','mean']))
    print(d.groupby(['model','kind','pair']).spread.mean().unstack().round(3))
if __name__=='__main__':run()
