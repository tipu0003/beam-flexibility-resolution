"""Independent numerical comparison for the registered-profile detector.

Run beside adaptive.py after preparing extension/ma2019_aggregate.csv. Optionally
supply the repository root as argument 1 and the detector directory as argument 2.
Uses prior layouts only. No current validation profile enters this audit.
"""
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key]='1'
import sys, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import betainc, betaincinv
from scipy.linalg import solve_triangular, svd, cholesky

N=239
x=np.arange(5,1200,5)/1200
P=np.arange(300,900,5)
Rgrid=np.arange(89)/100

def base():
    # Piecewise analytical displacement formula for a unit point load.
    shape=np.zeros(N)
    for s in range(150,1051,50):
        a=s/1200
        shape+=np.where(x<=a,(1-a)*x*(2*a-a*a-x*x),a*(1-x)*(2*x-x*x-a*a))
    return np.column_stack((np.ones(N),x,shape))

def hinge(points):
    # Equivalent up to a linear function.
    return -np.maximum(0,x[:,None]-np.asarray(points)/1200)

def projection(Z):
    u,s,v=svd(Z,full_matrices=False,lapack_driver='gesvd')
    rank=np.sum(s>1.e-11*s[0])
    return np.eye(N)-u[:,:rank]@u[:,:rank].T,rank

def energy(z):
    return np.einsum('ij,ij->j',z,z)

def trace_by_lag(M):
    # For symmetric M, tr(M R_r) is a polynomial in r.
    coeff=np.array([np.trace(M,i) for i in range(N)])
    coeff[1:]*=2
    return np.polynomial.polynomial.polyval(Rgrid,coeff)

def critical(arc,k,alpha):
    # Invert the Student tail via the regularized incomplete beta function.
    lo=np.zeros(120)
    hi=lo+15
    for _ in range(62):
        z=(lo+hi)/2
        s=233/(233+z*z)
        prob=.5*betainc(233/2,.5,s)+arc*s**116/(2*np.pi)
        lo=np.where(prob>alpha*.9,z,lo)
        hi=np.where(prob>alpha*.9,hi,z)
    d=234-k
    p=betaincinv(d/2,k/2,.1*alpha)
    return (lo+hi)/2,d/k*(1/p-1)

def direct(y,r,alpha):
    """Explicit covariance factor, two full residual projectors per cell."""
    covariance=r**np.abs(np.subtract.outer(np.arange(N),np.arange(N)))
    L=cholesky(covariance,lower=True)
    W=solve_triangular(L,np.eye(N),lower=True)
    obs=W@y[:,1:-1].T
    X=base()
    candidate=hinge(np.arange(300,901,25))
    all7=hinge(np.arange(375,900,75))
    T,F,arc,k,fit,raw=[],[],[],[],[],[]
    for a in P:
        A=np.column_stack((X,hinge([a,a+5])))
        small,k0=projection(W@A)
        full,k1=projection(W@np.column_stack((A,all7)))
        assert k0==5 and k1 in (11,12)
        k.append(k1-k0)
        V=small@(W@candidate)
        use=np.sqrt(energy(V))>1.e-10
        V=V[:,use]/np.sqrt(energy(V[:,use]))
        # Chord lengths recover each arc without an arccosine.
        arc.append(2*np.arcsin(np.sqrt(energy(np.diff(V,axis=1)))/2).sum())
        y0=small@obs
        y1=full@obs
        v=V.T@y0
        i=np.argmax(v,axis=0)
        h=v[i,np.arange(len(y))]
        residual=y0-V[:,i]*h
        T.append(np.maximum(h,0)*np.sqrt(233/energy(residual)))
        F.append(energy(y0-y1)/(k1-k0)*(N-k1)/energy(y1))
        if r==0:
            diff=np.diff(full,axis=0)
            fit.append(1-.5*trace_by_lag(diff.T@diff)/trace_by_lag(full))
            raw.append(1-.5*energy(np.diff(y1,axis=0))/energy(y1))
    result={'T':np.array(T).T,'F':np.array(F).T,'arc':np.array(arc),'k':np.array(k)}
    result['tcrit'],result['fcrit']=critical(result['arc'],result['k'],alpha)
    if r==0:
        result['trace']=np.mean(fit,axis=0)
        result['lag']=np.interp(np.array(raw).T,result['trace'],Rgrid)
    return result

def decisions(one,two):
    r=one['lag']
    scale=np.sqrt((1+r)/(1-r))*np.interp(r,[.51,.71],[1,1.2])
    a=np.maximum(one['T']/5.2,one['F']/7)
    b=np.maximum(one['T']/(3.3*scale),one['F']/(5*scale**2))
    c=np.maximum(two['T']/two['tcrit'],two['F']/two['fcrit'])
    margin=np.min(np.minimum(a,np.maximum(b,c)),axis=1)-1
    return [margin,(a>1)&((b>1)|(c>1)),a>1,b>1,c>1]

def samples(root):
    v=pd.read_csv(root/'resolution_checks/slot.csv')
    reference=v.query('depth == 0 and elements_per_mm == 2 and kerf == 1').iloc[0,8:].to_numpy(float)
    m=pd.read_csv(root/'shallow/held.csv')
    assert len(m)==144
    sig=1000*(m.iloc[:,8:].to_numpy(float)-reference)
    rng=np.random.default_rng(77139014)
    parts=[]
    for r in [0,.5,.75]:
        C=r**np.abs(np.subtract.outer(np.arange(241),np.arange(241)))
        parts.append(sig+70*(rng.standard_normal(sig.shape)@cholesky(C,lower=False)))
    data=pd.read_csv(root/'extension/ma2019_aggregate.csv')
    orig=-1000*data.sum_du_mm.to_numpy().reshape(-1,241)
    state=-1000*data.sum_uD_mm.to_numpy().reshape(-1,241)
    pairs=np.array([state[j]-state[i] for j in range(20) for i in range(j) if (i<5)==(j<5)])
    assert len(orig)==20 and len(pairs)==115
    return np.vstack(parts),np.vstack((orig,pairs))

def near_boundary(m,sim):
    # Interpolate between one- and two-slot profiles for a numerical edge test.
    # The routines under review generate these test inputs only.
    a,b=sim[::6],sim[5::6]
    ok=(~m.evaluate(a)['final'])&m.evaluate(b)['final']
    a,b=a[ok],b[ok]
    for _ in range(16):
        midpoint=(a+b)/2
        hit=m.evaluate(midpoint)['final']
        b[hit]=midpoint[hit]
        a[~hit]=midpoint[~hit]
    return np.vstack((a,b))

def check(root,code):
    sys.path.insert(0,str(code))
    from adaptive import Adaptive
    m=Adaptive()
    noisy,measured=samples(root)
    near=near_boundary(m,noisy)
    y=np.vstack((noisy,measured,near))
    w=direct(y,0,1.e-5)
    h=direct(y,.75,.008)
    z=decisions(w,h)
    production=m.cells(y)
    flags=m.evaluate(y,batch=64)
    discrepancies={}
    for name,test,trial in [('white',w,m.white),('high',h,m.high)]:
        T,F=trial.components(y)
        for key,observed in [('T',T),('F',F),('k',trial.K),('arc',trial.widths),
                             ('tcrit',trial.tcrit),('fcrit',trial.fcrit)]:
            independent=test[key]
            delta=np.abs(observed-independent)
            discrepancies[name+'_'+key]=float(np.max(delta))
            np.testing.assert_allclose(observed,independent,atol=2.e-7,rtol=2.e-8)
    for key,observed in [('lag',production[4]),('trace',m.gg)]:
        discrepancies[key]=float(np.max(np.abs(observed-w[key])))
        np.testing.assert_allclose(observed,w[key],atol=2.e-8,rtol=2.e-8)
    print(json.dumps(dict(max_abs=discrepancies)),flush=True)
    masks=dict(final=z[1].all(1),floor=z[2].all(1),adaptive_only=(z[2]&z[3]).all(1),
               high_only=(z[2]&z[4]).all(1))
    start=0
    for label,rows in [('noisy',noisy),('measured',measured),('boundary',near)]:
        ix=slice(start,start+len(rows))
        mismatch=[int(np.sum(a[ix]!=b[ix])) for a,b in zip(z[1:],production[:4])]
        wrong={k:int(np.sum(v[ix]!=flags[k][ix])) for k,v in masks.items()}
        print(json.dumps(dict(set=label,n=len(rows),cell_mismatch=mismatch,profile_mismatch=wrong,
                              positives=int(masks['final'][ix].sum()),median_abs_margin=float(np.median(np.abs(z[0][ix]))))),flush=True)
        assert sum(mismatch)+sum(wrong.values())==0
        start+=len(rows)

if __name__=='__main__':
    local=Path(__file__).resolve().parent
    check(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else local.parent,
          Path(sys.argv[2]).resolve() if len(sys.argv)>2 else local)
