"""Independent virtual-work and least-squares implementation and stress comparisons."""
from check import data,t,B,out,stats,bending
import pandas as pd
import numpy as np
from scipy.stats import t as student,f

def integral(loads):
    # Virtual work by exact integration of two piecewise linear moment fields.
    pts=np.atleast_1d(loads)/1200.
    x=np.unique(np.r_[t,pts])
    def moment(s):return np.minimum(s[:,None],x)-s[:,None]*x
    a=moment(pts).sum(0)
    m=moment(t)
    return ((m[:,1:]*(2*a[1:]+a[:-1])+m[:,:-1]*(2*a[:-1]+a[1:]))*np.diff(x)/6).sum(1)
def independent(Y,b):
    estimates=[]
    for k,sl in [(450,slice(1,120)),(750,slice(121,240))]:
        v=t[sl]*1200
        a=np.c_[v**0,v/1200,b[sl],np.maximum(v-k,0)/1200]
        coef,rss,rank,_=np.linalg.lstsq(a,Y[:,sl].T,rcond=None)
        assert rank==4
        # The coefficient of the positive part is the negative slope change.
        estimates.append(-coef[3]/np.sqrt(np.linalg.inv(a.T@a)[3,3]*rss/(len(v)-4)))
    return np.column_stack(estimates)
def test(Y,loads,n=7):
    b=integral(loads)
    assert np.max(abs(6*b-bending(loads)))<1e-12
    u=independent(Y,b)
    orig=stats(Y,bending(loads))[0]
    assert np.max(abs(u-orig))<2e-9
    # Whole-span alternative. Conditional on one common intact shape and one affine offset.
    x=t[1:-1];y=Y[:,1:-1].T
    g=np.c_[x**0,x,b[1:-1]]
    def hinges(k):return np.minimum(x[:,None],k)-x[:,None]*k
    extra=hinges(np.linspace(.25,.75,n+2)[1:-1])
    cells=hinges(t[60:181])
    worst=np.zeros(len(Y))
    for i in range(120):
        X=np.c_[g,cells[:,i:i+2]]
        q=np.linalg.qr(X)[0]
        r=y-q@(q.T@y)
        H=extra-q@(q.T@extra)
        Q,s,_=np.linalg.svd(H,full_matrices=False)
        k=(s>1e-11).sum()
        df=len(y)-5-k
        P=Q[:,:k]@(Q[:,:k].T@r)
        val=(P**2).sum(0)/k/((r-P)**2).sum(0)*df
        worst=np.maximum(worst,f.sf(val/9,k,df))
    p=student.sf(u.min(1)/3,115)
    return pd.DataFrame({'independent_left':u[:,0],'independent_right':u[:,1],'max_difference':np.max(abs(u-orig),1),
                          'split_p_bound':p,'split':(p<.025).astype(int),'span_p_bound':worst,'whole':(worst<.025).astype(int)})
if __name__=='__main__':
    Y,R,U,load,pairs,delta=data()
    a=test(np.vstack([Y,delta]),np.arange(150,1051,50))
    d=pd.concat([a]+[test(y[None,:],s) for s,y in zip(range(100,1101,50),load)],ignore_index=True)
    z=pd.concat([pd.read_csv(out/k) for k in ('measured.csv','increments.csv','loads.csv')],ignore_index=True)
    assert (z.split==d.split).all()
    d['set']=np.repeat(['state','increment','load'],[20,115,21])
    d['row']=d.groupby('set').cumcount()+1
    d['sites']=np.r_[np.repeat([1,2,3,4],5),pairs.sites,np.ones(21)].astype(int)
    d['historical']=z.screened
    print('maximum error',d.max_difference.max())
    print(d.groupby(['set',d.sites>1])[['historical','whole','split']].sum())
    print(d[(d.historical==1)&(d.sites>1)&(d.whole==0)].row)
    d.to_csv(out/'independent.csv',index=False)
    for n in [3,5,7,9,11,15]:
        c=test(np.vstack([Y,delta]),np.arange(150,1051,50),n)
        print(n,c.whole[:5].sum(),c.whole[5:20].sum(),c.whole[20:].values[pairs.sites==1].sum(),c.whole[20:].values[pairs.sites>1].sum())
