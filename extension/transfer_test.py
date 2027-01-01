"""Retrospective checks on Ma's 2017 and 2019 beam data. Run extract_ma_thesis.py first."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
base=here.parent
sys.path.insert(0,str(base))
import numpy as np, pandas as pd
from scipy.stats import t as ts,f
from adaptive import Pivot
from guard import acceptable
from one import whiten
out=here/'tables'
out.mkdir(exist_ok=True)
t=np.arange(241)/240
def bending(loads):
    # Dimensionless Green function of a pin-roller beam. Drop the common factor PL^3/(6EI).
    a=np.atleast_1d(loads)/1200
    m=np.minimum(t[:,None],a);r=1-np.maximum(t[:,None],a)
    return (m*r*(1-m*m-r*r)).sum(axis=1)
def check(y,b,width,rho):
    test=Pivot(t,b,rho,template=width*3000/1200)
    F,T=test.scores(y[None,:]); Z1=ts.sf(T[0],test.df-1);Z2=f.sf(F[0],test.df-test.df0,test.df0)
    pv=np.minimum(1,np.minimum(Z1/.80,Z2/.20))
    j=pv.argmax()
    positive=test.run(y[None,:])[0]
    assert positive==(pv[j]<.025)
    Q=whiten(np.array([np.ones_like(t),t,b]).T,rho)
    U=whiten(y,rho)
    ext=np.concatenate([U[ix]-q@(q.T@U[ix]) for ix,q in test.ext])
    guard=acceptable(y[None,:],test)[0]
    return dict(pvalue=pv[j],spread=int(positive),T=T[0,j],F=F[0,j],n_survive=int((pv>=.025).sum()),guard_pass=int(guard),ext_sd=np.linalg.norm(ext)/np.sqrt(test.df0),ext_r1=np.corrcoef(ext[1:],ext[:-1])[0,1])
def run():
    a=pd.read_csv(here/'ma2019_aggregate.csv')
    c=pd.read_csv(base/'ma2017_differences.csv')
    B19=bending(np.arange(150,1051,50))
    B21=bending(np.arange(100,1101,50))
    rows=[];qc=[]
    y17=-c.delta_u_mm.values.reshape(21,241)*1000
    for (n,i),g in a.groupby(['fig_F','row_id']):
        d=g.iloc[0,2:6].to_numpy()
        y=-g.sum_du_mm.values*1000
        yc=-(g.sum_uD_mm.values-g.sum_uR_mm.values)*1000
        assert np.max(abs(y-yc))<1
        if n==1 and i==4:
            print('Overlap F1(h), RMSE microns',*[np.mean((y-z)**2)**.5 for z in [y17[1:-1].sum(0),y17.sum(0)]])
        qc.append([n,i,np.max(abs(y-yc))])
        for bname,b in [('19',B19),('21',B21),('intact',-g.sum_uR_mm.values)]:
            for width in [42,105]:
                for rho in [0,.25,.5,.75]:
                    q=dict(group=n,step=i,new_mm=d[n-1],shape=bname,width=width,rho=rho)
                    rows.append({**q,**check(y,b,width,rho), 'closure_call':check(yc,b,width,rho)['spread']})
    table=pd.DataFrame(rows)
    table.to_csv(out/'notches.csv',index=False)
    print(table.query('shape=="19" and rho==0 and width==42').round(4).to_string(index=False))
    print(table.groupby(['shape','width','rho','group']).spread.sum().unstack())
    pd.DataFrame(qc,columns=['group','step','max_disagreement_um']).to_csv(out/'closure.csv',index=False)
    print('closure changes',(table.spread!=table.closure_call).sum())
    exp=pd.DataFrame([dict(load_mm=x,rho=r,**check(y,bending(x),42,r)) for x,y in zip(range(100,1101,50),y17) for r in [0,.25,.5,.75]])
    print(exp.groupby('rho')[['spread','guard_pass']].sum())
    exp.to_csv(out/'one_load.csv',index=False)
if __name__=='__main__':run()
