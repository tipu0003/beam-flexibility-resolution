"""Independent cellwise least-squares check on measured records and secondary span/sampling checks.
All positions here are in mm. No calls to the accelerated projections or to Pivot.
"""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t as student,f as fisher
here=Path(__file__).resolve().parent
out=here/'tables'
def verify(x,Y,width,window=5):
    # Evaluate the elastic reference by virtual work (exact integral of two lines).
    loads=np.arange(150,1051,50)
    nodes=np.unique(np.r_[x,loads,0,1200])/1200
    t=x/1200
    g=lambda a,b:np.minimum(a,b)-a*b
    M=g(loads[:,None]/1200,nodes).sum(axis=0)
    m=g(t[:,None],nodes)
    b=((2*M[:-1]*m[:,:-1]+M[:-1]*m[:,1:]+M[1:]*m[:,:-1]+2*M[1:]*m[:,1:])*np.diff(nodes)/6).sum(axis=1)
    X=np.c_[np.ones(len(t)),t,b]
    def res(A,V):
        return V-A@np.linalg.lstsq(A,V,rcond=None)[0]
    E=0;d0=0
    for k in [x<=300,x>900]:
        E+=np.sum(res(X[k],Y[k])**2,axis=0)
        d0+=k.sum()-3
    cols=[];counts=[];rss=[];fits=[];pall=[]
    cells=x[(x>=300)&(x<=900)]
    for j,l in enumerate(cells[:-1]):
        r=cells[j+1] if window==5 else l+window
        if r>900:break
        k=(x<=l)|(x>=r)
        A=np.c_[X,g(t,l/1200),g(t,r/1200)][k]
        R=res(A,Y[k,:])
        e=np.sum(R**2,axis=0)
        d=k.sum()-5
        H=res(A,-np.maximum(width/2-np.abs(x[k]-(l+r)/2),0)**2)
        assert np.linalg.norm(H)>0
        z=(H/np.linalg.norm(H))@R
        T=z*np.sqrt((d-1)/(e-z*z))
        F=(e-E)*d0/((d-d0)*E)
        pv=np.minimum(1,np.minimum(student.sf(T,d-1)/.80,fisher.sf(F,d-d0,d0)/.20))
        pall.append(pv);cols.append(pv<.025);rss.append(e)
        if window==5:
            fits.append(Y-R)
    return np.vstack(cols).all(axis=0),np.vstack(pall).max(axis=0),np.sqrt(np.min(rss,axis=0)/len(x)),np.array(fits),np.argmin(rss,axis=0)
def run():
    a=pd.read_csv(here/'ma2019_aggregate.csv')
    Y=-a.sum_du_mm.values.reshape(20,241).T*1000
    x=np.arange(241)*5
    e,p,rmse,_,j=verify(x,Y,42)
    g=pd.read_csv(out/'notches.csv').query('shape=="19" & rho==0 & width==42').copy()
    assert (g.spread==e).all() and abs(g.pvalue-p).max()<1.e-8
    for code,k in [('even',(x%10==0)),('odd',(x%10==5)|np.isin(x,[0,300,900,1200]))]:
        g[code]=verify(x[k],Y[k],42)[0].astype(int)
    g['min_rms_um']=rmse
    g['gt60']=(e&verify(x,Y,105,65)[0]).astype(int)
    g['gt60_width150']=(e&verify(x,Y,150,65)[0]).astype(int)
    g['left_best_cell_mm']=300+5*j
    g.to_csv(out/'independent.csv',index=False)
    print(g[['group','new_mm','spread','guard_pass','even','odd','gt60','gt60_width150','min_rms_um']].round(2).to_string(index=False))
    print('Max p difference',abs(g.pvalue-p).max())
if __name__=='__main__':run()
