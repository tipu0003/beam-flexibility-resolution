"""Check slope-change t statistics via a virtual force and direct least squares."""
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import t
L=1200.
def loadshape(x,forces):
    # Unit-load virtual work on 5 mm intervals. Integrate quadratic products exactly.
    xg=(np.arange(240)[:,None]+.5*(1+np.array([-1,1])/np.sqrt(3))).ravel()*5
    def moment(c):
        a=np.atleast_1d(c)[:,None]
        return (1.-a/L)*xg-np.maximum(xg-a,0)
    return (2.5*120*9.81)*moment(x)@np.sum(moment(forces),axis=0) # common EI factor immaterial
def evaluate(Y,forces):
    vals=[];places=[]
    for sign in [1,-1]:
        idx=np.arange(1,120) if sign==1 else np.arange(121,240)
        x=5.*idx
        H=np.c_[np.ones(len(x)),x,loadshape(x,forces)]
        H=H/np.linalg.norm(H,axis=0)
        count=np.arange(300,600,25)
        if sign<0:count=1200-count
        ts=[]
        for a in count:
            col=-np.maximum(x-a,0)
            A=np.c_[H,col/np.linalg.norm(col)]
            coef,SSE,rank,_=np.linalg.lstsq(A,Y[:,idx].T,rcond=None)
            assert rank==4
            sd=np.sqrt(SSE/115*np.linalg.inv(A.T@A)[3,3])
            ts.append(coef[3]/sd)
        vals.append(np.max(ts,axis=0))
        places.append(count[np.argmax(ts,axis=0)])
    return np.array(vals+places).T
def run(root):
    ma=pd.read_csv(root/'extension/ma2019_aggregate.csv')
    old=pd.read_csv(root/'ma2017_differences.csv')
    Y=-ma.sum_du_mm.to_numpy().reshape(20,241)*1000
    U=-ma.sum_uD_mm.to_numpy().reshape(20,241)*1000
    depth=ma.iloc[::241,2:6].to_numpy()
    single=-old.delta_u_mm.to_numpy().reshape(21,241)*1000
    records=[('profile',0,j+1,np.count_nonzero(d),Y[j]) for j,d in enumerate(depth)]
    for i,j in combinations(range(20),2):
        if (i<5)==(j<5):
            records.append(('change',i+1,j+1,np.count_nonzero(depth[j]-depth[i]),U[j]-U[i]))
    vals=evaluate(np.vstack([x[-1] for x in records]),np.arange(150,1051,50))
    for j,x in enumerate(range(100,1101,50)):
        records.append(('load',0,x,1,single[j]))
        vals=np.vstack([vals,evaluate(single[j:j+1],[x])])
    tab=pd.DataFrame([(*x[:-1],*z) for x,z in zip(records,vals)],columns=['type','from','to','sections','left','right','lx','rx'])
    tab['multiple']=tab.sections>1
    h=np.sqrt(115/35)*t.isf(.025/12,35)
    print('Threshold',h)
    tab['score']=tab[['left','right']].min(axis=1)
    tab['positive']=tab.score>h

    print(tab.groupby(['type','multiple']).agg(n=('score','size'),positive=('positive','sum'),minsc=('score','min'),maxsc=('score','max')))
    loc=Path(__file__).resolve().parent/'tables'
    tab.to_csv(loc/'direct.csv',index=False)
    other=pd.read_csv(loc/'comparison.csv')
    error=np.abs(tab[['left','right']].values-other[['left','right']].values).max()
    print("Max score difference",error)
    assert error<1e-8 and (tab.positive==other.scan.astype(bool)).all()

if __name__=='__main__':
    run(Path(__file__).resolve().parents[1])
