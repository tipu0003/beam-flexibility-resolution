"""Run from anywhere after placing the CSVs at the documented paths."""
import os,sys
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import numpy as np,pandas as pd
from scipy.signal import lfilter
from adaptive import Adaptive,LOAD
from spherical import Spherical
import concurrent.futures as cf
here=Path(__file__).resolve().parent
base=here.parent
sys.path.insert(0,str(base/'shallow'))
from detector import ProfileTest
out=here/'tables'
out.mkdir(exist_ok=True)

def errors(rng,n,r):
    z=rng.normal(size=(n,241))
    z[:,0]/=np.sqrt(1-r*r)
    return lfilter([np.sqrt(1-r*r)],[1.,-r],z,axis=1)

def prepare(name):
    if name=='fresh':
        g=pd.read_csv(here/'transport.csv')
        assert len(g)==264 and len(g.drop_duplicates(['first','second','depth']))==264
        assert (g.elements==96000-4*g.kerf*(10+g.depth.clip(lower=0))).all()
        assert (g.left_N+g.right_N-19*1177.2).abs().max()<.02
        assert len(set(g['first']))==48
        for f in [base/'shallow/held.csv',*[base/'resolution_checks'/v for v in ('followup.csv','registered.csv','slot.csv')]]:
            assert not (set(g['first'])&set(pd.read_csv(f)['first']))
    else:
        g=pd.read_csv(base/'resolution_checks/registered.csv' if name=='archive12' else base/'shallow/held.csv')
    v=pd.read_csv(base/'resolution_checks/slot.csv')
    intact={k:v.query('depth==0 & elements_per_mm==2 & kerf==@k').iloc[0,8:].to_numpy(float) for k in [1,2]}
    return g,intact

def tasks(name):
    g,_=prepare(name)
    n=dict(fresh=1000,stress=400,archive12=2000,archive24=2000)[name]
    rng=np.random.default_rng(dict(fresh=6204316,stress=321572,archive12=54017,archive24=912603)[name])
    rho=dict(fresh=[0,.5,.75],stress=[0,.25,.5,.75],archive12=[0,.5],archive24=[0,.5])[name]
    for row in g.itertuples():
        if name=='stress' and row.depth not in [-1,4]:continue
        for r in rho:
            state=rng.bit_generator.state
            errors(rng,n,r)
            yield row.Index,n,r,state
def init(name):
    global a,ref,test,old,oracle
    a,ref=prepare(name)
    test=Adaptive()
    old=ProfileTest()
    oracle={0:test.white,.25:Spherical(.25,.01),.5:Spherical(.5,.01),.75:Spherical(.75,.01)}
def work(par):
    i,n,r,state=par
    row=a.iloc[i]
    z=1000*row.iloc[8:].to_numpy(float)-1000*ref[row.kerf]
    rng=np.random.default_rng()
    rng.bit_generator.state=state
    e=errors(rng,n,r)
    outrows=[]
    for sd in ([35,70,105] if n==400 else [70]):
        y=z+sd*e
        o=old.evaluate(y,250)
        w=test.evaluate(y,250)
        op=o['final'];p=w['final']
        h=oracle[r].evaluate(y)
        outrows.append(dict(first=int(row['first']),second=int(row.second),kerf=int(row.kerf),
                       opposite=(row['first']-600)*(row.second-600)<0,depth=int(row.depth),
                       rho=r,sigma=sd,n=n,old=op.sum(),half=o['half'].sum(),whole9=o['whole9'].sum(),
                       spectral=o['dct'].sum(),ungated=o['ungated'].sum(),signed=o['signed'].sum(),
                       given_rho=h.sum(),floor=w['floor'].sum(),local=w['adaptive_only'].sum(),
                       edge=w['high_only'].sum(),final=p.sum(),lost=(op&~p).sum(),added=(p&~op).sum(),
                       estimate=np.mean(w['lag_median'])))
    return outrows
def run(name):
    rows=[]
    with cf.ProcessPoolExecutor(int(os.getenv('WORKERS',4)),initializer=init,initargs=(name,)) as pool:
        for i,block in enumerate(pool.map(work,tasks(name),chunksize=3)):
            rows+=block
            if i%48==47:print(name,i+1,flush=True)
    g=pd.DataFrame(rows)
    if name!='fresh':
        path=dict(stress='stress',archive12='development',archive24='validation')[name]
        z=pd.read_csv(base/'shallow/tables'/(path+'.csv'))
        for k in ['first','second','depth','rho']+(['sigma'] if name=='stress' else []):
            assert np.array_equal(z[k].values,g[k].values)
        np.testing.assert_array_equal(z.final.values,g.old.values)
    assert (g.final==g.old+g.added-g.lost).all()
    g.to_csv(out/(name+'.csv'),index=False,float_format='%.10g')
    table=g.groupby(['kerf','sigma','rho','depth'])[list(g.columns[7:-1])].sum()
    table.to_csv(out/(name+'_summary.csv'))
    print(table[['n','old','given_rho','final','lost','added']].to_string(),flush=True)
    rng=np.random.default_rng(37028)
    b=[]
    for key,d in g[g.depth.isin([-1,4])].groupby(['kerf','sigma','rho','depth']):
        estimates=0
        for _,q in d.groupby('opposite'):
            a=q[['old','final']].to_numpy()
            estimates=estimates+a[rng.integers(0,len(q),(30000,len(q)))].sum(1)
        estimates=100*estimates/d.n.sum()
        delta=estimates[:,1]-estimates[:,0]
        b.append([*key,*np.quantile(delta,[.025,.975]),*np.quantile(estimates[:,1],[.025,.975])])
    pd.DataFrame(b,columns='kerf sigma rho depth lower_gain upper_gain lower_final upper_final'.split()).to_csv(out/(name+'_intervals.csv'),index=False)
if __name__=='__main__':
    for tag in (sys.argv[1:] or ['archive24','archive12','stress','fresh']):run(tag)
