"""Check a previously fixed four-line scenario on 24 further finite element layouts."""
from compare import *
def initialize():
    global model, before, ar, g, z
    model=Adaptive()
    before=ProfileTest()
    ar={r:np.linalg.cholesky(r**np.abs(np.subtract.outer(np.arange(241),np.arange(241)))) for r in [0,.5,.75]}
    fresh,intacts=prepare("fresh")
    g=pd.read_csv(here/'confirmation.csv')
    assert len(g)==96 and g['first'].nunique()==24 and (g.kerf==1).all()
    assert g.groupby('first').depth.apply(list).apply(lambda h:h==[-1,4,7,10]).all()
    for d in [fresh,pd.read_csv(base/'shallow/held.csv'),*[pd.read_csv(base/'resolution_checks'/v) for v in ('followup.csv','registered.csv','slot.csv')]]:
        assert set(g['first']).isdisjoint(d['first'])
    assert (g.elements==96000-4*(10+g.depth.clip(lower=0))).all()
    assert (g.left_N+g.right_N-19*1177.2).abs().max()<.02
    z=(g.iloc[:,8:].to_numpy()-intacts[1])*1000

def paired(par):
    i,j=par
    r=[0,.5,.75][j]
    n=1000
    u,v=np.random.default_rng([590814,i,j]).normal(size=(2,n,241))@ar[r].T
    # Per-line variance one. Covariance of the mean and line 1 equals the variance of the mean.
    w=(1+3*.25)/4
    x=z[i]+70*u
    y=z[i]+70*(w*u+np.sqrt(w-w*w)*v)
    a=before.evaluate(x)['final']
    b=model.evaluate(x)['final']
    d=model.evaluate(y)['final']
    row=g.iloc[i]
    return dict(first=int(row['first']),second=int(row.second),opposite=(row['first']-600)*(row.second-600)<0,
                depth=int(row.depth),rho=r,n=n,old=a.sum(),single=b.sum(),four=d.sum(),lost=(a&~d).sum(),added=(d&~a).sum())

if __name__=='__main__':
    with cf.ProcessPoolExecutor(int(os.getenv('WORKERS',5)),initializer=initialize) as pool:
        t=pd.DataFrame(list(pool.map(paired,[(i,j) for i in range(96) for j in range(3)],chunksize=4)))
    assert (t.four==t.old+t.added-t.lost).all()
    t.to_csv(out/'confirmation.csv',index=False)
    a=t.groupby(['rho','depth'])[['n','old','single','four','lost','added']].sum()
    print(a)
    a.to_csv(out/'confirmation_summary.csv')
    rng=np.random.default_rng(405870)
    b=[]
    for key,d in t.groupby(['rho','depth']):
        v=0
        for _,q in d.groupby('opposite'):
            m=q[['old','single','four']].to_numpy()
            v+=m[rng.integers(0,len(q),(30000,len(m)))].sum(1)
        v=100*v/d.n.sum()
        b.append([*key,*np.quantile(v[:,2]-v[:,0],[.025,.975]),*np.quantile(v[:,2]-v[:,1],[.025,.975]),*np.quantile(v[:,2],[.025,.975])])
    pd.DataFrame(b,columns=['rho','depth','vs_old_low','vs_old_high','vs_single_low','vs_single_high','four_low','four_high']).to_csv(out/'confirmation_intervals.csv',index=False)
