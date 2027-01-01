"""One exposure, four concurrent lines. Additional simulation after single-line analysis."""
from compare import *
def trial(p):
    i,ri=p
    r=[0,.5,.75][ri]
    g,ref=data
    row=g.iloc[i]
    z=1000*(row.iloc[9:].to_numpy(float)-ref[row.kerf])
    n=500
    rng=np.random.default_rng([784306,i,ri])
    common=errors(rng,n,r)
    private=errors(rng,n*4,r).reshape(4,n,241)
    records=[]
    for c in [0,.25,.50]:
        err=70*(np.sqrt(c)*common+np.sqrt(1-c)*private)
        one=z+err[0]
        avg=z+err.mean(0)
        base=old.evaluate(one)['final']
        u=test.evaluate(one)['final']
        w=test.evaluate(avg)['final']
        records.append(dict(series=row.series,kerf=row.kerf,first=row['first'],second=row.second,opposite=(row['first']-600)*(row.second-600)<0,depth=row.depth,rho=r,c=c,n=n,old=base.sum(),single=u.sum(),four=w.sum(),lost=(base&~w).sum(),added=(~base&w).sum()))
    return records
def initlines():
    global data,test,old
    g,ref=prepare('fresh')
    a,_=prepare('archive24')
    assert list(a)==list(g)
    g=pd.concat([g.assign(series='new'),a.assign(series='archived')],ignore_index=True)
    g=g[g.depth.isin([-1,4,7,10])].reset_index(drop=True)
    g=g[['series']+list(g)[:-1]]
    assert g.shape==(288,250)
    data=(g,ref)
    test=Adaptive()
    old=ProfileTest()
if __name__=='__main__':
    with cf.ProcessPoolExecutor(int(os.getenv("WORKERS",5)),initializer=initlines) as pool:
        tbl=pd.DataFrame([row for block in pool.map(trial,[(i,r) for i in range(288) for r in range(3)],chunksize=5) for row in block])
    assert (tbl.four==tbl.old+tbl.added-tbl.lost).all()
    tbl.to_csv(out/'lines.csv',index=False)
    cols=['series','kerf','rho','c','depth']
    tbl.groupby(cols)[['n','old','single','four','lost','added']].sum().to_csv(out/'lines_summary.csv')
    rng=np.random.default_rng(280131)
    results=[]
    for key,d in tbl[tbl.depth.isin([-1,4])].groupby(cols):
        v=0
        for _,q in d.groupby('opposite'):
            a=q[['old','single','four']].to_numpy()
            v+=a[rng.integers(0,len(q),(30000,len(q)))].sum(1)
        v=100*v/d.n.sum()
        results.append([*key,*np.quantile(v[:,2]-v[:,0],[.025,.975]),*np.quantile(v[:,2]-v[:,1],[.025,.975])])
    pd.DataFrame(results,columns=cols+['vs_old_low','vs_old_high','vs_single_low','vs_single_high']).to_csv(out/'lines_intervals.csv',index=False)
