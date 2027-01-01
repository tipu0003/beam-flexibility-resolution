"""Run paired numerical comparisons. Run with --lab after extracting the thesis data."""
from detector import ProfileTest,DIRECTION
from dct_bound import thresholds
from pathlib import Path
import sys, numpy as np, pandas as pd
here=Path(__file__).resolve().parent
root=here.parent/'resolution_checks'
out=here/'tables'
out.mkdir(exist_ok=True)
sys.path.insert(0,str(root))
from registered import legacy,ar
KEYS=('prior','whole9','half','ungated','dct','joint','signed','final')
def _lab(root, out, test):
    d = pd.read_csv(root.parent/'extension'/'ma2019_aggregate.csv')
    U = -1000*d.sum_uD_mm.values.reshape(20, 241)
    y = -1000*d.sum_du_mm.values.reshape(20, 241)
    depths = d.iloc[::241, 2:6].to_numpy()
    i, j = np.triu_indices(20, k=1)
    same = (i < 5) == (j < 5)
    i, j = i[same], j[same]
    count = (depths[i] != depths[j]).sum(axis=1)
    records = pd.DataFrame(test.evaluate(np.vstack([y, U[j]-U[i]])))
    records['type'] = np.r_[np.repeat('profile', 20), np.repeat('increment', len(i))]
    records['start'] = np.r_[np.zeros(20, int), i+1]
    records['stop'] = np.r_[np.arange(1, 21), j+1]
    records['sites'] = np.r_[(depths != 0).sum(axis=1), count]
    load = -1000*pd.read_csv(root.parent/'ma2017_differences.csv').delta_u_mm.values.reshape(21, 241)
    loads = []
    for x, arr in zip(range(100, 1101, 50), load):
        item = pd.DataFrame(ProfileTest(loads=[x]).evaluate(arr))
        item['type'] = 'single_load'
        item['load_mm'] = x
        loads.append(item)
    records = pd.concat([records, *loads], ignore_index=True)
    records.to_csv(out/'measured.csv', index=False, float_format='%.9g')
    print(records.groupby(['type', records.sites > 1])[list(KEYS)].sum().to_string(), flush=True)
    print(records.groupby(['type', records.sites > 1]).size(), flush=True)


def suite(mode):
    z=pd.read_csv(root/'registered.csv' if mode=='development' else here/'held.csv')
    assert len(z)==len(z.drop_duplicates(['first','second','depth']))==(72 if mode=='development' else 144)
    assert ((z.elements==96000-4*(10+np.maximum(z.depth,0)))).all()
    print(mode,'max force discrepancy N',abs(z.left_N+z.right_N-19*1177.2).max(),flush=True)
    assert max(abs(z.left_N+z.right_N-19*1177.2))<.02
    a=pd.read_csv(root/'slot.csv')
    v=a.query('depth==0 & elements_per_mm==2 & kerf==1').iloc[0,8:].to_numpy(dtype=float)
    test=ProfileTest()
    rng=np.random.default_rng(54017 if mode=='development' else 912603)
    rows=[]
    for r,y in zip(z.itertuples(),z.iloc[:,8:].to_numpy()):
        for rho in (0.,.5):
            Y=1000*y-1000*v+70*ar(rng,2000,rho)
            q=test.evaluate(Y,256)
            old=legacy(Y)[:,2].astype(bool)
            oldloss=(old&~q['final']).sum()
            rows.append(dict(first=r.first,second=r.second,depth=r.depth,opposite=(r.first-600)*(r.second-600)<0,
                             rho=rho,trials=len(Y),screen=old.sum(),**{k:q[k].sum() for k in KEYS},
                             net=(q['final']&~q['prior']).sum(),lost=(q['prior']&~q['final']).sum(),
                             screen_only=oldloss,new_only=(~old&q['final']).sum()))
    g=pd.DataFrame(rows)
    if mode=='development':
        p=pd.read_csv(root/'tables/registered_sims.csv')
        for x,y in zip(['first','second','depth','rho','prior','screen'],['first','second','depth','rho','joint','old']):
            np.testing.assert_array_equal(g[x],p[y])
    assert not g.lost.sum()
    g.to_csv(out/(mode+'.csv'),index=False)
    h=g.groupby(['rho','depth'])[list(g.columns[5:])].sum()
    h.to_csv(out/(mode+'_summary.csv'))
    print(h.to_string(),flush=True)
    a=g.query('depth==4')
    print(a.groupby(['rho','opposite'])[['trials','screen','prior','final']].sum(),flush=True)
    rng=np.random.default_rng(140173)
    boot=[]
    for r,d in a.groupby('rho'):
        sam=0
        for _,df in d.groupby('opposite'):
            m=df[['screen','prior','final']].to_numpy()
            sam=sam+m[rng.integers(0,len(m),(30000,len(m)))].sum(1)
        sam=100*sam/d.trials.sum()
        for n,w in zip(['screen','prior','final','gain_prior','gain_screen'],[*sam.T,sam[:,2]-sam[:,1],sam[:,2]-sam[:,0]]):
            boot.append([r,n,*np.quantile(w,[.025,.975])])
    pd.DataFrame(boot,columns=['rho','measure','lower','upper']).to_csv(out/(mode+'_bootstrap.csv'),index=False)
if __name__=='__main__':
    print('Signed cutoff',DIRECTION)
    if '--lab' in sys.argv:
        _lab(root,out,ProfileTest())
    else:
        np.savetxt(out/'critical.csv',thresholds(),fmt='%.12g',delimiter=',',header='rho_low,rho_high,high_low,F6,F7',comments='')
        suite('development' if '--development' in sys.argv else 'validation')
