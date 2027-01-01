"""Sensitivity checks after the main numerical evaluation. No parameter changes."""
from evaluate import *
from scipy.stats import norm
a=pd.read_csv(here/'held.csv')
b=pd.read_csv(root/'slot.csv')
v=b.query('depth==0 & elements_per_mm==2 & kerf==1').iloc[0,8:].to_numpy(dtype=float)
t=ProfileTest()
rows=[]
rng=np.random.default_rng(321572)
for r,m in zip(a.itertuples(),a.iloc[:,8:].to_numpy()):
    if r.depth not in [-1,4]:continue
    for rho in [0,.25,.5,.75]:
        e=ar(rng,400,rho)
        for sd in [35,70,105]:
            q=t.evaluate((m-v)*1000+sd*e,200)
            rows.append([r.first,r.second,r.depth,rho,sd,len(e),q['prior'].sum(),q['final'].sum(),(q['final']&~q['prior']).sum()])
g=pd.DataFrame(rows,columns='first second depth rho sigma n prior final increase'.split())
g.to_csv(out/'stress.csv',index=False)
g=g.groupby(['depth','rho','sigma'])[['n','prior','final','increase']].sum()
g.to_csv(out/'stress_summary.csv')
print(g)
