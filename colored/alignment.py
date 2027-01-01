"""Stress test only. An unknown join needs the separate-view procedure."""
from compare import *
def check():
    d=pd.read_csv(base/"extension/ma2019_aggregate.csv")
    Y=-1000*d.sum_du_mm.to_numpy().reshape(-1,241)
    U=-1000*d.sum_uD_mm.to_numpy().reshape(-1,241)
    dy=np.array([U[j]-U[i] for i in range(20) for j in range(i+1,20) if (i<5)==(j<5)])
    H=Adaptive()
    response=H.evaluate(np.vstack([Y,dy]))
    t=pd.read_csv(base/'shallow/tables/measured.csv').iloc[:135][['type','start','stop','sites','final']].rename(columns={'final':'old'})
    t['adaptive']=response['final']
    t.to_csv(out/'registration_stress.csv',index=False)
    print(t.groupby(['type',t.sites>1])[['old','adaptive']].sum())
    print(np.where(response['final'][:20])[0]+1)
if __name__=='__main__':check()
