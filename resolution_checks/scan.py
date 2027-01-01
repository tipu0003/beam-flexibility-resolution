"""Signed scan over the two open half spans and numerical transfer test."""
import numpy as np, pandas as pd
from scipy.stats import t as student
from check import out,root,stats,data,t,B,bending,legacy
from external import ar, archive, field

def cutoff(n):return np.sqrt(115/35)*student.isf(.025/n,35)
def scan(Y,g=B,n=12,offset=0):
    q=[]
    for side in (0,1):
        sl=slice(1,120) if side==0 else slice(239,120,-1)
        z=t[1:120]
        X=np.linalg.qr(np.c_[z**0,z,g[sl]])[0]
        E=Y[:,sl]-(Y[:,sl]@X)@X.T
        c=np.linspace(.25,.5,n,endpoint=False)+offset
        H=np.minimum(z[:,None],c)-z[:,None]*c
        H-=X@(X.T@H)
        H/=np.linalg.norm(H,axis=0)
        u=E@H
        a=np.max(u,axis=1)
        denom=np.linalg.norm(E-a[:,None]*H[:,u.argmax(1)].T,axis=1)
        q.append(np.sqrt(115)*a/np.maximum(denom,1.e-14))
    return np.column_stack(q)
def study():
    Y,R,U,load,pairs,dy=data()
    def batch(y,b):
        S=scan(y,b)
        return pd.DataFrame(dict(left=S[:,0],right=S[:,1],scan=(S.min(1)>cutoff(12)).astype(int),
                                 shifted=(scan(y,b,offset=12.5/1200).min(1)>cutoff(12)).astype(int)))
    z=np.vstack([Y,dy])
    tbl=pd.concat([batch(z,B)]+[batch(y[None,:],bending(s)) for y,s in zip(load,range(100,1101,50))],ignore_index=True)
    g=pd.concat([pd.read_csv(out/'independent.csv'),tbl],axis=1)
    print('threshold',cutoff(12))
    print(g.groupby(['set',g.sites>1])[['historical','whole','split','scan','shifted']].sum())
    print(g[:10][['left','right','scan']].round(3).to_string(index=False))
    print('agreement',np.sum((g.historical==1)&(g.scan==0)&(g['set']=='state')))
    print('reference alternatives',[(S.min(1)>cutoff(12)).sum() for S in [scan(Y,bending(np.arange(100,1101,50))),scan(U-R),np.vstack([scan(y[None,:],b) for y,b in zip(Y,R)])]])
    print('stress',pairs.assign(scan=tbl.scan[20:135].values).groupby(['sites','opposite']).scan.sum())
    g.to_csv(out/'comparison.csv',index=False)
    rows=[]
    for n in [5,6,10,12,15,20,30,60]:
        W=scan(z,n=n).min(1)>cutoff(n)
        rows.append([n,cutoff(n),sum(W[:5]),sum(W[5:20]),sum(W[20:][pairs.sites==1]),sum(W[20:][pairs.sites>1])])
    pd.DataFrame(rows,columns=['knots','cutoff','single','multiple','one_change','several_changes']).to_csv(out/'density.csv',index=False)

def simulations():
    P=archive()
    new=pd.read_csv(root/'followup.csv')
    assert len(new)==84 and len(new.drop_duplicates(['first','second','depth']))==84
    assert np.max(abs(new.left_N+new.right_N-19*1177.2))<.02
    print('force residual',np.max(abs(new.left_N+new.right_N-19*1177.2)))
    n=2000;rows=[]
    for setname,seed in [('new',541617),('nominal',17931),('development',110372)]:
        rng=np.random.default_rng(seed)
        if setname=='new':
            cases=[(2,1,s.first,s.second,s.depth,y*1000-P[2,1,425,775,0]) for s,y in zip(new.itertuples(),new.iloc[:,8:].to_numpy())]
        else:
            cases=[(k,w,a,b,d,field(P,k,w,a,b,d)) for k,w,a,b,d in sorted(P) if d!=0 and ((a==425)==(setname=='nominal'))]
        cache={}
        for k,w,a,b,d,y in cases:
            for r in [0,.5]:
                key=(k,w,a,b,r)
                if setname=='development':
                    if key not in cache:cache[key]=ar(rng,n,r)
                    e=cache[key]
                else:e=ar(rng,n,r)
                Y=y+70*e
                h=legacy(Y)[:,2].astype(bool)
                mid=stats(Y)[1].astype(bool)
                s=scan(Y).min(1)>cutoff(12)
                rows.append([setname,w,k,a,b,d,r,n,h.sum(),mid.sum(),s.sum(),np.sum(h&~s),np.sum(~h&s)])
    D=pd.DataFrame(rows,columns=['set','width','permm','first','second','depth','rho','n','old','fixed','scan','only_old','only_scan'])
    D.to_csv(out/'simulation.csv',index=False)
    old=pd.read_csv(out/'locations.csv')
    joined=D[D.set=="development"].merge(old,on=["first","second","rho","depth"],validate="one_to_one")
    assert len(joined)==len(old) and (joined.fixed==joined.reject).all()
    a=D.query('set=="new"')
    print(a.groupby(['depth','rho'])[['n','old','fixed','scan','only_old','only_scan']].sum())
    print(a.groupby(['depth','rho']).scan.agg(['min','max']))
if __name__=='__main__':
    study()
    simulations()
