"""Fixed ANSYS test suite and synthetic boundary checks."""
import numpy as np,pandas as pd
from scipy.signal import lfilter
from check import stats,t,B,root,out,student
def ar(rng,n,r):
    E=rng.normal(size=(n,len(t)))
    E[:,0]/=np.sqrt(1-r*r)
    return lfilter([np.sqrt(1-r*r)],[1.,-r],E,axis=1)
def archive():
    a=pd.read_csv(root/'slot.csv')
    assert len(a)==76
    print('force balance max N',np.max(abs(a.left_N+a.right_N-19*1177.2)))
    assert np.max(abs(a.left_N+a.right_N-19*1177.2))<.02
    Z=a.iloc[:,8:].to_numpy()*1000
    P={(row.elements_per_mm,row.kerf,row.first,row.second,row.depth):y for row,y in zip(a.itertuples(),Z)}
    return P
def field(P,k,w,a,b,d):return P[k,w,a,b,d]-P[k,w,425,775,0]
def run():
    P=archive()
    mesh=[]
    for w,k in [(1,2),(2,1)]:
        for d in [-1,1,2,4,7,10]:
            z=field(P,k,w,425,775,d)
            v=field(P,k*2,w,425,775,d)
            mesh.append((w,1/k,d,z[120],v[120],np.max(abs(z-v)),100*np.max(abs(z-v))/np.max(abs(v))))
    df=pd.DataFrame(mesh,columns=['slot_mm','coarse_mm','depth','coarse_um','fine_um','max_change_um','change_relative_peak_pct'])
    print(df.round(3).to_string(index=False))
    df.to_csv(out/'mesh.csv',index=False)
    rng=np.random.default_rng(110372)
    n=2000;rec=[]
    for a,b in sorted(set((a,b) for k,w,a,b,d in P if a!=425)):
        for r in [0,.5]:
            eps=70*ar(rng,n,r)
            for d in [-1,1,2,4,7,10]:
                y=field(P,2,1,a,b,d)
                T,D=stats(y+eps)
                rec.append((a,b,d,r,n,int(D.sum()),np.median(T[:,0]),np.median(T[:,1])))
    g=pd.DataFrame(rec,columns=['first','second','depth','rho','trials','reject','left_median','right_median'])
    g.to_csv(out/'locations.csv',index=False)
    print(g.groupby(['depth','rho']).reject.agg(['min','sum','max']))
    print(g.pivot(index=['first','second'],columns=['rho','depth'],values='reject'))
    # Least-favourable variance direction in a null half. Student law after inflation.
    rng=np.random.default_rng(7214094); q=t[121:240]
    V=np.linalg.qr(np.c_[q**0,q,B[121:240]])[0]
    h=np.minimum(q,.625)-q*.625;h-=V@(V.T@h);h/=np.linalg.norm(h)
    counts=[]
    for lam in [1,4,9,16]:
        count=0
        for _ in range(25):
            Z=rng.normal(size=(4000,len(h)))
            Z+=((np.sqrt(lam)-1)*(Z@h))[:,None]*h
            W=np.zeros((4000,241));W[:,121:240]=Z
            W[:,1:120]=1e4*np.minimum(t[1:120],.375)+rng.normal(size=(4000,119))
            count+=int(stats(W)[1].sum())
        counts.append([lam,count,100000,student.sf(3*student.isf(.025,115)/np.sqrt(lam),115)])
    print(counts)
    pd.DataFrame(counts,columns=['kappa','alarms','trials','probability']).to_csv(out/'boundary.csv',index=False)
if __name__=='__main__':run()
