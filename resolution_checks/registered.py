"""Development check on published records, then new ANSYS configurations.
Requires a globally aligned survey, unlike the comparison of two separate views.
"""
from scan import *
from scipy.stats import f
def matrix(b=B):
    x=t[1:-1];g=np.c_[x**0,x,b[1:-1]]
    def h(c):return np.minimum(x[:,None],c)-x[:,None]*c
    G=h(t[60:181]);H=h(np.linspace(.25,.75,9)[1:-1])
    Z=[];r=[]
    for i in range(120):
        T=np.c_[g,G[:,i:i+2]]
        q=np.linalg.qr(T)[0]
        U,S,V=np.linalg.svd(H-q@(q.T@H),full_matrices=False)
        k=(S>1e-10).sum();r.append(k)
        Z.append(np.c_[q,U[:,:k],np.zeros((239,7-k))])
    assert set(r)=={6,7}
    return np.column_stack(Z),np.array(r)
def globalf(y,M,K,alpha=.005):
    y=y[:,1:-1]
    W=(y@M).reshape(len(y),120,12)
    A=np.sum(W[:,:,:5]**2,2)
    V=np.sum(W[:,:,5:]**2,2)
    F=V/K*(234-K)/((y*y).sum(1)[:,None]-A-V)
    return (F>(f.isf(alpha,K,234-K)*9)).all(1)
def run():
    M,K=matrix()
    threshold=np.sqrt(115/35)*student.isf(.02/12,35)
    print('allocated critical value',threshold)
    g=pd.read_csv(out/'comparison.csv')
    g['joint']=((g[['left','right']].min(1)>threshold)|(g.span_p_bound<.005)).astype(int)
    Y,R,U,load,pairs,dy=data()
    assert (globalf(np.vstack([Y,dy]),M,K)==(g.span_p_bound.values[:135]<.005)).all()
    print(g.groupby(['set',g.sites>1])[['historical','whole','split','scan','joint']].sum())
    g.to_csv(out/'registered_records.csv',index=False)
    z=pd.read_csv(root/'registered.csv')
    assert len(z)==72 and np.max(abs(z.left_N+z.right_N-19*1177.2))<.02
    P=archive()
    rng=np.random.default_rng(54017)
    n=2000;rows=[]
    for row,m in zip(z.itertuples(),z.iloc[:,8:].to_numpy()):
        opposite=(row.first-600)*(row.second-600)<0
        for rho in [0,.5]:
            y=m*1000-P[2,1,425,775,0]+70*ar(rng,n,rho)
            old=legacy(y)[:,2].astype(bool)
            s=scan(y).min(1)
            w=np.concatenate([globalf(ys,M,K) for ys in np.array_split(y,4)])
            joint=w|(s>threshold)
            rows.append([row.first,row.second,opposite,row.depth,rho,n,old.sum(),(s>cutoff(12)).sum(),w.sum(),
                         joint.sum(),np.sum(old&~joint),np.sum(joint&~old)])
    a=pd.DataFrame(rows,columns=['first','second','opposite','depth','rho','n','old','scan','whole005','joint','old_only','joint_only'])
    a.to_csv(out/'registered_sims.csv',index=False)
    print(a.groupby(['opposite','depth','rho'])[['n','old','scan','joint']].sum())
    print(a.groupby(['depth','rho'])[['n','old','scan','joint']].sum())
if __name__=='__main__':run()
