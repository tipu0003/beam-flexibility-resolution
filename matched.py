"""Sparse comparators use the exact same new FE cases, separate seeds and two scans."""
from pivot_study import *
from analyse import blocks, t as gauges,grid,index
def compare(N=5000):
    rows=[]
    for i,(kind,k,c,w,h,beta,b,y,err) in enumerate(list(cases())+list(extra_cases())):
        if kind not in ('spring','null2','external','holdout','p1200','p2400'):continue
        rng=np.random.default_rng([4865,i])
        g=index(b,gauges);j=index(b,grid)
        R,K,C=blocks(b)
        for reps in [1,64]:
            sig=.2/np.sqrt(reps)
            X=rng.normal(size=(2,N,len(g)+3))*np.sqrt(2)*sig
            p,e=X[:,:,2:-1]-X[:,:,0,None]*(1-gauges)-X[:,:,1,None]*gauges
            Y=(y[g]+p)@R.T
            a=Y[:,0]+Y[:,1]
            V=np.divide(Y[:,1],a,out=np.full(N,.5),where=a>0)
            s=np.clip(np.rint(V*200),52,148).astype(int)-52
            q=y[j[s]]+X[1,:,-1]-X[1,:,0]*(1-grid[s])-X[1,:,1]*grid[s]
            u=np.einsum('ijk,ik->ij',K[s],np.column_stack((e+y[g],q)))
            ok=(u[:,:2]>norm.isf(.05)*sig*np.sqrt(C[s].diagonal(axis1=1,axis2=2)[:,:2])).all(1)
            rows.append([kind,k,reps,N,ok.sum()])
    df=pd.DataFrame(rows,columns='group case reps N reject'.split())
    df.to_csv(out/'scan_matched.csv',index=False)
    print(df.pivot_table(index='group',columns='reps',values='reject')/N)
if __name__=='__main__':compare()
