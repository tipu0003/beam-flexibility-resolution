"""Fixed correlation length, fixed pitch and common stored reference checks."""
from pivot_study import *
def spatial():
    rows=[]
    for i,(kind,k,c,w,h,beta,b,y,err) in enumerate(extra_cases()):
        for n,r in [(600,.5),(1200,np.sqrt(.5)),(600,.25),(1200,0.)]:
            t=np.arange(n+1)/n;step=1200//n
            T=Pivot(t,b[::step],r)
            rng=np.random.default_rng([566889,i,n,int(1000*r)])
            N=2000;cnt=0
            for j in range(4):
                Y=y[::step]+sample(rng,t,500,r)+rng.normal(0,40,(500,2))@np.array([1-t,t])
                cnt+=T.run(Y).sum()
            rows.append([kind,k,n+1,r,3000/n/(-np.log(r)) if r else 0,N,cnt])
    df=pd.DataFrame(rows,columns='kind id stations rho length_mm N reject'.split())
    df.to_csv(out/'spatial.csv',index=False)
    print(df.groupby(['kind','stations','rho'])['reject'].mean()/N,flush=True)
def reuse(m=1):
    rows=[];t=np.arange(601)/600
    for i,(kind,k,c,w,h,beta,b,y,err) in enumerate(extra_cases()):
        if kind!='null2':continue
        T=Pivot(t,b[::2])
        rng=np.random.default_rng([557866,i])
        N=500
        for j in range(64):
            stored=rng.normal(0,.2/np.sqrt(m),len(t))
            Y=y[::2]+rng.normal(0,.2,(N,len(t)))-stored
            rows.append([k,j,N,T.run(Y).sum()])
    df=pd.DataFrame(rows,columns='id reference N reject'.split())
    df.to_csv(out/('reuse.csv' if m==1 else f'reuse{m}.csv'),index=False)
    print((df.reject/N).describe(percentiles=[.5,.90,.95,.99]),flush=True)
if __name__=='__main__':spatial();reuse();reuse(16)
