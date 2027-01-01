from pivot_study import *
from guard import acceptable
def screen():
    rows=[]
    for i,(kind,k,c,w,h,beta,b,y,err) in enumerate(extra_cases()):
        for n,r,model in [(600,0,0),(1200,.5,.5),(600,.5,0),(600,.25,0),(600,.8,0)]:
            t=np.arange(n+1)/n;T=Pivot(t,b[::1200//n],model)
            rng=np.random.default_rng([1778767,i,n,int(100*r)])
            N=1500;cnt=np.zeros(4,int)
            for j in range(3):
                Y=y[::1200//n]+sample(rng,t,500,r)+rng.normal(0,40,(500,2))@np.array([1-t,t])
                ok=acceptable(Y,T)
                yes=T.run(Y)
                cnt+=[yes.sum(),ok.sum(),(ok&yes).sum(),(~ok).sum()]
            rows.append([kind,k,n+1,r,model,N,*cnt])
    df=pd.DataFrame(rows,columns='kind id stations rho assumed N raw eligible guarded abstain'.split())
    df.to_csv(out/'guard.csv',index=False)
    print(df.groupby(['kind','stations','rho'])[['raw','eligible','guarded','abstain']].mean()/N)
if __name__=='__main__':screen()
