"""Final unknown-scale tests; fixed profile, no reference reuse across trials."""
from scan_power import *
from adaptive import Pivot,student,fisher
import scan_external
class Span60(Extent):
    def __init__(self,t,b):
        # 5 mm or 2.5 mm grids, spatially independent errors only.
        k=int(round(.02*(len(t)-1)))+1
        super().__init__(t,b,k)
        self.df=len(t)-5-(k-1)
    def decide(self,y,e0,d0):
        a=(y@self.M).reshape(len(y),-1,6)
        e=(y*y)@(1-self.exclude.T)-np.einsum('ijk,ijk->ij',a[:,:,:5],a[:,:,:5])
        f=(e-e0[:,None])/(self.df-d0)/(e0[:,None]/d0)
        u=a[:,:,5]
        test=u/np.sqrt(np.maximum(e-u*u,1e-18)/(self.df-1))
        return ((f>fisher.isf(.005,self.df-d0,d0))|(test>student.isf(.02,self.df-1))).all(1)
def block_energy(T,y):
    return sum(np.linalg.norm(y[:,ix]-y[:,ix]@Q@Q.T,axis=1)**2 for ix,Q in T.ext)
def extra_cases():
    d=dict(np.load(root/'scan_external.npz'));ref=fields()['v0_base']*1000
    for tag,n,m,ls,_ in scan_external.configs():
        b=ref if not m else d[tag+'_base']*1000
        for nm,dr,g,_ in ls:
            if nm=='base':continue
            c=g[0][0] if m else int(tag[1:])/1200
            key=tag+'_'+nm
            y=d[key]*1000-b;t=np.arange(n+1)/n
            exact=dr*b+(ideal(t,c,.035,.15)*S if m else 164.0625*(np.minimum(c,t)-c*t))
            yield 'external' if m else 'null2',key,c,.035 if m else 0,.15,dr,b,y,np.max(abs(y-exact))
def run_new(phase=0):
    data=[];models={}
    for i,(group,key,c,w,h,dr,b,y,err) in enumerate(list(cases()) if phase==0 else list(extra_cases())):
        for n,r in ([(600,0)] if phase==0 else [(600,0),(1200,.5)]):
            label=(n,group if group.startswith(('p1','p2')) or group=='external' else 'beam')
            t=np.arange(n+1)/n;step=1200//n
            if label not in models:
                models[label]=(Pivot(t,b[::step],r),Span60(t,b[::step]) if r==0 else None)
            P,H=models[label]
            rng=np.random.default_rng([32091,phase,i,n])
            rep=2000 if not phase else 2500
            if group in ('spring','null2'):rep=5000
            cnt=np.zeros(6,int)
            for start in range(0,rep,500):
                k=min(500,rep-start);Y=y[::step]+sample(rng,t,k,r)+rng.normal(0,40,(k,2))@np.array([1-t,t])
                F,Z=P.scores(Y)
                a=F>P.fcrit;g=Z>P.tcrit
                yes=(a|g).all(1)
                yes60=H.decide(Y,block_energy(P,Y),P.df0) if H else np.zeros(k,bool)
                strict=((F>fisher.isf(.001,P.df-P.df0,P.df0))|(Z>student.isf(.004,P.df-1))).all(1)
                cnt += [yes.sum(),(yes60&yes).sum(),a.all(1).sum(),g.all(1).sum(),yes60.sum(),strict.sum()]
            data.append([group,key,n+1,c,w,h,dr,err,rep,*cnt])
    df=pd.DataFrame(data,columns='group key stations c w h beta error_um N reject gt60 F t alone60 stricter'.split())
    df.loc[df.stations!=601,['gt60','alone60']]=np.nan
    df.to_csv(out/f'pivot{phase}.csv',index=False)
    print(df.groupby(['group','stations']).apply(lambda u:pd.Series({'n':len(u),'error':u.error_um.max(),'point':u.reject.sum()/u.N.sum(),'min':(u.reject/u.N).min(),'gt60':(u.gt60/u.N).mean(),'F':u.F.sum()/u.N.sum(),'strict':u.stricter.sum()/u.N.sum()}),include_groups=False).round(6).to_string(),flush=True)
def sensitivity():
    t=np.arange(601)/600;b=baseline(t)*S;N=6000
    allrows=[]
    for r,used,sig in [(0,0,.2),(0,0,.22),(0,0,.25),(.25,.25,.2),(.5,.5,.2),(.5,0,.2),(.8,.8,.2),(.8,0,.2)]:
        T=Pivot(t,b,used)
        rng=np.random.default_rng(910833)
        for group in ['weak','point','intact','60mm']:
            k=0;j=0;old=0
            for _ in range(N//500):
                c=rng.uniform(.31,.69,(500,1));A=164.0625
                y=sample(rng,t,500,r,sig)+b*rng.uniform(-.03,.03,(500,1))
                if group=='weak':y+=ideal(t,c,.035,.15)*S
                if group=='point':y+=A*(np.minimum(t,c)-t*c)
                if group=='60mm':
                    if r!=0:break
                    H=Span60(t,b)
                    y+=A/2*(np.minimum(t,c-.01)+np.minimum(t,c+.01)-2*c*t)
                q=T.run(y)
                if group=='60mm':j+=(q&H.decide(y,block_energy(T,y),T.df0)).sum()
                k+=q.sum();old+=Test.run(T,y,.2).sum()
            if group=='60mm' and r!=0:continue
            allrows.append([group,r,used,sig,N,k,old,j])
    df=pd.DataFrame(allrows,columns='group rho assumed sigma N pivot raw gt60'.split())
    df.to_csv(out/'pivot_stress.csv',index=False)
if __name__=='__main__':
    import sys
    for phase in (sys.argv[1:] or ['0','1','2']):
        if phase=='2':sensitivity()
        else:run_new(int(phase))
