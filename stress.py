"""Sensitivity of the one-profile result. One independent pair of scans per realization."""
from scan_power import *
from scipy.stats import binomtest
def repeats(n,rng,T,sig=.2,r=0,noise_scale=1,kind='weak'):
    t=T.t
    c=rng.uniform(.31,.69,(n,1))
    beta=rng.uniform(-.025,.025,(n,1))
    A=164.0625
    if kind=='weak':s=ideal(t,c,.035,.15)*S
    elif kind=='point':s=A*(np.minimum(t,c)-t*c)
    elif kind=='intact':s=0.
    elif kind=='narrow':s=ideal(t,c,.0175,.15)*S
    elif kind=='off':s=ideal(t,c,.025,.15)*S
    elif kind=='wider':s=ideal(t,c,.045,.15)*S
    Y=s+beta*baseline(t)*S+sample(rng,t,n,r,sig*noise_scale)
    return T.stats(Y,sig)
def stress(N=4000):
    results=[]
    inputs=[(n,r,r,1,105) for n in (100,200,300,400,600,1200) for r in [0,.5]]
    inputs+=[(600,r,model,sig,105) for r,model,sig in [(0,0,1.1),(0,0,.9),(.25,.25,1),(.5,0,1),(.8,.8,1),(.8,0,1),(.25,0,1)]]
    inputs+=[(600,0,0,1,width) for width in [60,150,210]]
    for i,(n,r,model,scale,width) in enumerate(inputs):
        t=np.arange(n+1)/n;T=Test(t,baseline(t),model,width)
        kinds=['weak','point']
        if n==600 and r==0 and model==0 and scale==1 and width==105:kinds+=['narrow','off','wider','intact']
        for j,kind in enumerate(kinds):
            rng=np.random.default_rng([104099,n,j,round(r*100)])
            c=np.zeros(4,int)
            for k in range(0,N,500):
                e,u=repeats(min(500,N-k),rng,T,r=r,noise_scale=scale,kind=kind)
                c[0]+=((e>T.c)|(u>T.z)).all(1).sum()
                c[1]+=(e>T.c).all(1).sum()
                c[2]+=(u>T.z).all(1).sum()
                c[3]+=((e>chi2.isf(.001,n+1-5))|(u>norm.isf(.004))).all(1).sum()
            results.append([kind,n+1,r,model,scale,width,N,*c])
            print(kind,n,r,model,scale,width,c[0]/N,c[3]/N,flush=True)
    pd.DataFrame(results,columns='type stations rho assumed sigma_ratio template N reject energy score stricter'.split()).to_csv(out/'scan_sensitivity.csv',index=False)
def bound_controls(N=3000):
    # Smallest interval containing any 60 mm span is covered by a 65 mm grid interval.
    t=np.arange(601)/600; b=baseline(t); T=Test(t,b); E=Extent(t,b)
    rng=np.random.default_rng(87666)
    rows=[]
    for A in (164.0625,1000,3500):
        for f in (.2,.5):
            c=rng.uniform(.29,.71,(N,1))
            y=A*(f*(np.minimum(t,c-.01)-t*(c-.01))+(1-f)*(np.minimum(t,c+.01)-t*(c+.01)))+sample(rng,t,N)
            q=T.run(y,.2);e=E.run(y,.2)
            rows.append([A,f,N,q.sum(),(q&e).sum()])
    pd.DataFrame(rows,columns='A fraction N reject gt60'.split()).to_csv(out/'scan_boundary.csv',index=False)
if __name__=='__main__':stress();bound_controls()
