"""Checks designed after the first comparison. No re-fitting of FE test cases."""
from simulate import *
import audit
def replicate():
    rows=[]
    for i,(name,c,w,h,dr,x,y) in enumerate(beams()):
        if c not in (.43,.665) or w!=.035 or h not in (.15,.5):continue
        for n in [1,4,16,64,256]:
            for r in sim((501+i,(name,c,w,h,dr,x,y),.2/np.sqrt(n),5000)):
                rows.append([name,c,h,n,r[7],r[9]/r[8]])
    pd.DataFrame(rows,columns='case c h reps method power'.split()).to_csv(out/'repeat.csv',index=False)
def direct():
    rng=np.random.default_rng(99183)
    x=raw['survey0_base']*1000
    T,J,U,B=plans(x)
    N=100000
    c=rng.uniform(.32,.68,(N,1));w=rng.uniform(.035,.14,(N,1));h=rng.uniform(.15,1,(N,1))
    beta=rng.uniform(-.02,.02,(N,1))
    sig=.2
    e=rng.standard_normal((2,N,len(t)+3))*sig*np.sqrt(2)
    p,q=e[:,:,2:-1]-e[:,:,0,None]*(1-t)-e[:,:,1,None]*t
    Rows=[]
    for pat in ['uniform','pair','skew']:
        def field(Tau):
            if pat=='uniform':return S*ideal(Tau,c,w,h)
            if pat=='pair':return S*(ideal(Tau,c-2*w/7,w/7,h*3.5)+ideal(Tau,c+2*w/7,w/7,h*3.5))
            return S*(ideal(Tau,c-.3*w,w*.4,h*1.75)+ideal(Tau,c+.35*w,w*.3,h))
        d=field(t)+beta*x[T]
        est=(p+d)@U[0].T;M=est[:,0]+est[:,1]
        v=np.divide(est[:,1],M,out=np.full(N,.5),where=M>0)
        jj=np.clip(np.rint(v*200),52,148).astype(int)-52
        s=U[2][jj].diagonal(axis1=1,axis2=2)[:,:2]**.25
        shift=.035*(s[:,0]-s[:,1])/s.sum(axis=1)
        for method,idx in [('midpoint',np.full(N,48)),('random',rng.integers(0,97,N)),('centroid',jj),('balanced',np.clip(np.rint((v+shift)*200),52,148).astype(int)-52),('true',np.clip(np.rint((c[:,0]-(pat=='skew')*.105*w[:,0])*200),52,148).astype(int)-52)]:
            u=grid[idx,None]
            y=field(u)+beta*x[J[idx],None]+e[1,:,[-1]].T.reshape(N,1)-e[1,:,0,None]*(1-u)-e[1,:,1,None]*u
            val=np.einsum('ijk,ik->ij',U[1][idx],np.column_stack((q+d,y)))
            C=U[2][idx]*sig**2
            w0=w[:,0]*(5/7 if pat=='pair' else 1)
            R=rejects(val,C,0);D=rejects(val,C,.02);F=rejects(val,C,w0)
            Rows.append([pat,method,N,R.mean(),D.mean(),F.mean()])
            if method=='centroid':
                L=lower(val[:3000],C[:3000])
                np.savetxt(out/f'bounds_{pat}.csv',np.c_[w0[:3000]*3000,L*3000],delimiter=',',header='true_mm,lower_mm',comments='')
    pd.DataFrame(Rows,columns='distribution strategy N power gt60 false_extent'.split()).to_csv(out/'continuous.csv',index=False)
def cross():
    r=np.random.default_rng(91420);n=3000
    T=r.normal(size=(n,3,3))*np.array([1,1,5])[None,:,None]
    C=T@T.transpose(0,2,1)
    Y=r.uniform(-1,25,size=(n,3))*np.array([1,1,50])
    w=r.uniform(0,.14,n)
    a=rejects(Y,C,w)
    b=np.array([audit.reject(y,v,u) for y,v,u in zip(Y,C,w)])
    assert np.array_equal(a,b)
    print('Quartic vs subdivision',n,a.sum(),(a!=b).sum())
if __name__=='__main__':cross();direct();replicate()
