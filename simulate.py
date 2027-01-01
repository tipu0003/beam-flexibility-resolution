"""Fresh pilot and confirmation scans, plus a deliberately invalid shared-scan stress test."""
from analyse import *
from scipy.special import ndtr
import os,concurrent.futures
def plans(x):
    T=index(x,t);J=index(x,grid)
    return T,J,blocks(x,True),blocks(x,False)
def sim(args):
    no,(name,c,w,h,dr,x,y),std,N=args
    rng=np.random.default_rng([20270101,no,round(std*10000)])
    g,i,U,B=plans(x)
    def noise():
        e=rng.standard_normal((N,len(t)+3))*std*2**.5
        return e[:,2:-1]-e[:,0,None]*(1-t)-e[:,1,None]*t, e[:,[0,1,-1]]
    p,_=noise();e,s=noise()
    r=rng.integers(len(grid),size=N)
    off=rng.uniform(-1,1,(N,1))
    rows=[]
    def pick(G,origin,err):
        W=(err+y[g]-origin*x[g])@G.T
        M=W[:,0]+W[:,1]
        v=np.divide(W[:,1],M,where=M>0,out=np.full(N,.5))
        return np.rint(np.clip(v*200,52,148)).astype(int)-52
    j=pick(U[0],0,p)
    def test(label,M,j,b0=0,delta=0):
        v=grid[j]
        YY=y[i[j]]+s[:,2]-s[:,0]*(1-v)-s[:,1]*v
        H=M[1][j];C=M[2][j]*std**2
        X=np.column_stack((np.broadcast_to(x[g],(N,len(t))),x[i[j]]))
        Y=np.column_stack((e+y[g],YY))-b0*X
        zc=np.einsum('ijk,ik->ij',H,Y)
        mar=delta*np.einsum('ijk,ik->ij',H,X)
        def yes(W):
            q=rejects(zc-mar,C,W)
            if delta:q&=rejects(zc+mar,C,W)
            return q
        ok=yes(0)
        err=abs(v-c)
        rows.append([name,'test' if c in (.43,.665) else 'development',c,w,h,dr,std,label,N,ok.sum(),yes(.02).sum(),yes(w).sum(),err.mean()*3000,np.median(err)*3000,(err<w/2-1e-12).mean()])
    test('mid',U,np.full(N,48))
    test('random',U,r)
    test('pilot',U,j)
    test('same',U,pick(U[0],0,e))
    test('known',B,pick(B[0],dr,p),dr)
    test('ignore',B,pick(B[0],0,p))
    for delta in [.00025,.001]:
        b0=dr+delta*off
        test('guard'+str(delta),B,pick(B[0],b0,p),b0,delta)
    return rows
def null_control(N=30000):
    rng=np.random.default_rng(8137)
    x=raw['survey0_base']*1000
    T,J,U,B=plans(x)
    rows=[]
    for k,c in enumerate([.35,.43,.52,.63,.665]):
        for scale in [50,600,2200]:
            for beta in [-.02,0,.02]:
                sig=.2
                Z=rng.standard_normal((2,N,len(t)+3))*sig*2**.5
                p,e=Z[:,:,2:-1]-Z[:,:,0,None]*(1-t)-Z[:,:,1,None]*t
                slow=scale*(np.minimum(t,c)-t*c)
                for lab,mode,dr,delta,E in [('free',U,beta,0,p),('reuse',U,beta,0,e),('omit',B,0,0,p),('upper',B,beta-.00025,.00025,p),('lower',B,beta+.00025,.00025,p),('known',B,beta,0,p)]:
                    d=beta-dr
                    val=slow+d*x[T]
                    A=(E+val)@mode[0].T
                    mass=A[:,0]+A[:,1]
                    j=np.rint(200*np.clip(np.divide(A[:,1],mass,out=np.full(N,.5),where=mass>0),.26,.74)).astype(int)-52
                    v=grid[j];y=scale*(np.minimum(v,c)-v*c)+x[J[j]]*d+Z[1,:,-1]-Z[1,:,0]*(1-v)-Z[1,:,1]*v
                    H=mode[1][j]
                    q=np.einsum('ijk,ik->ij',H,np.column_stack((e+val,y)))
                    if delta:q-=delta*abs(np.einsum('ijk,ik->ij',H,np.column_stack((np.broadcast_to(x[T],(N,len(t))),x[J[j]]))))
                    rows.append([c,scale,beta,lab,N,rejects(q,mode[2][j]*sig**2,0).sum()])
    pd.DataFrame(rows,columns='c scale beta protocol N reject'.split()).to_csv(out/'null.csv',index=False)
def positive(N=20000):
    rng=np.random.default_rng(877);x=raw['survey0_base']*1000
    rows=[]
    for u in [.35,.43,.5,.63]:
        H,C=contrasts(t,u,True,x[index(x,np.r_[t,u])]/S)
        C=C*.2**2
        for mass in [500,2000,5000]:
            for w in [.02,.08,.14]:
                for f in [.15,.3,.5,.75]:
                    if not (.25<=u-w*f and u+w*(1-f)<=.75):continue
                    truth=mass*np.array([w*f*f,w*(1-f)**2,1])
                    Y=rng.multivariate_normal(truth,C,N)
                    r=rejects(Y,C,w); r0=rejects(Y,C,0)
                    # Simultaneous component limits (union bound)
                    l,h,m=(Y-norm.isf(.05/3)*np.sqrt(np.diag(C))*[1,1,-1]).T
                    lo=np.sqrt(np.maximum(0,l))+np.sqrt(np.maximum(0,h))
                    b=(l>0)&(h>0)&(m>0)
                    rows.append([u,mass,w,f,N,r.sum(),r0.sum(),(b&(lo**2>m*w)).sum(),b.sum(),rejects(Y,C,w*.5).sum(),(b&(lo**2>m*w*.5)).sum()])
    pd.DataFrame(rows,columns='u mass w f N false_width reject false_component reject_component half half_component'.split()).to_csv(out/'least_favourable.csv',index=False)
def run(N=4000):
    jobs=[(i,b,s,N) for i,b in enumerate(beams()) for s in (.05,.2,.5,1.)]
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(os.cpu_count() or 1,6)) as pool:
        rows=[j for part in pool.map(sim,jobs,chunksize=4) for j in part]
    df=pd.DataFrame(rows,columns='case group c w h beta sigma method N reject exceed60 exceed_true mae_mm med_mm hit'.split())
    df.to_csv(out/'power.csv',index=False)
    for group,e in df.groupby('group'):
        print(group,e.pivot_table(index='method',columns='sigma',values='reject').div(N).round(4),flush=True)
if __name__=='__main__':
    run();positive();null_control()
