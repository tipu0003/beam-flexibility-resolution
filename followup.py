from simulate import *
import fresh
def transfer():
    d=dict(np.load(base/'transfer.npz'))
    rows=[]
    for n in [800,1600,3200]:
        b='r'+str(n)+'_'
        def val(k):
            return (d[b+k] if b+k in d else raw['x'+b[1:]+k])*1000
        x=val('base');u=val('uni')-x
        c=.43
        I=index(x,np.r_[t,c]);H,_=contrasts(t,c,True,x[I]/S)
        for k in ['uni','two','adjust','cut15','cut60','cut120','cut240']:
            y=val(k)-x
            P,Q,A=H@y[I]
            rows.append([n,k,x[n//2]/1000,P,Q,A,3000*np.sqrt([P,Q]).sum()**2/A,max(abs((y-u)[:n//4+1]).max(),abs((y-u)[3*n//4:]).max()),(u-y)[round(n*c)]])
    pd.DataFrame(rows,columns='n case mid_mm P Q A lower_mm exterior_um contrast_um'.split()).to_csv(out/'transfer.csv',index=False)
def verify(N=5000):
    d=dict(np.load(base/'fresh.npz')); rows=[]
    rng=np.random.default_rng(921501)
    # 10 exterior gauges, 2 support readings; fresh, independent confirmation.
    for src,_,_,cases,_ in fresh.batch():
        x=d[src+'_base']*1000
        T,J,U,B=plans(x)
        for ii,(name,dr,gs,_) in enumerate(cases[1:]):
            y=d[src+'_'+name]*1000-x
            cat='uniform' if ii<4 else 'pair' if ii<8 else 'small15' if ii%2==0 else 'small50'
            c=np.mean([k[0] for k in gs]);w=gs[-1][0]-gs[0][0]+gs[0][1]
            for reps in ([1] if ii<8 else [1,16,64,256]):
                sig=.2/np.sqrt(reps)
                e=rng.standard_normal((2,N,len(t)+3))*sig*np.sqrt(2)
                p,q=e[:,:,2:-1]-e[:,:,0,None]*(1-t)-e[:,:,1,None]*t
                W=(p+y[T])@U[0].T;M=W[:,0]+W[:,1]
                v=np.divide(W[:,1],M,out=np.full(N,.5),where=M>0)
                jj=np.clip(np.rint(v*200),52,148).astype(int)-52
                s=U[2][jj].diagonal(axis1=1,axis2=2)[:,:2]**.25
                shift=.035*(s[:,0]-s[:,1])/s.sum(axis=1)
                vals={}
                for method,j in [('mid',np.full(N,48)),('pilot',jj),('balanced',np.clip(np.rint((v+shift)*200),52,148).astype(int)-52)]:
                    u=grid[j]
                    f=y[J[j]]+e[1,:,-1]-e[1,:,0]*(1-u)-e[1,:,1]*u
                    zc=np.einsum('ijk,ik->ij',U[1][j],np.column_stack((y[T]+q,f)))
                    C=U[2][j]*sig**2
                    vals[method]=rejects(zc,C,0)
                    rows.append([name,cat,c,w,dr,gs[0][2],reps,method,N,vals[method].mean(),rejects(zc,C,.02).mean(),rejects(zc,C,w).mean(),np.mean(vals[method]!=vals.get('pilot',vals[method]))])
    pd.DataFrame(rows,columns='case family c w drift h reps strategy N power gt60 false_width discordant'.split()).to_csv(out/'fresh.csv',index=False)
if __name__=='__main__':transfer();verify()
