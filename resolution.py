"""Repeat averaging and bounded calibration in the smallest follow-up cases."""
from followup import *
def study(N=5000):
    d=dict(np.load(base/'fresh.npz'));rows=[]
    rng=np.random.default_rng(532011)
    for src,_,_,cases,_ in fresh.batch():
        x=d[src+'_base']*1000
        T,J,U,B=plans(x)
        for name,dr,gs,_ in cases[9:]:
            c,w,h=gs[0]
            y=d[src+'_'+name]*1000-x
            for reps in (1,4,16,64,256):
                std=.2/np.sqrt(reps)
                e=rng.standard_normal((2,N,len(t)+3))*std*np.sqrt(2)
                p,q=e[:,:,2:-1]-e[:,:,0,None]*(1-t)-e[:,:,1,None]*t
                for delta in (0,25e-6,50e-6,100e-6,.00025):
                    for flag in [-1,1] if delta else [0]:
                        origin=dr+delta*flag
                        mean=y-origin*x
                        W=(p+mean[T])@B[0].T;M=W[:,0]+W[:,1]
                        v=np.divide(W[:,1],M,out=np.full(N,.5),where=M>0)
                        j=np.clip(np.rint(v*200),52,148).astype(int)-52
                        u=grid[j]
                        f=mean[J[j]]+e[1,:,-1]-e[1,:,0]*(1-u)-e[1,:,1]*u
                        H=B[1][j]
                        val=np.einsum('ijk,ik->ij',H,np.column_stack((mean[T]+q,f)))
                        margin=delta*abs(np.einsum('ijk,ik->ij',H,np.column_stack((np.broadcast_to(x[T],(N,len(t))),x[J[j]]))))
                        C=B[2][j]*std**2
                        rows.append([name,c,h,delta*1e6,flag,reps,N,rejects(val-margin,C,0).mean()])
    pd.DataFrame(rows,columns='case c h ppm side reps N power'.split()).to_csv(out/'resolution.csv',index=False)
if __name__=='__main__':study()
