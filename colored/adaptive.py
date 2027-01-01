"""Single-profile test. No damage location, depth, sigma or correlation enters evaluate().
The two fixed filters are parts of a single rule, not simultaneous p values.
"""
import numpy as np
from scipy.linalg import toeplitz
from spherical import X, Spherical, intact
LOAD=np.arange(150,1051,50)

class Adaptive:
    def __init__(self, loads=LOAD):
        self.white=Spherical(0,1e-5,loads)
        self.high=Spherical(.75,.008,loads)
        Z=np.c_[X**0,X,intact(loads),np.maximum(X[:,None]-np.arange(375,900,75)/1200,0)]
        self.R=R=np.linalg.qr(Z)[0]
        G=np.maximum(X[:,None]-np.arange(300,901,5)/1200,0)
        G-=R@(R.T@G)
        A=G[:,:-1].copy()
        D=G[:,1:].copy()
        n=np.linalg.norm(A,axis=0)
        A[:,n<1e-9]=0
        A/=np.maximum(n,1e-9)
        D-=A*(A*D).sum(0)
        n=np.linalg.norm(D,axis=0)
        D[:,n<1e-9]=0
        D/=np.maximum(n,1e-9)
        self.J,self.LJ=A,D
        self.W=np.diff(A,axis=0)
        self.VV=np.diff(D,axis=0)
        self.LD=np.sum(self.W**2,0)
        self.RD=np.sum(self.VV**2,0)
        self.PD=np.sum(self.W*self.VV,0)
        self.beta=np.linspace(0,.88,89)
        g=[]
        for r in self.beta:
            H=toeplitz(r**np.arange(len(X)))
            Y=R@(R.T@H)
            M=H-Y-Y.T+(Y@R)@R.T
            tr=np.trace(M)-(A*(M@A)).sum(0)-(D*(M@D)).sum(0)
            T=np.diff(np.diff(M,axis=0),axis=1)
            a0=(A*(M@A)).sum(0)
            a1=(D*(M@D)).sum(0)
            a2=(A*(M@D)).sum(0)
            dv=np.trace(T)-2*((np.diff(M@A,axis=0)*self.W).sum(0)+(np.diff(M@D,axis=0)*self.VV).sum(0))+a0*self.LD+a1*self.RD+2*a2*self.PD
            g.append(1-dv/(2*tr))
        self.gg=np.array(g).mean(1)
        assert np.all(np.diff(self.gg)>0)

    def lag(self,Y):
        y=Y[:,1:-1]
        e=y-y@self.R@self.R.T
        d=np.diff(e,axis=1)
        a=e@self.J
        b=e@self.LJ
        ar=np.sum(e*e,axis=1)[:,None]-a*a-b*b
        dv=(d*d).sum(1)[:,None]-2*a*(d@self.W)-2*b*(d@self.VV)+a*a*self.LD+b*b*self.RD+2*a*b*self.PD
        return np.interp(1-.5*dv/np.maximum(ar,1e-20),self.gg,self.beta)

    def cells(self,y):
        T,F=self.white.components(y)
        tt,ff=self.high.components(y)
        R=self.lag(y)
        H=np.sqrt((1+R)/(1-R))*(1+.20*np.clip((R-.51)/.20,0,1))
        confirm=(T>5.2)|(F>7.0)
        local=(T>3.3*H)|(F>5*H**2)
        edge=(tt>self.high.tcrit)|(ff>self.high.fcrit)
        return (confirm&(local|edge)),confirm,local,edge,R

    def evaluate(self,Y,batch=320):
        y=np.atleast_2d(np.asarray(Y,float))
        if y.shape[1]!=241 or not len(y) or not np.isfinite(y).all():
            raise ValueError('Finite array of 241 stations per profile required')
        y=y/np.maximum(np.max(np.abs(y),axis=1,keepdims=True),1.e-100)
        out=[]
        for i in range(0,len(y),batch):
            q,w,m,h,r=self.cells(y[i:i+batch])
            out.append(np.c_[q.all(1),w.all(1),(w&m).all(1),(w&h).all(1),np.median(r,axis=1)])
        z=np.vstack(out)
        return dict(final=z[:,0].astype(bool),floor=z[:,1].astype(bool),adaptive_only=z[:,2].astype(bool),
                    high_only=z[:,3].astype(bool),lag_median=z[:,4])
