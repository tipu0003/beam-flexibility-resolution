"""Tests for a continuous unknown point location from one paired displacement field."""
import numpy as np
from scipy.stats import norm,chi2
from pathlib import Path
from design import baseline, ideal, S
root=Path(__file__).resolve().parent
def whiten(x,r):
    y=x.copy()
    y[1:]=(x[1:]-r*x[:-1])/np.sqrt(1-r*r)
    return y
class Test:
    def __init__(self,t,b,rho=0,template=105,levels=(.02,.005)):
        self.t=t
        self.r=rho
        self.z=norm.isf(levels[0]);self.c=chi2.isf(levels[1],len(t)-5)
        G=np.column_stack((np.ones_like(t),t,b))
        U=np.linalg.qr(whiten(G,rho))[0]
        self.U=U
        nodes=t[(t>=.25)&(t<=.75)]
        assert np.allclose(nodes[[0,-1]],[.25,.75])
        self.nodes=nodes
        x=t[:,None];m=(nodes[1:]+nodes[:-1])/2
        # span of every possible point in each closed cell
        F=whiten(np.minimum(x,nodes)-x*nodes,rho)
        F-=U@(U.T@F)
        A=F[:,:-1]/np.linalg.norm(F[:,:-1],axis=0)
        B=F[:,1:]-A*(A*F[:,1:]).sum(0)
        B/=np.linalg.norm(B,axis=0)
        H=whiten(-np.maximum(template/6000-np.abs(x-m),0)**2,rho)
        H-=U@(U.T@H);H-=A*(A*H).sum(0)+B*(B*H).sum(0)
        H/=np.linalg.norm(H,axis=0)
        self.proj=np.stack((A,B,H),axis=2).reshape(len(t),-1).copy()
    def stats(self,Y,sig):
        y=whiten(Y.T,self.r).T/(sig*2**.5)
        y-= (y@self.U)@self.U.T
        arr=(y@self.proj).reshape(len(y),-1,3)
        e=(y*y).sum(1)[:,None]-arr[:,:,0]**2-arr[:,:,1]**2
        return e,arr[:,:,2]
    def run(self,Y,sig):
        e,u=self.stats(Y,sig)
        return ((e>self.c)|(u>self.z)).all(1)
def sample(rng,t,n,r=0,sig=.2):
    e=rng.normal(size=(n,len(t)))*(sig*2**.5)
    if r:
        from scipy.signal import lfilter
        e[:,0]/=np.sqrt(1-r*r)
        e=lfilter([np.sqrt(1-r*r)],[1.,-r],e,axis=1)
    return e
if __name__=='__main__':
    for n in [100,200,300,400,600,1200]:
        t=np.arange(n+1)/n
        rng=np.random.default_rng(1182);k=1000
        c=rng.uniform(.32,.68,(k,1))
        b=baseline(t)
        for r in [0,.5]:
            T=Test(t,b,r)
            noise=sample(rng,t,k,r)
            y=ideal(t,c,.035,.15)*S+noise
            p=164.0625*(np.minimum(t,c)-t*c)+noise
            e,u=T.stats(y,.2)
            print(n,r,'omni',np.mean((e>T.c).all(1)),'score',np.mean(((e>T.c)|(u>T.z)).all(1)), 'false',T.run(p,.2).mean(),flush=True)
