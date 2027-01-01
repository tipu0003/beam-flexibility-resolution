"""Positive-hinge scan with a length correction for correlated trial shapes.
Known AR(1) coefficient, unknown scale. Source profiles are downward signed.
No geometry file, measured damage labels or other project imports required.
"""
import numpy as np
from scipy.stats import t, f
from scipy.optimize import brentq
X = np.arange(1,240)/240
C = X[59:180]

def tube(h, length, df=233):
    """Upper bound for a one-sided search along unit directions."""
    return t.sf(h,df)+length/(2*np.pi)*(1+h*h/df)**(-(df-1)/2)

def boundary(alpha, lengths):
    return np.array([brentq(lambda h: tube(h,s)-alpha, .01, 10) for s in lengths])

def intact(loads):
    x=X[:,None]
    a=np.atleast_1d(loads)/1200
    l=np.minimum(x,a)
    r=1-np.maximum(x,a)
    return (l*r*(1-l*l-r*r)).sum(1)

def whiten(y,rho):
    return np.vstack((y[0]*np.sqrt(1-rho*rho),y[1:]-rho*y[:-1]))

class Spherical:
    """Reconstruct designs after whitening with independent calibration rho."""
    def __init__(self, rho, alpha=.01, loads=np.arange(150,1051,50)):
        if not 0<=rho<1 or not 0<alpha<.2: raise ValueError((rho,alpha))
        self.rho=rho
        self.alpha=alpha
        x=X[:,None]
        self.Q=q=np.linalg.qr(whiten(np.c_[X**0,X,intact(loads)],rho))[0]
        g=whiten(np.minimum(x,C)-x*C,rho)
        g-=q@(q.T@g)
        u=g[:,:-1].copy()
        u/=np.linalg.norm(u,axis=0)
        v=g[:,1:]-u*np.sum(u*g[:,1:],axis=0)
        v/=np.linalg.norm(v,axis=0)
        self.u,self.v=u,v
        self.H=h=g[:,::5]  # 25 knots from 300 through 900 mm
        self.A=A=u.T@h
        self.B=B=v.T@h
        a=h[:,None,:]-u[:,:,None]*A-v[:,:,None]*B
        length=np.linalg.norm(a,axis=0)
        self.length=np.where(length<1e-10,np.inf,length)
        aux=g[:,15:120:15]
        widths=[]
        ranks=[]
        p=np.zeros((239,120,7))
        for j in range(120):
            z=(a[:,j,:]/self.length[j])[:,length[j]>=1e-10]
            widths.append(np.arccos(np.clip((z[:,1:]*z[:,:-1]).sum(0),-1,1)).sum())
            w=aux-np.outer(u[:,j],u[:,j]@aux)-np.outer(v[:,j],v[:,j]@aux)
            l,s,_=np.linalg.svd(w,full_matrices=False)
            k=(s>1e-10).sum()
            assert k in (6,7)
            ranks.append(k)
            p[:,j,:k]=l[:,:k]
        self.P=p.reshape(239,-1)
        self.widths=np.array(widths)
        self.K=np.array(ranks)
        self.tcrit=boundary(.9*alpha,self.widths)
        self.fcrit=f.isf(.1*alpha,self.K,234-self.K)
    def components(self, y):
        y=whiten(y[:,1:-1].T,self.rho).T
        y=y-y@self.Q@self.Q.T
        a,b,z=y@self.u,y@self.v,y@self.H
        w=(z[:,None,:]-a[:,:,None]*self.A-b[:,:,None]*self.B)/self.length
        u=w.max(2)
        e=(y*y).sum(1)[:,None]-a*a-b*b
        p=((y@self.P).reshape(-1,120,7)**2).sum(2)
        T=np.maximum(u,0.)*np.sqrt(233/np.maximum(e-u*u,1e-14))
        F=p*(234-self.K)/self.K/np.maximum(e-p,1e-14)
        return T,F
    def evaluate(self,Y,batch=256):
        y=np.atleast_2d(np.asarray(Y,float))
        if y.shape[1]!=241 or not len(y) or not np.isfinite(y).all():
            raise ValueError('Finite array of 241 stations per profile required')
        y=y/np.maximum(np.max(np.abs(y),axis=1,keepdims=True),1.e-100)
        results=[]
        for i in range(0,len(y),batch):
            T,F=self.components(y[i:i+batch])
            results.append(np.all((T>self.tcrit)|(F>self.fcrit),axis=1))
        return np.concatenate(results)
