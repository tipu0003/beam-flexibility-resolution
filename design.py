"""Continuous beam mechanics, sensor errors and the spread certificate."""
import numpy as np
from scipy.stats import norm
a=.25
S=31.25*1000 # micrometres per dimensionless flexibility
z=norm.isf(.05)
def baseline(t):
    t=np.asarray(t)
    d=np.minimum(t,1-t)
    # Euler-Bernoulli reference for optional examples. Analyses supply the actual intact FE shape.
    return (np.where(d<a,d*(3*a*(1-a)-d**2)/(6*a),(3*d*(1-d)-a*a)/6)
           + 0*d)
def mat(t,beta=True,b=None):
    t=np.array(t);B=np.column_stack((t*(t<=a),(1-t)*(t>=1-a),baseline(t) if b is None else b))
    return B if beta else B[:,:2]
def cov(t):
    t=np.asarray(t)
    return 2*(np.eye(len(t))+np.outer(t,t)+np.outer(1-t,1-t))
def reg(t,beta=True,b=None):
    B=mat(t,beta,b)
    W=np.linalg.solve(cov(t),B)
    return np.linalg.solve(W.T@B,W.T)
def contrasts(t,v,beta=True,b=None):
    t=np.array(t)
    R=reg(t,beta,None if b is None else b[:-1])
    T=np.array([[v,0,baseline(v) if b is None else b[-1]],[0,1-v,baseline(v) if b is None else b[-1]],[1,1,0]])
    H=np.column_stack((T[:,:len(R)]@R,[-1,-1,0]))
    return H,H@cov(np.r_[t,v])@H.T
def ideal(t,c,w,h):
    t=np.array(t)
    return h*w*(np.minimum(t,c)-t*c)-.5*h*np.maximum(w/2-abs(t-c),0)**2
# If T(f)=c(f)'y with c=(1-f,f,-w*f*(1-f)), then T-z*SD(T)
# is concave on each line segment of c-space. Subdivide the quadratic
# Bezier curve, certifying the convex hull of each segment by its vertices.
def rejects(y,C,w,depth=23):
    y=np.atleast_2d(y); n=len(y)
    C=np.broadcast_to(C,(n,3,3))
    w=np.broadcast_to(w,(n,))
    s=z*np.sqrt(C.diagonal(axis1=1,axis2=2))
    ok=(y[:,:2]>s[:,:2]).all(1)
    ids=np.where(ok&(w>0))[0]
    if not len(ids):return ok
    def above(i,f,g):
        # intermediate Bezier control at f, blossom for interval f +/- g
        x=1-f; v=-w[i]*(f*x+g*g)
        L,R,A=y[i].T
        V=C[i]
        l=x*L+f*R+v*A
        sd2=x*x*V[:,0,0]+f*f*V[:,1,1]+v*v*V[:,2,2]+2*(x*f*V[:,0,1]+x*v*V[:,0,2]+f*v*V[:,1,2])
        return l>z*np.sqrt(np.maximum(0,sd2))+1e-12*(1+abs(x*L)+abs(f*R)+abs(v*A))
    f=np.full(len(ids),.5);g=.5
    for _ in range(depth):
        uncertain=~above(ids,f,g)
        if not uncertain.any():return ok
        i=ids[uncertain];v=f[uncertain]
        ok[i[~above(i,v,0)]]=False
        k=ok[i];i=i[k];v=v[k]
        if len(i)==0:return ok
        g/=2
        ids=np.r_[i,i];f=np.r_[v-g,v+g]
    ok[ids]=False
    return ok

def lower(y,C,iters=16):
    y=np.atleast_2d(y);C=np.broadcast_to(C,(len(y),3,3))
    sel=np.where(rejects(y,C,0)&(y[:,2]>z*np.sqrt(C[:,2,2])))[0]
    lo=np.zeros(len(sel));hi=lo+1.
    Y=y[sel];V=C[sel]
    for _ in range(iters):
        m=(lo+hi)/2
        use=rejects(Y,V,m)
        lo[use]=m[use];hi[~use]=m[~use]
    out=np.zeros(len(y));out[sel]=lo
    return out
