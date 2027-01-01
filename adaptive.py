"""Unknown scale. A local t test and F lack-of-fit test with exterior error contrasts."""
from one import *
from scipy.stats import t as student, f as fisher
class Pivot(Test):
    def __init__(self,t,b,rho=0,template=105,levels=(.02,.005)):
        super().__init__(t,b,rho,template,levels)
        self.df=len(t)-5
        self.ext=[]
        self.df0=0
        for idx in [np.where(t<=.25)[0],np.where(t>=.75)[0]]:
            if t[idx[0]]>0:idx=idx[1:]
            X=whiten(np.column_stack([np.ones_like(t),t,b]),rho)
            q=np.linalg.qr(X[idx])[0]
            self.ext.append((idx,q));self.df0+=len(idx)-3
        self.tcrit=student.isf(levels[0],self.df-1)
        self.fcrit=fisher.isf(levels[1],self.df-self.df0,self.df0)
    def scores(self,Y):
        e,u=self.stats(Y,1/np.sqrt(2))
        # Marginal whitening of each exterior block would correlate them across the gap.
        # Apply the global whitening first. The first right row sees an interior sample
        # and is excluded. Remaining whitened right rows span 1,t and whitened b.
        U=whiten(Y.T,self.r).T
        e0=0
        for idx,q in self.ext:
            yy=U[:,idx]
            e0+=np.sum((yy-yy@q@q.T)**2,axis=1)
        F=(e-e0[:,None])/(self.df-self.df0)/(e0[:,None]/self.df0)
        Z=u/np.sqrt(np.maximum(e-u*u,1e-18)/(self.df-1))
        return F,Z
    def run(self,Y,sig=None):
        F,Z=self.scores(Y)
        return ((F>self.fcrit)|(Z>self.tcrit)).all(1)
