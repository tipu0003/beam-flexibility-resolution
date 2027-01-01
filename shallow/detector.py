"""Nested extension. See plan.md and dct_proof.md. Units must agree within a record."""
from dct_bound import DCTTest,X,N,_load_shape
import numpy as np
from scipy.stats import t
DIRECTION=np.sqrt(233/73)*t.isf(.0005/8,73)

class ProfileTest(DCTTest):
    def __init__(self,loads=np.arange(150,1051,50)):
        super().__init__(loads)
        x=X[1:-1]
        self.Q=np.linalg.qr(np.c_[x**0,x,_load_shape(loads)[1:-1]])[0]
        def atom(c):
            z=np.minimum(x[:,None],c)-x[:,None]*c
            return z-self.Q@(self.Q.T@z)
        H=atom(X[60:181])
        U=H[:,:-1].copy()
        U/=np.linalg.norm(U,axis=0)
        V=H[:,1:]-U*(U*H[:,1:]).sum(0)
        V/=np.linalg.norm(V,axis=0)
        self.U,self.V=U,V
        c=1200*X[60:180]+2.5
        Z=[]
        for p in [0*c+u for u in (350,425,500,700,775,850)]+[c-25,c+25]:
            z=atom(p/1200)
            g=z-U*(z*U).sum(0)-V*(z*V).sum(0)
            length=np.linalg.norm(g,axis=0)
            length[length<1e-10]=np.inf
            Z.append(g/length)
        self.Z=np.column_stack(Z)

    def _batch(self,Y):
        r=super()._batch(Y)
        y=Y[:,1:-1]/np.maximum(np.abs(Y).max(axis=1,keepdims=True),1.e-100)
        y=y-(y@self.Q)@self.Q.T
        e=(y*y).sum(1)[:,None]-(y@self.U)**2-(y@self.V)**2
        h=(y@self.Z).reshape(len(y),8,120).max(1)
        v=(h*np.sqrt(233/np.maximum(e-h*h,1.e-24))).min(1)
        r['signed_score']=v
        r['signed']=v>DIRECTION
        r['final']=r['joint']|r['signed']
        assert not np.any(r['prior']&~r['final'])
        return r
