"""Exterior covariance diagnostic. An atypical spectral split causes abstention."""
import numpy as np
from scipy.stats import f
from one import whiten

def acceptable(Y,T,alpha=.005):
    # Exclude nuisance directions separately for low/high pair combinations.
    U=whiten(Y.T,T.r).T
    energy=np.zeros((2,len(Y)));df=np.zeros(2,int)
    for idx,Q in T.ext:
        J=2*(len(idx)//2)
        V=U[:,idx[:J]]
        for i,s in enumerate([1,-1]):
            z=(V[:,::2]+s*V[:,1::2])/np.sqrt(2)
            X=Q[:J:2]+s*Q[1:J:2]
            G=np.linalg.svd(X,full_matrices=False)[0][:,:3]
            # Three fixed orthonormal columns include the nuisance space
            # even if differencing lowers its rank.
            energy[i]+=np.linalg.norm(z-z@G@G.T,axis=1)**2
            df[i]+=z.shape[1]-3
    a=(energy[0]/df[0])/(energy[1]/df[1])
    return (a>=f.ppf(alpha/2,*df))&(a<=f.isf(alpha/2,*df))
