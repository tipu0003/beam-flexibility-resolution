"""Sensitivity to combining two camera views at midspan. Allow an extra jump and/or a change of slope."""
from independent import *
def test(x,Y,width,jump,tilt):
    X=np.c_[np.ones(len(x)),x/1200]
    nodes=x/1200
    a=np.arange(150,1051,50)/1200
    l=np.minimum(nodes[:,None],a);r=1-np.maximum(nodes[:,None],a)
    X=np.c_[X,(l*r*(1-l*l-r*r)).sum(axis=1)]
    def resid(A,y):
        return y-A@np.linalg.lstsq(A,y,rcond=None)[0]
    e0=0
    for ix in [x<=300,x>900]:
        e0+=np.sum(resid(X[ix],Y[ix])**2,axis=0)
    if jump:X=np.c_[X,1.*(x>600)]
    if tilt:X=np.c_[X,np.maximum(nodes-.5,0)]
    q=[]
    for L in range(300,900,5):
        T=np.array([L,L+5])/1200
        A=np.c_[X,np.minimum(nodes[:,None],T)-nodes[:,None]*T]
        d=len(nodes)-np.linalg.matrix_rank(A)
        E=(resid(A,Y)**2).sum(axis=0)
        v=resid(A,-np.maximum(width/2-np.abs(x-L-2.5),0)**2)
        u=(v/np.linalg.norm(v))@Y
        F=(E-e0)*115/(e0*(d-115))
        t=u*np.sqrt((d-1)/(E-u*u))
        q.append((F>fisher.isf(.005,d-115,115))|(t>student.isf(.02,d-1)))
    return np.all(q,axis=0)
if __name__=='__main__':
    x=np.arange(241)*5
    Y=-pd.read_csv(here/'ma2019_aggregate.csv').sum_du_mm.values.reshape(20,241).T*1000
    df=pd.read_csv(out/'independent.csv')[['group','new_mm','spread']]
    for j,k,typ in [(0,0,'none'),(1,0,'step'),(0,1,'slope'),(1,1,'both')]:
        df[typ]=test(x,Y,42,j,k).astype(int)
    assert (df['none']==df.spread).all()
    print(df.to_string(index=False))
    df.to_csv(out/'joins.csv',index=False)
