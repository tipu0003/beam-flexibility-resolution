"""Paired audit of the registered 4 mm loss and corresponding one-slot controls.
No project modules are imported. Supply resolution_checks directory as the
first argument. Output CSV files go in the second argument (default: tables
beside this script). Recompute the old QR/SVD completion for comparability.
"""
import os, sys
from pathlib import Path
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import pandas as pd
from scipy.stats import f,t

x=np.arange(241)/240
s=np.arange(150,1051,50)/1200
l=np.minimum(x[:,None],s)
r=1-np.maximum(x[:,None],s)
X=np.c_[x**0,x,(l*r*(1-l*l-r*r)).sum(1)]
wings=(slice(0,61),slice(181,241))
cells=x[60:181]
def design():
    old=[];new=[];ranks=[]
    for a,b in zip(cells[:-1],cells[1:]):
        # Two neighboring slope breaks span all point locations in the cell.
        Z=np.column_stack((X,np.maximum(x-a,0),np.maximum(x-b,0)))
        q=np.linalg.qr(Z)[0]
        d=-np.maximum(.0175-np.abs(x-(a+b)/2),0)**2
        d-=q@(q.T@d)
        old.append(np.c_[q,d/np.linalg.norm(d)])
        # Seven additional hinges, removing those coinciding with cell ends.
        k=np.setdiff1d(np.arange(5,12)/16,[a,b])
        H=np.maximum(x[1:-1,None]-k,0)
        q=np.linalg.qr(np.c_[Z[1:-1],H])[0]
        new.append(np.pad(q,((0,0),(0,7-len(k)))))
        ranks.append(len(k))
    return np.hstack(old),np.hstack(new),np.array(ranks)

def baseline(Y,M):
    # Exterior F, local shape t, historical screen on four fixed exterior blocks.
    E=0;low=0;high=0
    for wing in wings:
        Z=Y[:,wing]
        Q=np.linalg.qr(X[wing])[0]
        E+=np.sum((Z-Z@Q@Q.T)**2,1)
        for a in [1,-1]:
            U=Z[:,:60:2]+a*Z[:,1:60:2]
            A=np.linalg.svd(Q[:60:2]+a*Q[1:60:2],full_matrices=False)[0][:,:3]
            val=np.sum((U-U@A@A.T)**2,1)
            if a==1:low+=val
            else:high+=val
    passed=(low/high>f.ppf(.0025,54,54))&(low/high<f.isf(.0025,54,54))
    P=(Y@M).reshape(len(Y),120,6)
    R=np.sum(Y*Y,1)[:,None]-np.sum(P[:,:,:5]**2,2)
    F=((R/E[:,None]-1)*115/121)>f.isf(.005,121,115)
    U=P[:,:,5]
    D=U*np.sqrt(235/(R-U**2))>t.isf(.02,235)
    raw=(D|F).all(1)
    return dict(guard_pass=passed,full_raw=raw,old=raw&passed,old_F_alone=F.all(1)&passed)

def half(Y):
    sides=[]
    for sl,grid in [(slice(1,120),np.arange(300,600,25)),(slice(121,240),np.arange(625,901,25))]:
        Q=np.linalg.qr(X[sl])[0]
        R=Y[:,sl]-Y[:,sl]@Q@Q.T
        H=-np.maximum(x[sl,None]-grid/1200,0)
        H-=Q@(Q.T@H)
        T=np.max(R@(H/np.linalg.norm(H,axis=0)),axis=1)
        sides.append(T*np.sqrt(115/(np.sum(R**2,1)-T**2)))
    return np.minimum(*sides)

def whole(Y,M,K):
    Y=Y[:,1:-1]
    V=(Y@M).reshape(len(Y),120,12)**2
    P=V[:,:,5:].sum(2)
    F=(P/K)*(234-K)/(np.sum(Y**2,1)[:,None]-V.sum(2))
    return (F/f.isf(.005,K,234-K)).min(1)

def details(Y,M,N,k):
    d=baseline(Y,M)
    h=half(Y); g=whole(Y,N,k)
    d['half_iid']=h>t.isf(.02/12,115)
    d['half_025']=h>np.sqrt(115/35)*t.isf(.025/12,35)
    d['half_020']=h>np.sqrt(115/35)*t.isf(.02/12,35)
    d['whole_iid']=g>1
    d['whole_3']=g>3
    d['whole_9']=g>9
    d['joint']=d['whole_9']|d['half_020']
    d['only_old']=d['old']&~d['joint']
    d['only_joint']=d['joint']&~d['old']
    d['iid_half_only_change']=d['whole_9']|d['half_iid']
    d['iid_whole_only_change']=d['whole_iid']|d['half_020']
    d['iid_both_changes']=d['whole_iid']|d['half_iid']
    return {**{key:int(v.sum()) for key,v in d.items()},'half_med':np.median(h),'whole_ratio_med':np.median(g)}

def run(data,out):
    z=pd.read_csv(data/'registered.csv')
    u=pd.read_csv(data/'slot.csv')
    v=u[(u.depth==0)&(u.elements_per_mm==2)&(u.kerf==1)].iloc[0,8:].to_numpy(dtype=float)
    rng=np.random.default_rng(54017)
    M,N,k=design()
    tab=[]
    for record,y in zip(z.itertuples(),z.iloc[:,8:].to_numpy()):
        for rho in [0,.5]:
            eps=rng.standard_normal((2000,241))
            if record.depth not in (-1,4):continue
            if rho:
                for j in range(1,241):eps[:,j]=eps[:,j]*np.sqrt(.75)+eps[:,j-1]*rho
            Y=y*1000-v*1000+eps*70
            cross=(record.first-600)*(record.second-600)<0
            tab.append(dict(first=record.first,second=record.second,opposite=cross,depth=record.depth,
                            rho=rho,trials=len(Y),**details(Y,M,N,k)))
    z=pd.DataFrame(tab)
    ref=pd.read_csv(data/'tables'/'registered_sims.csv')
    ref=ref[ref.depth.isin([-1,4])].reset_index(drop=True)
    for key,refkey in [('first','first'),('second','second'),('depth','depth'),('rho','rho'),('old','old'),
                       ('half_025','scan'),('whole_9','whole005'),('joint','joint'),('only_old','old_only'),('only_joint','joint_only')]:
        delta=np.abs(z[key]-ref[refkey])
        print(key,'max discrepancy',delta.max())
        if delta.max()!=0:
            print('Numerical changes to the historical screen may reflect the redundant SVD direction.')
            assert key in ('old','only_old','only_joint')
    cols=z.columns[5:-2].tolist()
    summary=z.groupby(['rho','depth','opposite'])[cols].sum()
    print(summary.T)
    print(z.groupby(['rho','depth'])[cols].sum().T)
    print(z[(z.depth==4)&(z.rho==0)][['first','second','old','joint','half_med','whole_ratio_med']].round(3))
    out.mkdir(exist_ok=True,parents=True)
    z.to_csv(out/'attribution_layouts.csv',index=False,float_format='%.8g')
    summary.to_csv(out/'attribution_summary.csv')
if __name__=='__main__':
    loc=Path(__file__).resolve().parent
    run(Path(sys.argv[1]) if len(sys.argv)>1 else loc.parent/'resolution_checks',
        Path(sys.argv[2]) if len(sys.argv)>2 else loc/'tables')
