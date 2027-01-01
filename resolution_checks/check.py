"""All experimental comparisons. Run from the repository or any working directory.
No cut positions, state indices or depths enter the statistics.
"""
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
import sys
from scipy.stats import t as student,f
root=Path(__file__).resolve().parent
base=root.parent
sys.path[:0]=[str(base),str(base/'extension')]
from transfer_test import bending, Pivot, acceptable
t=np.arange(241)/240
B=bending(np.arange(150,1051,50))
out=root/'tables'
out.mkdir(exist_ok=True)
def stats(Y,b=B,x=t,knots=(.375,.625),margin=0,scale=3):
    # Both fits omit the supports, and neither uses the join observation.
    A=[]
    for ids,k in zip([(x>0)&(x<.5-margin),(x>.5+margin)&(x<1)],knots):
        z=x[ids]
        q=np.linalg.qr(np.c_[z**0,z,b[ids]])[0]
        H=np.minimum(z,k)-z*k
        H-=q@(q.T@H)
        H/=np.linalg.norm(H)
        E=Y[:,ids]-(Y[:,ids]@q)@q.T
        s=E@H
        df=len(z)-4
        a=s/np.sqrt(np.sum((E-s[:,None]*H)**2,axis=1)/df)
        A.append(a)
    T=np.column_stack(A)
    return T,(T.min(1)>scale*student.isf(.025,df)).astype(int)
def legacy(Y,b=B):
    p=Pivot(t,b,0,template=105)
    a=p.run(Y)
    ok=acceptable(Y,p)
    return np.c_[a,ok,a&ok].astype(int)
def guard(Y,b):
    X=np.c_[t**0,t,b]
    results=[]
    for startL in [0,1]:
        for startR in [0,1]:
            vals=[]
            for sign in [1,-1]:
                E=0;df=0
                for idx in [np.arange(startL,startL+60),np.arange(180+startR,240+startR)]:
                    u,v=idx[::2],idx[1::2]
                    Z=Y[:,u]+sign*Y[:,v]
                    Q,s,_=np.linalg.svd(X[u]+sign*X[v],full_matrices=False)
                    Q=Q[:,s>1.e-11]
                    E+=np.sum((Z-Z@Q@Q.T)**2,axis=1)
                    df+=len(u)-Q.shape[1]
                assert df==(54 if sign>0 else 56)
                vals.append(E/df)
            R=vals[0]/vals[1]
            good=(R>=f.ppf(.0025,54,56))&(R<=f.isf(.0025,54,56))
            results.append(pd.DataFrame(dict(left=startL,right=startR,state=np.arange(1,len(Y)+1),
                       ratio=R,passed=good.astype(int),detection=(good&legacy(Y)[:,0]).astype(int))))
    return pd.concat(results,ignore_index=True)
def data():
    a=pd.read_csv(base/'extension/ma2019_aggregate.csv')
    d=a.iloc[::241,2:6].values
    U,R,Y=[-1000*a[col].values.reshape(-1,241) for col in ['sum_uD_mm','sum_uR_mm','sum_du_mm']]
    load=-1000*pd.read_csv(base/'ma2017_differences.csv').delta_u_mm.values.reshape(-1,241)
    i,j=np.array([(i,j) for i,j in combinations(range(20),2) if (i<5)==(j<5)]).T
    lens=np.count_nonzero(d[j]-d[i],axis=1)
    pairs=pd.DataFrame(dict(start=i+1,stop=j+1,sites=lens))
    pairs['opposite']=np.any(d[i][:,[0,3]]!=d[j][:,[0,3]],axis=1)&np.any(d[i][:,[1,2]]!=d[j][:,[1,2]],axis=1)
    pairs['reference_rms']=np.sqrt(np.mean((R[i]-R[j])**2,1))
    return Y,R,U,load,pairs,U[j]-U[i]
def report(Z,Y,b=B):
    Z=Z.copy()
    Z[['original','guard','screened']]=legacy(Y,b)
    T,e=stats(Y,b)
    Z[['T_left','T_right']]=T
    Z['split']=e
    return Z
def run():
    Y,R,U,load,pairs,delta=data()
    q=guard(Y,B)
    q.to_csv(out/'alignment.csv',index=False)
    print('Alignment totals',q.groupby(['left','right']).detection.sum().to_list())
    X=Pivot(t,B,0,template=105)
    ext=np.concatenate([Y[:,idx]-Y[:,idx]@z@z.T for idx,z in X.ext],axis=1)
    c=np.corrcoef(ext)
    tri=c[5:,5:][np.triu_indices(15,1)]
    print('Exterior errors min mean max',tri.min(),tri.mean(),tri.max())
    print('reference difference RMS max',pairs.reference_rms.max())
    np.savetxt(out/'correlation.csv',c,delimiter=',',fmt='%.9f')
    states=report(pd.DataFrame(dict(state=np.arange(1,21),cuts=np.repeat([1,2,3,4],5),latest=np.tile([1,2,4,7,10],4))),Y)
    states['direct']=stats(U-R)[1]
    states['alt21']=stats(Y,bending(np.arange(100,1101,50)))[1]
    states['measured']=[int(stats(y[None,:],b)[1][0]) for y,b in zip(Y,R)]
    # + and - sensitivity place the knots nearer/further from the seam by 25 mm.
    for dx in [-50,-25,25,50]:
        states['inset_'+str(dx)]=stats(Y,knots=(.375+dx/1200,.625-dx/1200))[1]
    for dx in [5,10,20]:
        states['omit_'+str(dx)]=stats(Y,margin=dx/1200)[1]
    for a in [0,1]:
        states['offset_'+str(a)]=stats(Y[:,a::2],B[a::2],t[a::2],scale=2)[1]
    states.to_csv(out/'measured.csv',index=False)
    print(states.iloc[:,:9].round(3).to_string(index=False));print(states.iloc[:,9:].sum())
    pairs=report(pairs,delta)
    pairs.to_csv(out/'increments.csv',index=False)
    print(pairs.groupby(['sites','opposite'])[['original','screened','split']].sum(),pairs.groupby(['sites','opposite']).size())
    loads=pd.concat([report(pd.DataFrame({'load_mm':[s]}),y[None,:],bending(s)) for y,s in zip(load,range(100,1101,50))])
    loads.to_csv(out/'loads.csv',index=False)
    print('load alarms',loads[['screened','split']].sum().to_list())
    print('threshold',3*student.isf(.025,115))
if __name__=='__main__':run()
