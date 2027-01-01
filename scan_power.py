"""Paired comparisons from single-scan FE fields. Distances in mm, changes in micrometres."""
import numpy as np,pandas as pd
from one import *
from scan_mapdl import newcases,tasks2,more
import fresh
from functools import lru_cache
out=root/'results';out.mkdir(exist_ok=True)
@lru_cache(None)
def fields():return dict(np.load(root/'scan_fe.npz'))
def cases():
    d=fields()
    for tag,_,_,ls,_ in list(fresh.batch())+list(tasks2())+more():
        ref=tag+'_base' if not tag.startswith('s') else 'v0_base'
        b=d[ref]*1000
        for i,(name,dr,gs,_) in enumerate(ls):
            if name=='base':continue
            key=tag+'_'+name
            if tag.startswith('fresh'):
                label='uniform' if i<=4 else 'pair' if i<=8 else 'weak' if i%2 else 'medium'
            elif tag.startswith('v'):label='holdout'
            elif tag.startswith('p'):label=tag
            else:label='spring'
            if label=='spring':c=int(tag[1:])/1200;w=0;h=.15
            else:c=np.mean([k[0] for k in gs]);w=gs[-1][0]-gs[0][0]+gs[0][1];h=gs[0][2]
            y=d[key]*1000-b
            theory=dr*b
            t=np.arange(1201)/1200
            if label=='spring':theory=theory+S*.035*.15*(np.minimum(c,t)-c*t)
            else:
                for g in gs:theory=theory+S*ideal(t,*g)
            yield label,key,c,w,h,dr,b,y,np.max(abs(y-theory))
class Extent:
    """Test support span <= 60 mm. Independent errors at 5 mm spacing."""
    def __init__(self,t,b,k=13):
        idx=np.where((t>=.25)&(t<=.75))[0]
        x=t[None,:];l=t[idx[:-k],None];r=t[idx[k:],None]
        self.exclude=((x>l)&(x<r)).astype(float)
        mats=np.stack(np.broadcast_arrays(np.ones_like(x),x,b,np.minimum(x,l)-x*l,np.minimum(x,r)-x*r),axis=-1)
        q=np.linalg.qr(mats*(1-self.exclude[:,:,None]))[0]
        r0=-np.maximum(.0175-abs(x-(l+r)/2),0)**2*(1-self.exclude)
        neg=r0-np.einsum('ijk,ik->ij',q,np.einsum('ijk,ij->ik',q,r0))
        neg/=np.linalg.norm(neg,axis=1,keepdims=True)
        self.M=np.concatenate((q,neg[:,:,None]),axis=2).transpose(1,0,2).reshape(len(t),-1).copy()
        self.chi=chi2.isf(.005,len(t)-5-(k-1))
    def run(self,y,sig):
        v=y@self.M
        v=v.reshape(len(y),-1,6)
        e=(y*y)@(1-self.exclude.T)-np.einsum('ijk,ijk->ij',v[:,:,:5],v[:,:,:5])
        return ((e>self.chi*2*sig**2)|(v[:,:,5]>norm.isf(.02)*np.sqrt(2)*sig)).all(1)
def power(N=2000):
    data=[];t=np.arange(601)/600;models={}
    for i,(group,key,c,w,h,dr,b,y,err) in enumerate(cases()):
        label=group if group.startswith('p1') or group.startswith('p2') else 'beam'
        if label not in models:models[label]=(Test(t,b[::2]),Extent(t,b[::2]))
        T,E=models[label]
        rng=np.random.default_rng([380114,i]);rep=10000 if group=='spring' else N
        cnt=np.zeros(5,int)
        for start in range(0,rep,500):
            k=min(500,rep-start)
            Y=y[::2]+sample(rng,t,k)+rng.normal(0,40,(k,2))@np.array([1-t,t])
            e,u=T.stats(Y,.2)
            a=(e>T.c);g=(u>T.z)
            r=(a|g).all(1)
            r60=E.run(Y,.2)
            cnt += [r.sum(),(r60&r).sum(),a.all(1).sum(),g.all(1).sum(),r60.sum()]
        data.append([group,key,c,w,h,dr,err,rep,*cnt])
    df=pd.DataFrame(data,columns='group key c w h beta error_um N reject gt60 energy directional alone60'.split())
    df.to_csv(out/'scan_cases.csv',index=False)
    print(df.groupby('group').apply(lambda u:pd.Series({'n':len(u),'error':u.error_um.max(),'point':u.reject.sum()/u.N.sum(),'min':(u.reject/u.N).min(),'gt60':u.gt60.sum()/u.N.sum(),'energy':u.energy.sum()/u.N.sum()}),include_groups=False).round(6).to_string(),flush=True)
if __name__=='__main__':power()
