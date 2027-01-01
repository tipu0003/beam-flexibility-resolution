"""Recalculate tables from archived neutral-axis ANSYS displacements and measured markers."""
from design import *
import pandas as pd
from pathlib import Path
import mapdl
base=Path(__file__).resolve().parent
out=base/'results'
out.mkdir(exist_ok=True)
raw=dict(np.load(base/'ansys.npz'))
if (base/'checks.npz').exists():raw.update(dict(np.load(base/'checks.npz')))
t=np.r_[np.arange(1,6)*.05,1-np.arange(1,6)*.05]
grid=np.arange(52,149)/200
def get(n,case):
    x=raw[n+'_base']*1000
    return x,raw[n+'_'+case]*1000-x
def index(x,v):
    return np.rint((len(x)-1)*np.asarray(v)).astype(int)
def blocks(x,free=True,T=t):
    B=x[index(x,T)]/S
    G=reg(T,free,B)
    K=np.array([contrasts(T,v,free,np.r_[B,x[index(x,v)]/S])[0] for v in grid])
    V=np.array([H@cov(np.r_[T,v])@H.T for v,H in zip(grid,K)])
    return G,K,V
def deterministic():
    rows=[]
    for typ in ('plane','x'):
        for n in [400,800,1600]:
            src=typ+str(n)
            if src+'_base' not in raw:continue
            for case in (['uni','two','thin','weak','shift'] if typ=='plane' else ['uni','two','cut15','cut60','cut120','cut240']):
                x,y=get(src,case)
                c=.61 if case=='shift' else .43
                i=index(x,np.r_[t,c]); H,V=contrasts(t,c,True,x[i]/S)
                P,Q,A=H@y[i]
                r=reg(t,True,x[i[:-1]]/S)@y[i[:-1]]
                fit=y[i[:-1]]-mat(t,True,x[i[:-1]]/S)@r
                rows.append([typ,n,case,x[n//2]/1000,P,Q,A,np.sqrt([P,Q]).sum()**2/A*3000,3000*r[1]/sum(r[:2]),max(abs(fit)),max(abs(y))])
    pd.DataFrame(rows,columns='family n case intact_mid_mm left_um right_um mass_um bound_mm centre_mm max_res_um peak_um'.split()).to_csv(out/'planar.csv',index=False)
    alias=[]
    for src,labels in [('equiv',list(map(str,range(7))))]+[(f'{m}{k}',['']) for k in [400,800,1600] for m in ['plane','x'] if f'{m}{k}_base' in raw]:
        for lab in labels:
            x,y=get(src,'uni'+lab);_,v=get(src,'two'+lab)
            s=np.linspace(0,1,len(x))
            alias.append([src,lab,max(abs((y-v)[(s<=.25)|(s>=.75)])),(y-v)[index(x,.43)],max(abs(y-v))])
    pd.DataFrame(alias,columns='family load max_exterior_um centre_um max_all_um'.split()).to_csv(out/'alias.csv',index=False)
    rows=[]
    for name,c,w,h,dr,x,y in beams():
        j=index(x,np.r_[t,c]);H,V=contrasts(t,c,True,x[j]/S);Q=H@y[j]
        err=y-dr*x-S*ideal(np.linspace(0,1,len(y)),c,w,h)
        rows.append([name,c,w,h,dr,np.max(abs(err)),S*h*w*w/8,*Q,np.sqrt(Q[:2]).sum()**2/Q[2]*3000])
    pd.DataFrame(rows,columns='case c w h beta max_error_um theory_um left_um right_um mass_um bound_mm'.split()).to_csv(out/'verification.csv',index=False)
def beams():
    for src,n,m,cases,_ in mapdl.tasks():
        if not src.startswith('survey'):continue
        for name,dr,groups,_ in cases[1:]:
            c,w,h=groups[0]
            yield name,c,w,h,dr,*get(src,name)
def experiment():
    D=pd.read_csv(base/'ma2017_differences.csv'); rows=[]
    for u in range(100,401,50):
        s=np.arange(241)/240
        y=-1000*sum(D[D.load_x_mm==v].delta_u_mm.values for v in [u,1200-u])
        y=y-np.interp(s,[0,1],y[[0,-1]])
        aa=u/1200
        for kind in ['all','sparse']:
            left=np.arange(1,u//5+1) if kind=='all' else np.rint(u/5*np.arange(1,6)/5).astype(int)
            idx=np.r_[left,240-left];T=s[idx];d=np.minimum(T,1-T)
            B=d*(3*aa*(1-aa)-d*d)/(6*aa)
            for mode in ['ols','gls','free']:
                X=np.column_stack((T*(T<.5),(1-T)*(T>.5),B))[:,:3 if mode=='free' else 2]
                W=X if mode=='ols' else np.linalg.solve(cov(T),X)
                theta=np.linalg.solve(W.T@X,W.T@y[idx]);p,q=theta[:2];c=q/(p+q)
                ok=min(p,q)>0 and aa<c<1-aa
                j=np.arange(u//5+1,240-u//5)
                Y=np.minimum(p*s,q*(1-s))+(theta[2]*(3*s*(1-s)-aa**2)/6 if mode=='free' else 0)
                rmse=np.mean((Y[j]-y[j])**2)**.5
                rows.append([u,kind,mode,p,q,c*1200,ok,rmse,abs(c*1200-425)])
            if kind=='sparse' and u==300:
                np.savetxt(out/'paired.csv',np.c_[s*1200,y],delimiter=',',header='x_mm,delta_um',comments='')
    pd.DataFrame(rows,columns='lo sample mode p q centre_mm feasible interior_rmse_um abs_err_mm'.split()).to_csv(out/'experiment.csv',index=False)
if __name__=='__main__':deterministic();experiment()
