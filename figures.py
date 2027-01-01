"""Figures for the one-gauge static flexibility study."""
from analyse import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
mpl.rcParams.update({'font.family':'STIXGeneral','font.size':10,'mathtext.fontset':'stix','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#637681','axes.labelcolor':'#193650','text.color':'#193650','axes.titlecolor':'#193650','axes.linewidth':.65,'xtick.labelsize':9,'ytick.labelsize':9,'xtick.color':'#193650','ytick.color':'#193650','legend.frameon':False,'legend.fontsize':9,'lines.linewidth':1.55})
navy,teal,rust,grey,purple='#193650','#00796b','#ba481e','#667586','#6a5297'
def save(f,name):
    f.savefig(base/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None,'Author':None})
    plt.close(f)
def title(ax,t):
    ax.set_title(t,loc='left',fontweight='bold',fontsize=11,pad=7)
    ax.grid(axis='y',color='#d5dfe5',linewidth=.45)
    ax.set_axisbelow(True)
def alias():
    f,(ax,b,d)=plt.subplots(3,1,figsize=(6.4,6.75))
    f.subplots_adjust(left=.12,right=.96,bottom=.079,top=.951,hspace=.76)
    x=np.linspace(0,1,1201)
    _,u=get('equiv','uni6');_,v=get('equiv','two6')
    p=2187.5*(np.minimum(.43,x)-.43*x)
    title(ax,'(a)  Change in deflection under the paired loads')
    for l,h in [(0,.25),(.75,1)]:ax.axvspan(l,h,facecolor='#e1ebf0')
    ax.text(.125,470,'Exterior',ha='center');ax.text(.875,470,'Exterior',ha='center')
    ax.plot(x,p,ls='--',color=rust,label='Point model')
    ax.plot(x,u,color=teal,label='One zone')
    ax.plot(x,v,color=navy,ls=':',label='Two zones')
    ax.scatter(t,u[index(u,t)],c=navy,s=11,zorder=5)
    ax.set(xlim=(0,1),ylim=(0,595),ylabel='Deflection (µm)',xlabel='Station, $t=x/L$')
    ax.legend(ncols=3,loc='lower center',handlelength=1.55,columnspacing=1.05)
    title(b,'(b)  Deficit relative to the equivalent point')
    b.axvspan(.36,.5,color='#e6f3f0')
    b.plot(x,p-u,color=teal,label='One zone')
    b.plot(x,p-v,color=navy,ls='--',label='Two zones')
    b.axvline(.43,color=grey,ls=':',lw=1)
    b.scatter([.43]*2,[38.28125,43.75],s=14,color=[teal,navy],zorder=5)
    b.text(.44,41.5,'43.75 µm',ha='left',va='center')
    b.text(.411,32.5,'38.28 µm',ha='right',color=teal)
    b.set(xlim=(.33,.53),ylim=(-1,49),ylabel='Deficit (µm)',xlabel='Station, $t=x/L$')
    b.legend(loc='upper left')
    title(d,'(c)  Difference between the two finite profiles')
    D=dict(np.load(base/'transfer.npz'))
    xx=np.linspace(0,1,3201)
    d.axhline(0,color=grey,lw=.6)
    for l,h in [(0,.25),(.75,1)]:d.axvspan(l,h,facecolor='#e1ebf0')
    d.plot(xx,1000*(D['r3200_uni']-D['r3200_two']),color=rust,label='Plane stress')
    d.plot(xx,1000*(D['r3200_uni']-D['r3200_adjust']),color=navy,label='Plane stress, adjusted')
    d.plot(x,u-v,color=teal,ls='--',label='Beam')
    d.set(xlim=(0,1),ylabel='One − two (µm)',xlabel='Station, $t=x/L$',ylim=(-6,9))
    d.legend(loc='upper right',handlelength=1.5)
    save(f,'response')
def power():
    f,ax=plt.subplots(2,2,figsize=(6.4,5.6));f.subplots_adjust(left=.095,right=.976,wspace=.29,hspace=.52,bottom=.104,top=.932)
    b=pd.read_csv(out/'power.csv').query("group=='test'");b['rate']=b.reject/b.N
    a=ax[0,0];title(a,'(a)  Reserved locations')
    for m,label,color,s in [('known','Known',grey,'s'),('guard0.00025','±250 ppm',rust,'^'),('pilot','Estimated',teal,'o'),('mid','Midspan',navy,'d')]:
        q=b[b.method==m].groupby('sigma').rate.mean()
        a.plot(q.index,q.values*100,marker=s,color=color,ms=4,label=label)
    a.set(xscale='log',xticks=[.05,.2,.5,1],xticklabels=['0.05','0.2','0.5','1'],xlabel='Reading SD (µm)',ylabel='Rejection rate (%)',ylim=(0,104));a.minorticks_off()
    a.legend(loc='lower left',ncols=2,fontsize=8,handlelength=1.3,handletextpad=.3,columnspacing=.6,bbox_to_anchor=(0,.08))
    a=ax[0,1];title(a,'(b)  Uniform zone, free drift')
    for h,col,m in [(.15,rust,'^'),(.5,teal,'o'),(1,navy,'s')]:
        d=b.query('method=="pilot" and sigma==.2 and h==@h').groupby('w').rate.mean()
        a.plot(d.index*3000,d.values*100,color=col,marker=m,ms=4,label=f'$h={h:g}$')
    a.set(xticks=[105,210,315,420],xlabel='Zone width (mm)',ylim=(0,104));a.legend(loc='upper left',fontsize=8,handlelength=1.4)
    a=ax[1,0];title(a,'(c)  Weakest 105 mm zones')
    d=pd.read_csv(out/'resolution.csv').query('h==.15').groupby(['ppm','reps','case']).power.min().groupby(['ppm','reps']).mean()
    for ppm,color,m in [(0,grey,'s'),(50,teal,'o'),(100,rust,'^'),(250,navy,'d')]:
        b=d.loc[ppm]
        a.plot(b.index,b*100,color=color,marker=m,ms=3.7,label=f'{ppm} ppm')
    a.set(xscale='log',xticks=[1,4,16,64,256],xticklabels=['1','4','16','64','256'],ylabel='Rejection rate (%)',xlabel='Independent repeats per state',ylim=(-4,105));a.minorticks_off()
    a.legend(loc='center right',bbox_to_anchor=(1,.3),fontsize=8,handlelength=1.1,ncols=1)
    a=ax[1,1];title(a,'(d)  Lower limits on span')
    bins=np.arange(0,1.11,.01)
    for k,col,name in [('uniform',teal,'Uniform'),('pair',navy,'Separated'),('skew',rust,'Unequal')]:
        A=np.loadtxt(out/('bounds_'+k+'.csv'),delimiter=',',skiprows=1)
        b=A[:,1]/A[:,0]
        a.plot(bins,[100*np.mean(b>=k) for k in bins],color=col,label=name)
    a.set(xlim=(0,1.05),ylim=(-2,104),xlabel='Lower limit / true span',ylabel='Fraction at or above (%)');a.legend(loc='upper right',fontsize=8,handlelength=1.25)
    save(f,'performance')
def expplot():
    f,(a,b)=plt.subplots(2,1,figsize=(6.4,5.0));f.subplots_adjust(left=.13,bottom=.11,right=.965,top=.93,hspace=.61)
    D=pd.read_csv(out/'experiment.csv');Y=pd.read_csv(out/'paired.csv')
    title(a,'(a)  Superposition of the 300 and 900 mm load positions')
    for l,r in [(0,300),(900,1200)]:a.axvspan(l,r,color='#e6eff2')
    a.plot(Y.x_mm,Y.delta_um,'o',ms=2.3,color=grey,label='Digitised measurements',alpha=.75)
    I=index(Y,t);a.scatter(Y.x_mm[I],Y.delta_um[I],s=15,color=navy,label='Ten exterior gauges',zorder=4)
    for mode,col,ls,label in [('gls',teal,'-','Fixed drift'),('free',rust,'--','Fitted drift')]:
        d=D.query("lo==300 and sample=='sparse' and mode==@mode").iloc[0]
        x=Y.x_mm.to_numpy()/1200
        v=np.minimum(x,1-x)
        shape=np.where(v<.25,v*(3*.25*.75-v*v)/(6*.25),(3*v*(1-v)-.25**2)/6)
        if mode=='free':
            X=np.column_stack((t*(t<.5),(1-t)*(t>.5),shape[I]));W=np.linalg.solve(cov(t),X)
            coeff=np.linalg.solve(W.T@X,W.T@Y.delta_um[I].values)[2]
        else:coeff=0
        a.plot(x*1200,np.minimum(x*d.p,(1-x)*d.q)+coeff*shape,ls,color=col,label=label)
    a.axvline(425,color=navy,lw=1,ls=':');a.text(405,290,'Notch',ha='right')
    a.set(xlim=(0,1200),xticks=np.arange(0,1201,200),ylabel='Change (µm)',xlabel='Distance from left support (mm)',ylim=(-21,340))
    a.legend(loc='upper right',fontsize=8.4,handlelength=1.55,labelspacing=.3)
    title(b,'(b)  Sensitivity to the position of the load pair')
    b.axhline(425,color=navy,ls=':',label='Notch at 425 mm',lw=1)
    for mode,col,marker,label in [('gls',teal,'o','Fixed drift'),('free',rust,'^','Fitted drift')]:
        data=D.query("sample=='sparse' and mode==@mode")
        b.plot(data.lo,data.centre_mm,ls='--',color=col,lw=.7)
        for ok in [True,False]:
            d=data[data.feasible==ok]
            b.plot(d.lo,d.centre_mm,ls='',marker=marker,color=col,mfc=col if ok else 'white',label=label if ok else None,ms=5)
    b.set(ylim=(0,835),xticks=np.arange(100,401,50),ylabel='Centroid (mm)',xlabel='Left load position (mm)')
    b.legend(ncols=3,fontsize=8.5,loc='upper center',columnspacing=1.2)
    save(f,'experiment')
if __name__=='__main__':alias();power();expplot()
