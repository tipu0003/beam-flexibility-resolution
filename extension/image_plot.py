"""Diagnostics of measured image errors and semi-synthetic replay."""
from profiles import *
from matplotlib.lines import Line2D
def plot():
    acf=pd.read_csv(out/'image_acf.csv').empirical
    data=np.load(here/'noise'/'stationary.npz')['dx'].astype(float)
    t=np.arange(601)
    A=np.c_[t,np.ones_like(t)]
    a=data[0,0]
    y=a-A@np.linalg.lstsq(A,a,rcond=None)[0]
    fig,axs=plt.subplots(2,2,figsize=(6.42,4.63))
    fig.subplots_adjust(left=.105,right=.968,top=.916,bottom=.104,hspace=.66,wspace=.326)
    ax=axs[0,0];header(ax,'(a)   Stationary image pair')
    ax.plot(3*t,y*1000,color=teal,lw=.78)
    ax.set(xlim=(0,1800),xticks=[0,450,900,1350,1800],ylabel='Motion (10⁻³ pixel)',xlabel='Offset along line (pixels)')
    ax.set_ylabel(r'Motion ($10^{-3}$ pixel)')
    ax=axs[0,1];header(ax,'(b)   Correlation of displacements')
    u=t[:21]
    ax.plot(3*u,acf[:21],color=navy,marker='o',ms=2.5,lw=1.1,label='Measured')
    ax.plot(3*u,acf[1]**u,color=rust,ls='--',lw=1.1,label='First order')
    ax.set(xlim=(0,60),ylim=(-.14,1.05),xticks=[0,15,30,45,60],ylabel='Correlation',xlabel='Separation (pixels)')
    ax.legend(loc='upper right',fontsize=8.4)
    d=pd.read_csv(out/'channel_check.csv')
    for ax,kind,title,col in zip(axs[1],['external','null2'],['(c)   Weak zones','(d)   Spring controls'],[teal,rust]):
        header(ax,title)
        groups=d[d.kind==kind].groupby(['pair','channels']).reject.mean().unstack()*100
        v=np.arange(4)
        for i,g in groups.iterrows():
            ax.plot(v,g.values,color='#a6b9c4',lw=.58,alpha=.8,marker='o',ms=2.6)
        ax.plot(v,groups.mean().values,color=col,lw=1.6,marker='o',ms=4.5,label='Mean')
        for xx,yy in zip(v,groups.mean()):
            ax.text(xx,yy-16 if yy>80 else yy+8,f'{yy:.1f}',ha='center',va='bottom',fontsize=8.5,color=col,bbox=dict(facecolor='white',edgecolor='none',pad=.25,alpha=.90))
        ax.set(xlim=(-.3,3.3),ylim=(-5,105),yticks=[0,25,50,75,100],xticks=v,xticklabels=[1,3,5,9],xlabel='Simultaneous lines',ylabel='Point rejected (%)')
    fig.savefig(here/'replay.pdf',metadata={'Creator':'Matplotlib','CreationDate':None,'ModDate':None})
if __name__=='__main__':plot()
