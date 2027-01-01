"""Analytic displacement contrasts and the initial known-scale Gaussian screen."""
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator

root = Path(__file__).resolve().parent
navy, teal, rust, grey = '#193650', '#00796b', '#ba481e', '#667586'
mpl.rcParams.update({
    'font.family':'STIXGeneral', 'mathtext.fontset':'stix', 'pdf.fonttype':42,
    'font.size':10, 'axes.spines.top':False, 'axes.spines.right':False,
    'axes.edgecolor':'#637681', 'axes.labelcolor':navy, 'text.color':navy,
    'axes.titlecolor':navy, 'axes.linewidth':.65, 'xtick.labelsize':9,
    'ytick.labelsize':9, 'xtick.color':navy, 'ytick.color':navy,
    'legend.frameon':False, 'legend.fontsize':9, 'lines.linewidth':1.45,
})

def heading(ax, label):
    ax.set_title(label, loc='left', fontweight='bold', fontsize=10.6, pad=8)
    ax.grid(axis='y', color='#d5dfe5', linewidth=.45)
    ax.set_axisbelow(True)
    ax.tick_params(length=3, pad=3)

def deficit(ax):
    heading(ax,'(a)  Deficit relative to a point')
    def gap(x):
        return .15*31250/2 * (np.maximum(0.,52.5-np.abs(x))/3000)**2
    s = np.sqrt(2)*.20
    x = np.linspace(-100.,100.,801)
    sample = np.arange(-100.,101.,5.)
    assert np.isclose(gap(0),.7177734375)
    ax.fill_between(x,gap(x)-s,gap(x)+s,color='#dceeea',lw=0)
    ax.plot(x,gap(x),color=teal)
    ax.plot(sample,gap(sample),'o',mec='white',mew=.28,ms=3.35,color=teal)
    ax.set(xlim=(-100,100),ylim=(-.34,1.13),xticks=[-100,-50,0,50,100],
           yticks=[-.25,0,.25,.5,.75,1.],xlabel='Offset from midspan (mm)',
           ylabel='Deflection deficit (µm)')
    ax.annotate('0.718 µm',(0,gap(0)),(26,.95),ha='left',va='center',
                arrowprops={'arrowstyle':'-','lw':.7,'color':navy},fontsize=9)
    ax.annotate('±1 SD',(-73,.17),(-76,.47),ha='center',fontsize=9,
                arrowprops={'arrowstyle':'-','lw':.7,'color':navy})
    ax.text(-96,.92,'5 mm pitch',fontsize=9)

def weights(ax):
    heading(ax,'(b)  Point between two stations')
    x=np.array([0.,5.])
    ax.plot(x,1-x/5,color=navy)
    ax.plot(x,x/5,'--',color=rust)
    ax.plot([2,2],[0,.6],color=grey,ls=':',lw=.9)
    ax.scatter([2,2],[.6,.4],s=20,color=[navy,rust],edgecolors='white',lw=.5,zorder=4)
    ax.text(.15,.78,'Left',color=navy,fontsize=9)
    ax.text(4.88,.78,'Right',color=rust,fontsize=9,ha='right')
    ax.text(2,.68,'0.60',ha='center',color=navy,fontsize=9)
    ax.text(2,.26,'0.40',ha='center',color=rust,fontsize=9,
            bbox={'fc':'white','ec':'none','pad':.3})
    ax.text(.5,.955,r'$G_{2}=0.60\,G_{0}+0.40\,G_{5}$',ha='center',va='top',
            transform=ax.transAxes,fontsize=9.5)
    ax.set(xlim=(0,5),ylim=(0,1.23),xticks=np.arange(6),yticks=np.arange(0,1.1,.2),
           xlabel='Position within a 5 mm cell (mm)',ylabel='Weight of endpoint response')

def rates(ax,df,kind):
    alt=kind=='weak'
    heading(ax,'(c)  Detection of the 105 mm zone' if alt else '(d)  False alarms for a point')
    ax.set_xscale('log')
    pitch=np.array([2.5,5.,7.5,10.,15.,30.])
    ax.set(xlim=(2.27,32.9),xticks=pitch,xticklabels=[f'{t:g}' for t in pitch],
           xlabel='Station spacing (mm)',ylabel='Detection (%)' if alt else 'False alarms (%)',
           ylim=(0,109) if alt else (0,2.86),
           yticks=np.arange(0,101,20) if alt else np.arange(0,2.51,.5))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.axvline(5,color='#a7bbc4',lw=.85,ls=':',zorder=0)
    if not alt:
        ax.axhline(2.5,color=navy,ls=(0,(4,2)),lw=1.)
        ax.text(29.8,2.59,'2.5% limit',ha='right',color=navy,fontsize=9)
    for r,col,marker,ls in [(0.,teal,'o','-'),(.5,rust,'s','--')]:
        d=df[(df.type==kind)&(df.rho==r)].sort_values('stations',ascending=False)
        p=3000/(d.stations.to_numpy()-1)
        assert np.allclose(p,pitch) and (d.N==4000).all()
        y=100*d.reject.to_numpy()/d.N.to_numpy()
        ax.plot(p,y,ls=ls,marker=marker,ms=4.8,mec='white',mew=.5,color=col)
        offset=((4,-18) if alt else (7,5)) if r==0 else (-6,-14)
        pct=Decimal(str(y[1])).quantize(Decimal('0.01'),rounding=ROUND_HALF_UP)
        ax.annotate(f'{pct}%',(5,y[1]),xytext=offset,textcoords='offset points',
                    color=col,ha='right' if offset[0]<0 else 'left',fontsize=9)

def main():
    df=pd.read_csv(root/'results'/'scan_sensitivity.csv')
    df=df[(df.rho==df.assumed)&(df.sigma_ratio==1)&(df.template==105)]
    fig,axes=plt.subplots(2,2,figsize=(6.4,5.95))
    fig.subplots_adjust(left=.106,right=.976,bottom=.089,top=.934,wspace=.32,hspace=.78)
    deficit(axes[0,0])
    weights(axes[0,1])
    rates(axes[1,0],df,'weak')
    rates(axes[1,1],df,'point')
    fig.add_artist(Line2D([.044,.975],[.522,.522],transform=fig.transFigure,
                          lw=.6,color='#bdcfd8'))
    fig.text(.048,.483,'Initial simulations with known noise scale',weight='bold',fontsize=9.6)
    handles=[Line2D([],[],color=teal,marker='o',ms=4,label='Independent'),
             Line2D([],[],color=rust,marker='s',ms=4,ls='--',label=r'AR(1), $\rho=0.5$')]
    fig.legend(handles=handles,loc='center right',bbox_to_anchor=(.981,.489),
               ncols=2,handletextpad=.4,columnspacing=1.05,handlelength=1.7)
    fig.savefig(root/'scan_figure.pdf',metadata={'CreationDate':None,'ModDate':None,
                'Title':'Static response and sensitivity to spatial sampling'})
    plt.close(fig)

if __name__=='__main__':
    main()
