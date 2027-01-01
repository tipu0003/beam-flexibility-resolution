"""Rebuild the statistical comparison from saved counts. No finite element images."""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
mpl.rcParams.update({'font.size':8.6,'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.linewidth':.6,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#182637','axes.edgecolor':'#708291','xtick.color':'#344558','ytick.color':'#344558','xtick.major.size':2.7,'ytick.major.size':2.7})
p=Path(__file__).resolve().parent/'tables'
a=pd.read_csv(p/'fresh.csv').query('kerf==1')
b=pd.read_csv(p/'lines_summary.csv').query('kerf==1 and series=="new" and c==0.25')
navy,blue,orange='#153755','#047E81','#B8491E'
fig,axes=plt.subplots(2,2,figsize=(6.65,5.85))
fig.subplots_adjust(left=.092,right=.982,top=.94,bottom=.128,wspace=.32,hspace=.58)
for j,(r,ax) in enumerate(zip([.5,.75],axes[0])):
    g=a[(a.depth==4)&(a.rho==r)]
    ax.plot([0,100],[0,100],ls='--',lw=.95,color='#8796a1')
    for k,marker,color in [(True,'o',navy),(False,'^',orange)]:
        q=g[g.opposite==k]
        ax.scatter(q.old/10,q.final/10,s=25,color=color,marker=marker,edgecolors='white',linewidths=.36,zorder=4,label='Across midspan' if k else 'Same half')
    ax.set(xlim=(-2,102),ylim=(-2,102),xticks=[0,25,50,75,100],yticks=[0,25,50,75,100],ylabel='Adaptive detection (%)',xlabel='Spectral extension detection (%)')
    ax.set_title('('+('ab'[j])+')   4 mm slot,  '+r'$\rho=$'+f'{r:.2f}',loc='left',color=navy,weight='bold',fontsize=9.2)
    if j==0:ax.legend(frameon=False,loc='lower right',fontsize=7.6,handletextpad=.15,borderpad=.15)
for j,(d,ax) in enumerate(zip([4,-1],axes[1])):
    u=a[a.depth==d].groupby('rho').sum(numeric_only=True)
    v=b[b.depth==d].set_index('rho')
    for i,(w,key,name,col,mark) in enumerate([(u,'old','Spectral extension',orange,'s'),(u,'final','Adaptive, one line',navy,'o'),(v,'four','Adaptive, four lines',blue,'^')]):
        ax.scatter(np.arange(3)+(i-1)*.18,w[key]/w.n*100,marker=mark,s=33,c=col,label=name,zorder=4)
    ax.set_xticks(np.arange(3),['0','0.50','0.75'])
    ax.set(xlim=(-.45,2.45),ylim=((-3,104) if j==0 else (-.28,10)),yticks=([0,25,50,75,100] if j==0 else [0,2,4,6,8,10]),xlabel=r'Adjacent correlation $\rho$',ylabel='Detection (%)' if j==0 else 'False alarms (%)')
    ax.set_title(['(c)   4 mm second slot','(d)   Single-slot controls'][j],loc='left',color=navy,weight='bold',fontsize=9.2)
for ax in axes.ravel():
    ax.grid(axis='y',color='#dee6eb',linewidth=.55,zorder=-1)
    ax.set_axisbelow(True)
fig.legend(*axes[1,0].get_legend_handles_labels(),frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(.52,.001),handletextpad=.15,columnspacing=1.35,fontsize=8.4)
fig.savefig('correlation.pdf',metadata={'CreationDate':None,'Creator':'Matplotlib'})
