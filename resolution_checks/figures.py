"""Figures of the measurements and decision frequencies (no generated FEM contours)."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
r=Path(__file__).resolve().parent
d=r/'tables'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.right':False,'axes.spines.top':False,
'axes.edgecolor':'#798693','axes.linewidth':.65,'axes.titleweight':'bold','axes.titlesize':10,'pdf.fonttype':42,'axes.labelcolor':'#162f3f','xtick.color':'#223544','ytick.color':'#223544','axes.titlecolor':'#153952'})
blue='#255a8a';red='#b24c23';green='#008273';dark='#233d50'
def finish(f,name):
 f.savefig(r/(name+'.pdf'),bbox_inches='tight',pad_inches=.07,metadata={'CreationDate':None,'ModDate':None})
 plt.close(f)
def measure():
 g=pd.read_csv(d/'direct.csv').iloc[:20]
 y=pd.read_csv(d/'sides.csv')
 a=pd.read_csv(d/'measured.csv')
 f,ax=plt.subplots(2,1,figsize=(7.55,4.83),gridspec_kw={'height_ratios':[1,1],'hspace':.65})
 A=ax[0]
 A.set_title('(a)  Weaker of the two measured responses',loc='left',pad=12)
 for i in range(4):
  xs=np.arange(5)+i*6
  vals=g.score.values[i*5:i*5+5]
  A.fill_between([xs[0]-.55,xs[-1]+.55],-3,55,color=['#f2f6f9','#faf6f1'][i%2],zorder=-5)
  A.text(xs[2],49,['One cut','Two cuts','Three cuts','Four cuts'][i],ha='center',color=dark)
  for j,v in enumerate(vals):
   col=green if v>5.557205 else red
   A.vlines(xs[j],0,v,color=col,linewidth=1.35)
   A.scatter(xs[j],v,s=32,marker='o',edgecolor=col,facecolor=col if v>5.557 else 'white',zorder=6)
   if not a.guard.iloc[i*5+j]:A.scatter(xs[j],v,s=87,marker='s',edgecolor=dark,facecolor='none',lw=1.1,zorder=7)
 A.set_xticks([i*6+j for i in range(4) for j in range(5)], [1,2,4,7,10]*4)
 A.set_xlim(-.8,23);A.set_ylim(-3,55)
 A.axhline(5.557205,color=blue,lw=1,ls='--')
 A.set_ylabel('Score, M');A.set_xlabel('Depth of latest cut (mm)')
 A.text(23.1,5.557205,'5.56',color=blue,va='center',fontsize=8)
 A=ax[1];A.set_title('(b)  Changes between two stages with the same camera arrangement',loc='left',pad=8)
 k=[(y.sites==1),((y.sites>1)&~y.opposite),y.smaller_mm.between(1,2),y.smaller_mm.ge(3)]
 for i,q in enumerate(k):
  v=y.score[q].values
  A.scatter(i+.23*np.sin(np.arange(len(v))*2.4),v,s=18,color=green if i==3 else red,alpha=.78,edgecolor='white',linewidth=.3)
  A.text(i,47,str(sum(v>5.557))+' / '+str(len(v)),ha='center',weight='bold',color=dark)
 A.set_xlim(-.52,3.52);A.set_ylim(-3,53)
 A.axhline(5.557205,color=blue,lw=1,ls='--')
 A.set_ylabel('Score, M');A.text(3.54,5.557205,'5.56',color=blue,va='center',fontsize=8)
 A.set_xticks(range(4),['One site','Two sites\non one side','Both sides\n1–2 mm','Both sides\n3–10 mm'])
 finish(f,'sides')
def transfer():
 g=pd.read_csv(d/'registered_sims.csv')
 h=pd.read_csv(d/'simulation.csv').query('set=="new"')
 f,axes=plt.subplots(2,2,figsize=(7.45,5.45),sharex=True,sharey=True)
 for i,s in enumerate([h,g]):
  for j,rho in enumerate([0,.5]):
   A=axes[i,j];A.grid(axis='y',lw=.55,color='#d3dce4')
   tab=s[s.rho==rho].groupby('depth').sum(numeric_only=True)
   for key,name,color,mark in [('old','Screened',blue,'o'),('scan','Two views',green,'s'),('joint','Combined',red,'^')]:
    if key not in tab:continue
    A.plot(range(6),tab[key]/tab.n*100,marker=mark,lw=1.6,ms=5,color=color,label=name,mfc='white',mew=1.2)
   if j==0:A.set_ylabel('Reports of spread (%)')
   A.set_title('('+('abcd'[2*i+j])+')  '+('Opposite sides' if i==0 else 'Mixed layouts')+r',  $\rho='+str(rho)+'$',loc='left',pad=7)
   A.set_xticks(range(6),['One','1','2','4','7','10'])
   A.set_yticks(range(0,101,25));A.set_ylim(-4,105)
   if i==1:A.set_xlabel('Second slot depth (mm)')
 f.legend(*axes[1,1].get_legend_handles_labels(),ncol=3,frameon=False,loc='upper center',bbox_to_anchor=(.5,1.005))
 f.subplots_adjust(hspace=.26,wspace=.12,top=.876)
 finish(f,'transfer')
if __name__=='__main__':
 measure()
 transfer()
