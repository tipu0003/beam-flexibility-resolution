"""Decision frequencies alone. All field contours come directly from fields.py."""
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
p=Path(__file__).resolve().parent
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':.75,'pdf.fonttype':42,
 'axes.spines.top':False,'axes.spines.right':False,'text.color':'#162e41','axes.labelcolor':'#162e41'})
d=pd.read_csv(p/'tables/validation.csv').query('depth == 4')
fig,axs=plt.subplots(1,2,figsize=(7.45,3.18))
a=d.query('rho==0').sort_values(['opposite','final'])
for q,(ax,r) in enumerate(zip(axs,[0,.5])):
 g=d[d.rho==r].set_index('first').loc[a['first']]
 x=np.arange(len(g))+1
 ax.axvspan(.4,8.5,fc='#ebf2f7',zorder=-2)
 ax.vlines(x,g.prior/20,g.final/20,colors='#91a5ae',lw=1.1)
 ax.scatter(x,g.prior/20,c='white',edgecolors='#bc5024',s=15,zorder=3,label='Combined')
 ax.scatter(x,g.final/20,c='#006d78',s=17,zorder=4,marker='D',label='Extended')
 ax.set(xlim=(.4,24.6),ylim=(-4,106),xticks=[1,4,8,12,16,20,24],yticks=range(0,101,20),xlabel='Layout index')
 ax.set_title(['(a)  Independent errors','(b)  Adjacent correlation 0.50'][q],loc='left',fontsize=10,fontweight='bold')
 ax.grid(axis='y',lw=.45,color='#c7d2d9',zorder=-1)
 if not q:ax.set_ylabel('Detection of a 4 mm slot (%)')
fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False)
fig.subplots_adjust(left=.084,bottom=.29,right=.984,top=.87,wspace=.21)
fig.savefig(p/'paired.pdf')
a[['first','second','opposite']].reset_index(drop=True).rename_axis('zero_based_index').to_csv(p/'tables/order.csv')
