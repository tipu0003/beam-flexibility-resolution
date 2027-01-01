"""Plot measures and fits, not finite-element fields. Requires the published records and independent.py."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon
from independent import *
plt.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix','font.size':9.5,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#647689','axes.labelcolor':'#1C344C','text.color':'#17364C','axes.titlecolor':'#1C344C','axes.linewidth':.65,'xtick.labelsize':8.6,'ytick.labelsize':8.6,'legend.fontsize':8.7,'legend.frameon':False,'lines.linewidth':1.45})
navy,teal,rust,grey,purple='#193650','#00796b','#b94823','#6e8392','#65458c'
def header(ax,title):
    ax.set_title(title,loc='left',fontweight='bold',fontsize=10.4,pad=7)
    ax.grid(axis='y',color='#d5dfe5',linewidth=.45)
    ax.set_axisbelow(True)
def loadplate(x,y):
    fig=plt.figure(figsize=(6.42,3.54))
    a=fig.add_axes([.06,.54,.90,.375]);a.set_xlim(-40,1240);a.set_ylim(-.63,1.5);a.axis('off')
    a.text(-35,1.35,'(a)   Successive placements of one 120 kg mass',weight='bold',fontsize=10.3)
    a.add_patch(Rectangle((0,-.14),1200,.21,facecolor='#c6e1e1',edgecolor=navy,lw=.8))
    for i in [0,1200]:
        a.add_patch(Polygon([[i,-.14],[i-15,-.32],[i+15,-.32]],fc='white',ec=navy,lw=.75))
        a.plot([i-21,i+21],[-.37]*2,lw=.8,color=navy)
    for i in range(100,1101,50):
        color=teal if i in [300,900] else (grey if i in [100,1100] else '#789bb4')
        a.annotate('',(i,.075),(i,.81 if color==teal else .58),arrowprops=dict(arrowstyle='-|>',lw=1.25 if color==teal else .7,color=color,mutation_scale=8))
    for i in [0,100,300,900,1100,1200]:
        a.text(i,-.44 if i in [0,1200] else -.24,str(i),va='top',ha='center',fontsize=8.25)
    a.text(600,.88,'21 positions at 50 mm spacing, 19 used in the sum',ha='center',fontsize=9.4)
    a.text(600,-.37,'Position (mm)',ha='center',va='top',fontsize=8.9)
    for i,j in enumerate([425,775,625,525]):
        a.plot([j,j],[-.14,.012],color=rust,lw=2)
        a.text(j,.078,str(i+1),ha='center',va='bottom',weight='bold',fontsize=8.6,color=rust)
    b=fig.add_axes([.099,.142,.38,.287]);c=fig.add_axes([.592,.142,.38,.287])
    header(b,'(b)   Individual load records');header(c,'(c)   Summed changes')
    b.plot(x,y[4],lw=.75,color=teal,label='300 mm')
    b.plot(x,y[16],lw=.75,color=purple,label='900 mm')
    b.legend(loc='upper right',handlelength=1.05,borderaxespad=.03,handletextpad=.27,fontsize=8.0)
    b.set(ylim=(-25,215),yticks=[0,75,150],ylabel='Change (µm)')
    c.plot(x,y[1:-1].sum(0)/1000,lw=.85,color=navy,label='19 loads')
    c.plot(x,(y[4]+y[16])/1000,lw=1.0,color=teal,label='2 loads')
    c.set(ylabel='Change (mm)',ylim=(-.25,2.7),yticks=[0,1,2])
    c.legend(loc='upper right',handlelength=1.05,borderaxespad=.04,handletextpad=.27,fontsize=8.1)
    for a in [b,c]:
        a.set(xlim=(0,1200),xticks=[0,300,600,900,1200],xlabel='Position (mm)')
        a.axvline(425,lw=.85,ls=':',color=rust)
    fig.savefig(here/'loading.pdf',metadata={'CreationDate':None,'ModDate':None})
def lab(x,Y):
    e,p,r,f,j=verify(x,Y,42)
    g=pd.read_csv(out/'independent.csv')
    fig,axs=plt.subplots(2,2,figsize=(6.42,4.92))
    fig.subplots_adjust(top=.914,bottom=.115,left=.103,right=.974,wspace=.335,hspace=.58)
    for ax,k,title in zip(axs[0],[4,9],['(a)   One 10 mm notch','(b)   Two 10 mm notches']):
        header(ax,title)
        ax.plot(x,Y[:,k]/1000,'.',ms=2.0,color='#7596a8',label='Optical data')
        ax.plot(x,f[j[k],:,k]/1000,color=navy,lw=1.25,label='Best cell fit')
        ax.set(xlabel='Position (mm)',xticks=[0,300,600,900,1200],xlim=(0,1200),ylim=(-.5,14),yticks=[0,4,8,12])
        for d in [425,775][:1+k//5]:ax.axvline(d,ls=':',lw=.95,color=rust)
        if k==4:ax.legend(loc='upper right',fontsize=8.1,borderaxespad=.1)
    axs[0,0].set_ylabel('Summed change (mm)')
    a,b=axs[1]
    header(a,'(c)   Residuals of the cell fits')
    for k,col,lab in [(4,teal,'One'),(9,rust,'Two')]:
        a.plot(x,Y[:,k]-f[j[k],:,k],lw=.8,color=col,label=lab)
    a.axhline(0,color=navy,lw=.65)
    a.set(xlabel='Position (mm)',ylabel='Residual (µm)',xticks=[0,300,600,900,1200],xlim=(0,1200))
    lo,hi=a.get_ylim();a.set_ylim(lo,hi*1.38)
    a.legend(loc='upper center',ncol=2,columnspacing=.9,handlelength=1.2,borderaxespad=.05)
    header(b,'(d)   Decisions at all 20 stages')
    b.set(xlim=(-.55,4.55),ylim=(3.55,-.55),xticks=range(5),xticklabels=['1','2','4','7','10'],yticks=range(4),yticklabels=['1','2','3','4'],xlabel='Depth of newest notch (mm)',ylabel='Number of notches')
    b.grid(False)
    for k,row in g.iterrows():
        a1=k%5;a2=k//5
        b.add_patch(Rectangle((a1-.48,a2-.475),.96,.95,fc=teal if row.spread else '#dce6ef',ec='none'))
        b.text(a1,a2,('Yes' if row.spread else 'No')+(' *' if not row.guard_pass else ''),fontsize=8.5,va='center',ha='center',color='white' if row.spread else navy,weight='bold')
    fig.savefig(here/'lab.pdf',metadata={'CreationDate':None,'ModDate':None})
if __name__=='__main__':
    x=np.arange(241)*5
    a=pd.read_csv(here/'ma2019_aggregate.csv')
    c=pd.read_csv(here.parent/'ma2017_differences.csv')
    loadplate(x,-1000*c.delta_u_mm.values.reshape(21,241))
    lab(x,-1000*a.sum_du_mm.values.reshape(20,241).T)
