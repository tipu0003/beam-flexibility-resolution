"""Displacement-derived element strains and deterministic cut-width bounds.

Run after transfer.py, analyse.py and followup.py. This script uses corner
displacements from PLANE182, not the solver's enhanced-strain internal modes.
The displayed strains are gradients of the bilinear displacement interpolant.
"""
from pathlib import Path
from csv import DictReader
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, AsinhNorm
from matplotlib.ticker import FixedLocator, FuncFormatter
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parent
W,H=6.4*72,5*72
navy,teal,orange="#193650","#00796b","#ba481e"
muted,grid="#446176","#ced9df"
mpl.rcParams.update({"font.family":"STIXGeneral","mathtext.fontset":"stix",
    "pdf.fonttype":42, "ps.fonttype":42,"font.size":9, "axes.labelsize":9.2,
    "axes.edgecolor":navy,"axes.labelcolor":navy,"text.color":navy,
    "xtick.color":navy,"ytick.color":navy,"axes.linewidth":.65,
    "xtick.major.size":2.6,"ytick.major.size":2.6,
    "xtick.major.width":.6,"ytick.major.width":.6,
    "xtick.major.pad":2.7,"ytick.major.pad":2.7,
    "xtick.labelsize":8.7,"ytick.labelsize":8.7})

def strains():
    # Extract only retained elements. No gradients span a deleted cell.
    with np.load(ROOT/"notch.npz") as data:
        u=data["U"]
    x=np.linspace(1140,1440,161)
    y=np.linspace(-30,30,33)
    h=1.875
    assert u.shape==(len(y),len(x),2)
    assert np.all(np.diff(x)==h) and np.all(np.diff(y)==h)
    xc,yc=np.meshgrid(x[:-1]+h/2,y[:-1]+h/2)
    solid=~((xc>1260)&(xc<1320)&(yc<-15))
    assert solid.sum()==32*160-32*8
    bl,br,tl,tr=[q[solid] for q in (u[:-1,:-1],u[:-1,1:],u[1:,:-1],u[1:,1:])]
    assert np.isfinite([bl,br,tl,tr]).all()
    # Centre derivatives equal the means of the two parallel edge gradients.
    dx=((br-bl)+(tr-tl))/(2*h)
    dy=((tl-bl)+(tr-br))/(2*h)
    values=[]
    for v in (dx[:,0],dy[:,0]+dx[:,1]):
        q=np.full(solid.shape,np.nan)
        q[solid]=1e6*v
        values.append(np.ma.masked_invalid(q))
    return x,y,*values

def bounds():
    rows={}
    for name,ns,col in [("planar",[400],"bound_mm"),
                        ("transfer",[800,1600,3200],"lower_mm")]:
        with (ROOT/"results"/(name+".csv")).open(newline="") as src:
            for r in DictReader(src):
                n=int(r["n"])
                if n not in ns or not r["case"].startswith("cut"): continue
                if name=="planar" and r["family"]!="x": continue
                width=int(r["case"][3:])
                assert (n,width) not in rows
                rows[n,width]=100*float(r[col])/width
    nlist=(400,800,1600,3200)
    result={w:np.array([rows[n,w] for n in nlist]) for w in (15,60,120,240)}
    return 3000/np.array(nlist),result

def render():
    fig=plt.figure(figsize=(W/72,H/72),facecolor="white")
    def axes(left,top,width,height):
        return fig.add_axes((left/W,1-(top+height)/H,width/W,height/H))
    def txt(x,y,s,fs=9,ha="left",c=navy,weight="normal"):
        fig.text(x/W,1-y/H,s,va="center",ha=ha,fontsize=fs,color=c,weight=weight)
    def head(y,letter,label,note):
        txt(3,y,"("+letter+")",11,weight="bold")
        txt(24,y,label,10.6,weight="bold")
        txt(W-4,y,note,9,"right",muted)
    def sep(y):
        fig.add_artist(Line2D([3/W,1-3/W],[1-y/H]*2,transform=fig.transFigure,
                              color=grid,lw=.55))
    cmap=LinearSegmentedColormap.from_list("strain",
         ["#102f59","#176397","#4d99ba","#a1ccdb","#f6f7f4",
          "#f8cfaa","#e7824a","#b54123","#771324"],N=256)
    cmap.set_bad((1,1,1,0))
    x,y,ex,gxy=strains()
    head(11,"a",r"Axial strain $\varepsilon_{xx}$ ($\mu\varepsilon$)","Linear color scale")
    head(110,"b",r"Engineering shear strain $\gamma_{xy}$ ($\mu\varepsilon$)",
         "Inverse hyperbolic sine color scale")
    left,wide=49,342
    ticks=[1140,1200,1260,1320,1380,1440]
    for k,(Z,top,norm,ct) in enumerate([
        (ex,22,Normalize(-300,300),[-300,-200,-100,0,100,200,300]),
        (gxy,122,AsinhNorm(linear_width=20,vmin=-250,vmax=250),
         [-250,-80,-25,0,25,80,250])]):
        assert norm.vmin<=Z.min() and Z.max()<=norm.vmax
        a=axes(left,top,wide,wide/5)
        # Exact four-node cell extents. A masked quad has no mesh fill.
        q=a.pcolormesh(x,y,Z,cmap=cmap,norm=norm,shading="flat",
                       snap=True,linewidth=.17,edgecolors="face",rasterized=False)
        a.set(xlim=(1140,1440),ylim=(-30,30),yticks=[-30,0,30],
              xticks=ticks,ylabel=r"$y$ (mm)")
        a.tick_params(axis="x",labelbottom=k==1)
        if k: a.set_xlabel(r"Position $x$ (mm)",labelpad=2)
        for sp in a.spines.values(): sp.set_visible(False)
        a.plot([1140,1140,1440,1440,1320,1320,1260,1260,1140],
               [-30,30,30,-30,-30,-15,-15,-30,-30],lw=.65,
               color=navy,solid_joinstyle="miter",clip_on=False)
        c=axes(405,top,10,wide/5)
        bar=fig.colorbar(q,cax=c,ticks=FixedLocator(ct))
        bar.ax.yaxis.set_major_formatter(FuncFormatter(
            lambda z,p: str(int(z)).replace("-","\N{MINUS SIGN}")))
        bar.ax.minorticks_off()
        bar.solids.set_edgecolor("face")
        bar.ax.tick_params(labelsize=8.6,length=2.4,pad=2.5)
        bar.outline.set_linewidth(.5)
        if bar.solids is not None: bar.solids.set_rasterized(False)
    sep(100)
    sep(223)
    head(235,"c","Sharp lower bound under mesh refinement","Geometric cut width")
    h,series=bounds()
    a=axes(left,247,wide,83)
    a.set_xscale("log",base=2)
    a.set_xlim(8.1,.862)
    a.set_ylim(53,70.5)
    a.set_yticks([54,58,62,66,70])
    a.set_xticks(h,labels=[f"{v:g}" for v in h])
    a.set_ylabel("Bound / width (%)",labelpad=4)
    a.set_xlabel("Element spacing (mm)",labelpad=2.6)
    for side in ["right","top"]: a.spines[side].set_visible(False)
    a.grid(visible=True,axis="y",color=grid,lw=.52,zorder=0)
    a.set_axisbelow(True)
    styles=[(15,orange,"o","-"),(60,navy,"s",(0,(5,2))),
            (120,teal,"^",(0,(2.6,1.8))),(240,"#715182","D",(0,(5,1.8,1.1,1.8)))]
    for width,col,shape,dashes in styles:
        z=series[width]
        a.plot(h,z,lw=1.35,color=col,ls=dashes,marker=shape,ms=4.6,
               markeredgewidth=.65,markeredgecolor="white",clip_on=False)
        a.annotate(f"{width} mm",(h[-1],z[-1]),xytext=(13,0),
                   textcoords="offset points",va="center",ha="left",
                   color=col,fontsize=9.3,fontweight="bold",annotation_clip=False)
    fig.savefig(ROOT/"notch.pdf",metadata={
        "Title":"Strains around a rectangular cut and mesh dependence of the lower bound",
        "Author":None,"CreationDate":None,"ModDate":None})
    plt.close(fig)

if __name__=="__main__":
    render()
