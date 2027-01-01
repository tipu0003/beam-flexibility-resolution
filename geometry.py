"""Vector geometry, gauge layout and compliance profiles.
Run python geometry.py. All coordinates in the file figure are in points.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Rectangle, Polygon, Circle
from matplotlib.collections import LineCollection

mpl.rcParams.update({
    "font.family": "STIXGeneral", "mathtext.fontset": "stix",
    "pdf.fonttype": 42, "ps.fonttype": 42, "hatch.linewidth": .44,
    "axes.unicode_minus": True, "pdf.compression": 9,
})
navy, teal, orange = "#193650", "#00796b", "#ba481e"
muted, pale, grid = "#446176", "#c3d0d7", "#678599"
W,H=460.8,290
fig=plt.figure(figsize=(W/72,H/72),facecolor="white")
ax=fig.add_axes([0,0,1,1],xlim=(0,W),ylim=(H,0),frame_on=False)
ax.set_axis_off()

def line(x1,y1,x2,y2,color=navy,lw=.7,ls="-",z=3):
    ax.plot([x1,x2],[y1,y2],color=color,lw=lw,ls=ls,
            solid_capstyle="butt",dash_capstyle="butt",zorder=z)
def text(x,y,s,sz=9,align="center",color=navy,weight="normal",angle=0):
    ax.text(x,y,s,fontsize=sz,ha=align,va="center",color=color,
            fontweight=weight,rotation=angle,zorder=12)
def box(x,y,w,h,fill,edge=navy,lw=.65,z=2,hatch=None):
    ax.add_patch(Rectangle((x,y),w,h,fc=fill,ec=edge,lw=lw,
                           zorder=z,hatch=hatch))
def poly(xy,fill,edge="none",lw=.8,z=5):
    ax.add_patch(Polygon(xy,closed=True,fc=fill,ec=edge,lw=lw,
                         zorder=z,joinstyle="miter"))
def heading(y,letter,label,note):
    text(3,y,"("+letter+")",11,"left",navy,"bold")
    text(24,y,label,10.6,"left",navy,"bold")
    text(W-4,y,note,9,"right",muted)
def dim(x1,x2,y,s,color=navy,dy=-6.3):
    line(x1,y,x2,y,color,.55)
    for x,sign in ((x1,1),(x2,-1)):
        poly([(x,y),(x+sign*4.6,y-1.35),(x+sign*4.6,y+1.35)],color)
    text((x1+x2)/2,y+dy,s,8.8,color=color)
def vdim(x,yt,yb,s,color=navy):
    line(x,yt,x,yb,color,.55)
    for y,sign in ((yt,1),(yb,-1)):
        poly([(x,y),(x-1.3,y+sign*4.25),(x+1.3,y+sign*4.25)],color)
    text(x-7.2,(yt+yb)/2,s,8.8,color=color,angle=90)
def marker(x,y,kind):
    if kind=="fixed":
        ax.add_patch(Circle((x,y),2.48,fc=navy,ec="white",lw=.55,zorder=9))
    elif kind=="support":
        box(x-2.94,y-2.94,5.88,5.88,"white",teal,1.35,z=9)
    else:
        poly([(x,y-4.35),(x+4.35,y),(x,y+4.35),(x-4.35,y)],
             orange,"white",.6,z=9)

# (a) Beam drawn at one scale in x and y. The two sets of five field gauges
# also include the two load points. Load and constraint DOFs are at mid-depth.
heading(8.5,"a","Four-point bending and displacement gauges",
        r"Section $60\times60$ mm")
for x,k,s in [(34,"fixed","Exterior gauges at 150 mm spacing"),
              (210,"support","Support gauges"),
              (325,"adaptive",r"Adaptive gauge at $t=x/L$")]:
    marker(x,26,k)
    text(x+8.5,26,s,9,"left")
x0,x1=34,427
X=lambda t: x0+(x1-x0)*t
by=72
depth=(x1-x0)*60/3000
box(x0,by-depth/2,x1-x0,depth,"#eaf0f3",navy,.8)
box(X(.25),by-depth/2+.42,X(.75)-X(.25),depth-.84,"#c4e6df","none",0)
for p in [.25,.75]:
    px=X(p)
    text(px,41.5,"1 kN",9.5,weight="bold")
    line(px,47.5,px,61,navy,1.2)
    poly([(px,68.3),(px-2.9,60),(px+2.9,60)],navy)
    line(px,by+depth/2+2,px,112,muted,.46)
line(X(.25)+7,55,X(.75)-7,55,teal,.65)
for px in (X(.25)+7,X(.75)-7):
    line(px,52,px,58,teal,.7)
box(X(.5)-46.8,48,93.6,13,"white","none",0,5)
text(X(.5),55,"Constant moment",9.1,color=teal)
for i in range(1,6):
    for j in (i,20-i):
        marker(X(j/20),by,"fixed")
marker(X(.43),by,"adaptive")
for i,kind in ((0,"Pin"),(1,"Roller")):
    xx=X(i)
    marker(xx,by,"support")
    poly([(xx,by+3.8),(xx-7,by+14.3),(xx+7,by+14.3)],"white",navy,.82)
    gy=by+15.3
    if i:
        for offset in [-4.6,0,4.6]:
            ax.add_patch(Circle((xx+offset,by+16.65),1.72,fc="white",
                                ec=navy,lw=.65,zorder=5))
        gy=by+19
    line(xx-10,gy,xx+10,gy,navy,.82)
    for offset in (-7,-3,1,5,9):
        line(xx+offset,gy,xx+offset-3,gy+3,muted,.54)
    line(xx,gy+5,xx,132,muted,.46)
    text(xx+(15 if i==0 else -15),by+13.4,kind,8.6,
         "left" if i==0 else "right",muted)
for a,b,s in [(0,.25,"750 mm"),(.25,.75,"1500 mm"),(.75,1,"750 mm")]:
    dim(X(a),X(b),109,s)
dim(x0,x1,129,r"$L=3000$ mm")
line(3,140,W-3,140,pale,.52)
# (b) Relative added compliance as a function of the physical coordinate.
# The upper halves of the two profiles are not stacked. Their integrals
# are each 210 mm and their common first-moment centroid is x = 1290 mm.
heading(152,"b","Matched flexural compliance profiles",r"Centroid $c=0.43$")
one,two="#d4ebe6","#fce8df"
for x,col,fill,hat,s in [(75,teal,one,None,"One zone, 420 mm wide"),
                         (260,orange,two,"////","Two zones, 60 mm each")]:
    box(x,164,17,7,fill,col,.82,z=3,hatch=hat)
    text(x+23,168,s,9,"left")
xb=lambda x: 55+(x-1020)*(434-55)/540
yb=lambda v:254-35*v
xleft,xright=xb(1020),xb(1560)
for v in [0,.5,1.75]:
    y=yb(v)
    text(xleft-6,y,"0" if v==0 else f"{v:.2f}",8.65,"right")
    line(xleft-3,y,xleft,y,navy,.6)
    if v: line(xleft,y,xright,y,pale,.5,(0,(3,2)),z=1)
text(13,220,"Relative increase",9,angle=90)
def profile(xa,xe,h,fill,edge,hat=None):
    box(xb(xa),yb(h),xb(xe)-xb(xa),yb(0)-yb(h),fill,
        edge,0,z=2,hatch=hat)
    ax.plot([xb(xa),xb(xa),xb(xe),xb(xe)],
            [yb(0),yb(h),yb(h),yb(0)],color=edge,lw=1.1,
            zorder=5,solid_joinstyle="miter",solid_capstyle="butt")
profile(1080,1500,.5,one,teal)
for pos in (1170,1410):
    profile(pos-30,pos+30,1.75,two,orange,"////")
    line(xb(pos-30),yb(.5),xb(pos+30),yb(.5),teal,1.1,z=6)
    line(xb(pos),yb(1.75)+.5,xb(pos),yb(0),orange,.52,(0,(3,2)),z=6)
line(xb(1290),188,xb(1290),254,navy,.7,(0,(3.5,2.5)),z=7)
text(xb(1290),183,r"$x=1290$ mm",8.9)
line(xleft,182,xleft,yb(0),navy,.73,z=7)
line(xleft,yb(0),xright,yb(0),navy,.73,z=7)
for x in (1080,1170,1290,1410,1500):
    line(xb(x),yb(0),xb(x),yb(0)+3,navy,.62)
    text(xb(x),264,str(x),8.6)
text((xleft+xright)/2,277,r"Position $x$ (mm)",9.3)
line(3,287,W-3,287,pale,.52)

fig.savefig(Path(__file__).resolve().with_name("geometry.pdf"),
            metadata={"Title":"Four-point loading, compliance profiles",
                      "Author":None,"CreationDate":None,"ModDate":None})
plt.close(fig)
