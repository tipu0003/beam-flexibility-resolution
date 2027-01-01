"""Dimensioned axonometric beam, alternative local changes and matched profiles.
Requires ReportLab and Liberation Sans or Arial. All dimensions are in mm.
This is an engineering schematic. The compliance profiles are prescribed inputs.
"""
from pathlib import Path
from math import hypot
import os
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor as col
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

for key,face,alt in [('R','Regular','arial'),('B','Bold','arialbd'),('I','Italic','ariali')]:
    paths=[Path(os.environ.get('FONT_DIR','/usr/share/fonts/truetype/liberation'))/f'LiberationSans-{face}.ttf',
           Path('/usr/share/fonts/truetype/liberation2')/f'LiberationSans-{face}.ttf',
           Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'/f'{alt}.ttf']
    pdfmetrics.registerFont(TTFont(key,str(next(f for f in paths if f.exists()))))

W,H=460,474
out=Path(__file__).resolve().with_name('model.pdf')
c=Canvas(str(out),pagesize=(W,H),initialFontName='R',initialFontSize=9,invariant=1)
c.setTitle('Beam geometry, local changes and matched compliance profiles')
c.setAuthor('')
ink='#142F45';muted='#3C5667';border='#AEBFCA';steel='#58748A'
navy='#16384F';navyl='#38647E';teal='#006D64';teall='#158981'
blue='#1D5087';bluel='#3874AC';rust='#AB450F';white='#FFFFFF';ghost='#E8EEF1'
c.setLineCap(1);c.setLineJoin(1)
def lin(x,y,x2,y2,stroke=ink,lw=.7,dash=None):
    c.saveState()
    if dash:c.setDash(dash)
    c.setStrokeColor(col(stroke));c.setLineWidth(lw)
    c.line(x,H-y,x2,H-y2);c.restoreState()
def box(x,y,w,h,fill=None,stroke=None,lw=.6):
    if fill:c.setFillColor(col(fill))
    if stroke:c.setStrokeColor(col(stroke));c.setLineWidth(lw)
    c.rect(x,H-y-h,w,h,fill=bool(fill),stroke=bool(stroke))
def poly(coords,fill=None,stroke=None,lw=.6,close=True,dash=None):
    p=c.beginPath();p.moveTo(coords[0][0],H-coords[0][1])
    for a,b in coords[1:]:p.lineTo(a,H-b)
    if close:p.close()
    if fill:c.setFillColor(col(fill))
    if stroke:c.setStrokeColor(col(stroke));c.setLineWidth(lw)
    if dash:c.setDash(dash)
    c.drawPath(p,stroke=bool(stroke),fill=bool(fill))
    if dash:c.setDash()
def disk(x,y,r,fill=ink,stroke=None,lw=.7):
    if fill:c.setFillColor(col(fill))
    if stroke:c.setStrokeColor(col(stroke));c.setLineWidth(lw)
    c.circle(x,H-y,r,fill=bool(fill),stroke=bool(stroke))
def grad(x,y,w,h,lo,hi,horiz=True):
    c.saveState()
    p=c.beginPath();p.rect(x,H-y-h,w,h);c.clipPath(p,fill=0,stroke=0)
    c.linearGradient(x,H-y,x+w if horiz else x,H-y if horiz else H-y-h,[col(lo),col(hi)],extend=True)
    c.restoreState()
def txt(x,y,s,size=9.2,color=ink,font='R',align='l',lim=None):
    w=pdfmetrics.stringWidth(s,font,size)
    if lim is not None and w>lim+.02:print(f'width {w:.1f} vs {lim}  {s}')
    if align=='r':x-=w
    if align=='c':x-=w/2
    c.setFont(font,size);c.setFillColor(col(color))
    c.drawString(x,H-y,s)
def center(x,y,s,sz=9.2,color=ink,font='R',lim=None):txt(x,y,s,sz,color,font,'c',lim)
def arr(x,y,u,v,color=muted,width=1,tip=5,half=None):
    d=hypot(u-x,v-y);dx=(u-x)/d;dy=(v-y)/d
    half=tip*.52 if half is None else half
    b=u-tip*dx;z=v-tip*dy
    lin(x,y,b,z,color,width)
    poly([(b+dy*half,z-dx*half),(u,v),(b-dy*half,z+dx*half)],color)
from math import sin,cos,radians,degrees,atan2,pi

pale='#CBDAE2';ice='#E5EEF2';lightteal='#CDECE5';warm='#FBE2D3';gold='#E78342'
def heading(y,tag,title,note):
    txt(3,y,'('+tag+')',10.7,navy,'B')
    txt(22,y,title,10.7,navy,'B')
    txt(W-3,y,note,8.9,muted,'R','r')
def rod(a,b,label,lw=.6,colr=muted,fontsize=8.75,labeloff=0):
    x,y=a;u,v=b;dx=u-x;dy=v-y
    mx=(u+x)/2;my=(v+y)/2
    arr(mx,my,x,y,colr,lw,4.7,1.45);arr(mx,my,u,v,colr,lw,4.7,1.45)
    c.saveState();c.translate(mx,H-my);c.rotate(-degrees(atan2(dy,dx)))
    wid=pdfmetrics.stringWidth(label,'R',fontsize)+4
    box(-wid/2,H-4.25+labeloff,wid,9,white)
    center(0,H+3+labeloff,label,fontsize,colr);c.restoreState()
def hatching(x,y,w,h,fill,stroke,pitch=5.1,thickness=.53):
    box(x,y,w,h,fill)
    c.saveState()
    p=c.beginPath();p.rect(x,H-y-h,w,h);c.clipPath(p,fill=0,stroke=0)
    for i in range(int((w+h)/pitch)+2):
        xx=x-h+pitch*i;lin(xx,y+h,xx+h,y,stroke,thickness)
    c.restoreState()
    box(x,y,w,h,None,stroke,.72)
def marker(x,y,kind):
    if kind=='support':
        box(x-2.5,y-2.5,5,5,white,teal,1.14)
    elif kind=='fixed':disk(x,y,2.45,navy,white,.63)
    else:poly([(x,y-4.2),(x+4.2,y),(x,y+4.2),(x-4.2,y)],rust,white,.77)
def support(x,y,roll=False):
    poly([(x,y+4),(x-6.4,y+14),(x+6.4,y+14)],white,navy,.84)
    if roll:
        for i in [-4.3,0,4.3]:disk(x+i,y+15.75,1.68,white,navy,.65)
        y+=3.45
    lin(x-9,y+14,x+9,y+14,navy,.85)
    for i in [-5,-1,3,7]:lin(x+i,y+14,x+i-3,y+17,steel,.53)
def cutmark(x,y,h):
    xm=x-2;xp=x+2
    poly([(x,y),(x,y+.33*h),(xm,y+.47*h),(xp,y+.55*h),(x,y+.68*h),(x,y+h)],None,navy,.89,False)
# A. Orthographic drawing of beam to a common scale in all three directions.
heading(11,'a','Four-point bending and gauge positions','Dimensions in mm')
for xx,kind,t in [(9,'fixed','Exterior gauge at 150 mm spacing'),(174,'support','End reading'),(255,'adaptive','Selected gauge at 1,290 mm')]:
    marker(xx,25,kind);txt(xx+7.4,28,t,8.8,muted)
az,el=radians(20),radians(12.5)
ca,sa=cos(az),sin(az);ce,se=cos(el),sin(el);scale=395/(3000*ca)
def vec(x,y,z):return (scale*(ca*x-sa*z),scale*(se*(sa*x+ca*z)-ce*y))
def P(x,y=0,z=0):
    u,v=vec(x,y,z);return 31+u,67+v
# Dimension chains on a plane parallel to the longitudinal axis.
for endpoint in [0,750,2250,3000]:
    x,y=P(endpoint)
    lin(x,y+(20 if endpoint in (0,3000) else 7),x,y+(51 if endpoint in (0,3000) else 34),border,.56)
for a,b,label,sy in [(0,750,'750',31),(750,2250,'1,500',31),(2250,3000,'750',31),(0,3000,'L = 3,000',47)]:
    t1=P(a);t2=P(b);rod((t1[0],t1[1]+sy),(t2[0],t2[1]+sy),label)
# Three visible beam faces. Pale green marks the constant moment region.
for a,b,face,top in [(0,750,'#C2D4DD','#E2EDF2'),(750,2250,'#AFDAD2','#D9EFEA'),(2250,3000,'#C2D4DD','#E2EDF2')]:
    poly([P(a,30,30),P(a,-30,30),P(b,-30,30),P(b,30,30)],face,navy,.66)
    poly([P(a,30,30),P(a,30,-30),P(b,30,-30),P(b,30,30)],top,navy,.66)
poly([P(3000,30,-30),P(3000,-30,-30),P(3000,-30,30),P(3000,30,30)],'#7393A4',navy,.67)
# Pin and roller, end readings, centerline gauge scheme.
for pos in [0,3000]:
    x,y=P(pos)
    support(x,y,pos==3000)
    txt(x+(-13 if pos else 12),y+14,'Roller' if pos else 'Pin',8.7,muted,'R','r' if pos else 'l')
for pos in (750,2250):
    x,y=P(pos)
    arr(x,y-30,x,y-4,rust,1.7,7.5,3.55)
    center(x,y-33,'1 kN',9.6,rust,'B')
for mm in [*range(150,751,150),*range(2250,2851,150)]:marker(*P(mm),'fixed')
for mm in [0,3000]:marker(*P(mm),'support')
marker(*P(1290),'chosen')
x,y=P(1290)
poly([(x,y-5),(x-9,y-19),(x-33,y-19)],None,rust,.68,False)
txt(x-32,y-23,'x = 1,290',8.6,rust)
x,y=P(1750)
poly([(x,y-5),(x-9,y-23),(x-45,y-23)],None,teal,.7,False)
txt(x-47,y-27,'Constant moment',8.55,teal)
# Compact orientation triad.
xt,yt=408,45
for a,b,k,lab,tx,ty in [(1,0,0,'x',6,3),(0,1,0,'y',0,-3),(0,0,1,'z',-5,4)]:
    vx,vy=vec(a,b,k)
    length=19 if lab!='z' else 15
    u,v=xt+vx*length/hypot(vx,vy),yt+vy*length/hypot(vx,vy)
    arr(xt,yt,u,v,navy,.88,5,2.0)
    center(u+tx,v+ty,lab,9.6,navy,'I')
disk(xt,yt,1.45,navy)
lin(3,153,W-3,153,border,.58)
# B. Alternative local models, drawn in elevation.
heading(166,'b','Alternative changes at a common section','Illustrative center at x = 1,290 mm')
lin(312,175,312,329,pale,.7)
x0,x1,mid=117,299,208
def beam(y):
    grad(x0,y,x1-x0,30,'#F2F7F9','#D2E0E6',False)
    lin(x0,y,x1,y,navy,.78);lin(x0,y+30,x1,y+30,navy,.78)
    for x in (x0,x1):cutmark(x,y,30)
def cel(y,title,line1,line2):
    txt(4,y+6,title,9.35,ink,'B',lim=108)
    txt(4,y+18,line1,8.67,muted,lim=108)
    txt(4,y+29,line2,8.67,muted,lim=108)
def xdim(a,b,y,z,label):
    ey=z+(-3 if z<y else 3)
    lin(a,y,a,ey,steel,.55);lin(b,y,b,ey,steel,.55)
    rod((a,z),(b,z),label)
def vdim(x,y,b,u,label):
    ex=u+(-3 if u<x else 3)
    lin(x,y,ex,y,steel,.55);lin(x,b,ex,b,steel,.55)
    rod((u,b),(u,y),label)
cel(189,'Weakened zone','Bending compliance','increases by 15%')
beam(189)
hatching(mid-26.25,189,52.5,30,'#C5E9E1',teal,5.2)
xdim(mid-26.25,mid+26.25,189,179,'105')
lin(mid,185,mid,222,navy,.52,[4,2,1,2])
cel(238,'Rotational spring','Tied translations','Relative rotation')
beam(238)
box(mid-1,237,2,32,white)
for xx in [mid-1,mid+1]:lin(xx,238,xx,268,navy,.68)
# Conventional torsional spring symbol, center coincident with the pin.
cy=253
disk(mid,cy,10.85,white)
poly([(mid-37,cy),(mid-17,cy),(mid-12,cy+6),(mid-9,cy+6)],None,rust,.98,False)
pts=[]
for i in range(201):
    u=i/200;r=10.75*(1-u)+2.*u;ph=pi*.82+u*(4*pi+.18*pi)
    pts.append((mid+r*cos(ph),cy+r*sin(ph)))
poly(pts+[(mid+15,cy),(mid+37,cy)],None,rust,1.15,False)
disk(mid,cy,1.7,white,rust,.9)
disk(mid-37,cy,1.55,rust);disk(mid+37,cy,1.55,rust)
cel(288,'Rectangular cut','Full width removed','over the lower 15 mm')
beam(288)
box(mid-15,310.5,30,8.5,white)
poly([(mid-15,318),(mid-15,310.5),(mid+15,310.5),(mid+15,318)],None,rust,1.18,False)
lin(mid,284,mid,319,navy,.52,[4,2,1,2])
xdim(mid-15,mid+15,318,328,'60')
# Both transverse sections use the same scale, including the missing strip.
x=360;side=46
center(386,180,'Intact section',9.2,ink,'B')
hatching(x,199,side,side,ice,steel,5.25,.42)
xdim(x,x+side,199,190,'60')
vdim(x,199,245,x-13,'60')
lin(x-4,222,x+side+4,222,navy,.55,[4,2,1,2])
center(386,264,'Section through cut',9.2,ink,'B')
hatching(x,284,side,.75*side,ice,steel,5.25,.42)
poly([(x,318.5),(x,330),(x+46,330),(x+46,318.5)],None,rust,.7,False,[2.1,1.9])
lin(x,318.5,x+side,318.5,rust,1.03)
xdim(x,x+side,284,275,'60')
vdim(x,284,318.5,x-13,'45')
lin(x+side,318.5,425,318.5,steel,.55);lin(x+side,330,425,330,steel,.55)
arr(421,309,421,318.5,muted,.62,4,1.25);arr(421,338,421,330,muted,.62,4,1.25)
lin(421,318.5,421,330,steel,.5)
txt(426,327,'15',8.75,rust)
lin(3,341,W-3,341,border,.58)
# C. Piecewise constant changes in flexibility, plotted on common axes.
heading(354,'c','Matched distributions of added compliance','Common centroid at x = 1,290 mm')
box(65,363,15,7,lightteal,teal,.7);txt(85,370,'One 420 mm zone',8.9,teal)
hatching(287,363,15,7,warm,rust,4.5,.54);txt(307,370,'Two 60 mm zones',8.9,rust)
xmap=lambda mm:46+(mm-1020)/540*399
ymap=lambda h:445-34*h
c.saveState();c.translate(11,H-415);c.rotate(90)
txt(0,H,'Relative increase',8.9,ink,'R','c');c.restoreState()
for val,s in [(0,'0'),(.50,'0.50'),(1.75,'1.75')]:
    y=ymap(val)
    txt(40,y+3,s,8.65,muted,'R','r')
    lin(43,y,46,y,ink,.55)
    if val>0:lin(46,y,445,y,pale,.58,[2,1.5])
box(xmap(1080),ymap(.50),xmap(1500)-xmap(1080),17,lightteal,teal,.94)
for pos in [1170,1410]:
    hatching(xmap(pos-30),ymap(1.75),xmap(pos+30)-xmap(pos-30),34*1.75,warm,rust,5,.53)
    lin(xmap(pos-30),ymap(.5),xmap(pos+30),ymap(.5),teal,.94)
    lin(xmap(pos),ymap(1.75),xmap(pos),ymap(0),rust,.59,[3,1.5])
lin(xmap(1290),378,xmap(1290),445,navy,.75,[4,1.5,1,1.5])
lin(46,379,46,445,ink,.74);lin(46,445,445,445,ink,.74)
for mm in [1080,1170,1290,1410,1500]:
    x=xmap(mm)
    lin(x,445,x,448,ink,.63)
    center(x,457,f'{mm:,}',8.6,muted)
center(245.5,471,'Position along the span (mm)',9.3,ink)
c.showPage();c.save()
