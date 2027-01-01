"""Vector plate of the test procedures. Requires ReportLab and Liberation fonts or Arial.
No finite element fields enter this figure. The inset evaluates the closed-form
point response and the uniform-zone deficit for identical added flexibility.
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

W,H=466,497
out=Path(__file__).resolve().with_name('workflow.pdf')
c=Canvas(str(out),pagesize=(W,H),initialFontName='R',initialFontSize=9,invariant=1)
c.setTitle('Testing the spatial extent of a change in beam flexibility')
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
def dim(x,x2,y,z,lab):
    lin(x,y,x,z+3,border,.6);lin(x2,y,x2,z+3,border,.6)
    m=(x+x2)*.5
    arr(m,z,x,z,muted,.6,4.2,1.5);arr(m,z,x2,z,muted,.6,4.2,1.5)
    w=pdfmetrics.stringWidth(lab,'R',8.6)+5
    box(m-w/2,z-5,w,10,white)
    center(m,z+2.8,lab,8.6,muted)
def group(x,y,w,h,tag,main,dark,light,edge):
    # Narrow return faces suggest a raised plate without a drop-shadow halo.
    box(x+2,y+2,w,h,'#DDE5E9')
    box(x,y,w,h,white,edge,.72)
    height=21;dep=2.8
    poly([(x,y),(x+dep,y-dep),(x+w+dep,y-dep),(x+w,y)],edge)
    poly([(x+w,y),(x+w+dep,y-dep),(x+w+dep,y+height-dep),(x+w,y+height)],dark)
    grad(x,y,w,height,dark,light)
    lin(x,y+height-1,x+w,y+height-1,dark,.5)
    lin(x+22,y+4,x+22,y+height-4,edge,.6)
    center(x+11,y+14,tag,11,white,'B')
    txt(x+29,y+14,main,10.5,white,'B',lim=w-34)
def step(x,y,tag,main,color):
    disk(x+14,y-3,6.5,color)
    center(x+14,y+.3,str(tag),9.3,white,'B')
    txt(x+26,y,main,9.7,color,'B',lim=191)
def draw(x,y,rows,color=ink):
    for i,s in enumerate(rows):txt(x+26,y+i*11.8,s,9.2,color,lim=190)
def support(x,y,roller=False):
    poly([(x,y),(x-5.3,y+7),(x+5.3,y+7)],white,ink,.83)
    if roller:
        disk(x-3,y+8.6,1.45,white,ink,.65);disk(x+3,y+8.6,1.45,white,ink,.65);y+=3.2
    lin(x-8,y+7,x+8,y+7,ink,.85)
    for dx in [-5,-1,3,7]:lin(x+dx,y+7,x+dx-2.8,y+9.8,ink,.55)

left,right,width=2,239,222
group(2,4,459,113,'A','Four-point bending of the intact and current beam',navy,navyl,border)
lin(228,32,228,108,border,.6)
# Nominal beam geometry with one example zone.
x0,span,y0=19,191,62
def bx(mm):return x0+span*mm/3000
for xx in (bx(750),bx(2250)):
    center(xx,39,'1 kN',9,ink,'B')
    arr(xx,42,xx,y0-2,ink,1.35,6,3.3)
grad(x0,y0,span,7,'#D1DEE4','#A6BAC6',False)
poly([(x0,y0),(x0+3,y0-2),(x0+span+3,y0-2),(x0+span,y0)],'#E2EAEF',steel,.5)
poly([(x0+span,y0),(x0+span+3,y0-2),(x0+span+3,y0+5),(x0+span,y0+7)],steel)
p,q=bx(1080),bx(1500)
box(p,y0,q-p,7,'#EFBC8F')
poly([(p,y0),(p+3,y0-2),(q+3,y0-2),(q,y0)],'#F6D9BE',rust,.5)
for i in range(7):lin(p+4*i,y0+7,p+4*i+2.5,y0,rust,.5)
box(x0,y0,span,7,None,ink,.68)
support(x0,y0+7);support(x0+span,y0+7,True)
for mm in [750,2250]:lin(bx(mm),y0+7,bx(mm),93,border,.6)
for x1,x2,lab in [(0,750,'750'),(750,2250,'1,500'),(2250,3000,'750')]:
    dim(bx(x1),bx(x2),83,90,lab)
txt(114,48,'420 mm zone',8.7,rust,'B','c')
poly([(113,51),(113,53),((p+q)/2,53),((p+q)/2,59)],None,rust,.76,False)
center(114,108,'Beam dimensions in mm',8.7,muted)
# Exact analytical comparison over the central 420 mm, increasing downward displacement plotted upward.
lin(272,36,289,36,ink,1.35,[3,2]);txt(293,39,'One joint',8.7,ink)
lin(358,36,375,36,rust,1.55);txt(379,39,'Uniform zone',8.7,rust)
l,r,top,bot=272,447,45,92
def xx(t):return l+(t-.36)/.14*(r-l)
def yy(v):return bot-(v-440)/100*(bot-top)
A=.50*31250*.14;cent=.43
def joint(t):return A*(min(t,cent)-t*cent)
def zone(t):return joint(t)-A/(2*.14)*max(0,.07-abs(t-cent))**2
g=[.36+.14*i/100 for i in range(101)]
for v in [440,490,540]:
    lin(l,yy(v),r,yy(v),'#D7E2E8',.5)
    txt(l-4,yy(v)+2.7,str(v),8.2,muted,'R','r')
lin(l,top-1,l,bot,muted,.65);lin(l,bot,r,bot,muted,.65)
for pos in [1080,1290,1500]:
    ux=xx(pos/3000)
    lin(ux,bot,ux,bot+2,muted,.65)
    center(ux,bot+10,f'{pos:,}',8.25,muted)
c.saveState();c.translate(241,H-(top+bot)/2);c.rotate(90)
txt(0,H-2,'Change (µm)',8.5,muted,'R','c');c.restoreState()
center((l+r)/2,113,'Position (mm)',8.5,muted)
jp=[(xx(t),yy(joint(t))) for t in g];zp=[(xx(t),yy(zone(t))) for t in g]
poly(jp+zp[::-1],'#FBE2C9')
poly(jp,None,ink,1.36,False,[3,2]);poly(zp,None,rust,1.55,False)
# One method selected a priori.
for x,co in [(113,teal),(350,blue)]:
    lin(x,129,231.5,129,muted,1)
    arr(x,129,x,141,co,1.25,6)
lin(231.5,117,231.5,123,muted,1)
box(129,123,205,13,white)
center(231.5,132,'Select one protocol before the survey',9.25,ink,'B')
group(left,144,width,239,'B','Pilot and confirmation',teal,teall,'#8DBDB8')
group(right,144,width,239,'C','One current profile',blue,bluel,'#9AB9D4')
for x,co,lite in [(left,teal,'#9BCBC5'),(right,blue,'#ACC8DF')]:
    arr(x+14,184,x+14,255,lite,1.4,5.4)
    arr(x+14,271,x+14,313,lite,1.4,5.4)
step(left,180,1,'Select the interior gauge',teal)
# Two supports, ten exterior gauges and the chosen interior gauge.
x1,x2=left+29,left+211;y=198
lin(x1,y,x2,y,steel,1.3)
for x in (x1,x2):box(x-2.25,y-2.25,4.5,4.5,white,teal,.98)
for i in (1,2,3,4,5,15,16,17,18,19):
    disk(x1+i*(x2-x1)/20,y,2.15,teal)
x=x1+cent*(x2-x1)
poly([(x-4,y),(x,y-4),(x+4,y),(x,y+4)],rust)
arr(x+23,y-10,x+2,y-3,rust,.73,3.5)
txt(x+25,y-6,'Centroid',8.15,rust)
draw(left,214,['Fit drift and the two exterior lines using','ten gauges and both end readings. Pick','the station nearest the intersection.'])
step(left,266,2,'Repeat both surveys',teal)
draw(left,280,['Use new intact and current readings to','estimate both contrasts at the chosen','gauge. Propagate the reading errors.'])
step(left,324,3,'Test the proposed span',teal)
draw(left,338,['Require a positive margin at every mass','split. Test a zero span for a single joint.'])
grad(left+7,357,width-14,18,'#E0F3F0','#F6FBFA')
center(left+width/2,369.5,'Invert for a 95% lower limit on span',9,teal,'B')
step(right,180,1,'Subtract the intact profile',blue)
x1,x2=right+29,right+211;y=198;dx=(x2-x1)/14
lin(x1,y,x2,y,steel,1.15)
for i in range(15):disk(x1+i*dx,y,1.92,blue)
a=x1+6*dx;b=a+dx
lin(a,y,b,y,rust,1.55);disk(a,y,2.45,rust);disk(b,y,2.45,rust)
for x in [a,b]:lin(x,y-4,x,y-11,rust,.7)
lin(a,y-8,b,y-8,rust,.7)
txt(b+4,y-5.5,'5 mm cell',8.15,rust)
draw(right,214,['At 601 stations, whiten the differences','using the specified error correlation.','Consider all 300 cells between loads.'])
step(right,266,2,'Fit each candidate cell',blue)
draw(right,280,['Remove translation, tilt, uniform drift and','the two endpoint responses. Check the','shape and energy of the residuals.'])
step(right,324,3,'Exclude a cell if either test rejects',blue)
draw(right,338,['Local shape','Residual energy'])
for i,rate in enumerate(['2.0%','0.5%']):
    y=338+11.8*i
    lin(right+103,y-3,right+113,y-3,bluel,.85)
    txt(right+119,y,'Upper tail of '+rate,9.2,ink)
grad(right+7,357,width-14,18,'#E1EEF9','#F7FAFD')
center(right+width/2,369.5,'Rule out a joint only if all cells fail',9,blue,'B')
for x,co in [(113,teal),(350,blue)]:arr(x,383,x,395,co,1.25,6)
group(2,398,459,95,'D','Interpret the evidence for spread and extent',navy,navyl,border)
for x in [155,308]:lin(x,427,x,467,border,.65)
for x,co,title,a,b in [(78.5,muted,'Inconclusive result','Evidence against a single','joint is insufficient.'),(231.5,teal,'Spread detected','A single joint fails the test.','The span remains uncertain.'),(384.5,rust,'Span exceeds 60 mm','A further test rules out all','spans up to 60 mm.')]:
    center(x,435,title,9.8,co,'B')
    center(x,449,a,9,ink);center(x,460,b,9,ink)
grad(9,467,445,19,'#E8EFF3','#F7FAFC')
center(231.5,480,'In C, the 60 mm test requires independent errors. Omit the 12 inner stations in each 65 mm window.',8.7,ink,'R',435)
c.showPage();c.save()
