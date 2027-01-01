"""Extract Ma (2019), Universidad de Sevilla, App F.1-4. No synthetic input.
Obtain the thesis PDF via the repository and place it next to this script or
run directly to download. Requires Python, NumPy and PyMuPDF (tested 1.26.6).
"""
import fitz
import numpy as np
import csv
from pathlib import Path
import urllib.request
import hashlib

url='https://idus.us.es/server/api/core/bitstreams/036fd065-59ee-49b5-9c05-01fbe6d9df0b/content'
sha256='4a5b1fc45b68bb2bcb2ff9d5ca961da4cd0b1b797a5fb2af44b2c79b927fd13a'
wd=Path(__file__).resolve().parent
def read_panel(panel,words,right):
    f=panel[0]['rect']
    # Map y via left-hand ticks, using PDF numeric labels next to each tick.
    ticks=np.array([y['rect'].y0 for y in panel[:35] if y['rect'].height==0 and .8<y['rect'].width<1.5 and abs(y['rect'].x0-f.x0)<.001])
    labels=[]
    for t in ticks:
        match=[w[4] for w in words if f.x0-5<w[2]<f.x0 and abs((w[1]+w[3])/2-t)<1]
        assert len(match)==1
        labels.append(float(match[0]))
    assert len(labels)>=3 and np.all(np.diff(labels)>0)
    slope,intercept=np.polyfit(ticks,labels,1)
    assert np.max(np.abs(ticks*slope+intercept-labels))<.0005
    # X-axis checkpoint at 500 and 1000 mm. Frame runs from zero to 1200 mm.
    xt=np.unique([y['rect'].x0 for y in panel[:35] if y['rect'].width==0 and .8<y['rect'].height<1.5 and abs(y['rect'].y1-f.y1)<.001])
    assert np.max(np.abs((xt-f.x0)/f.width*1200-[0,500,1000]))<.02
    if not right:
        paths=[o for o in panel if len(o['items'])==240 and o['color']==(0.,0.,0.)]
        assert len(paths)==2 and paths[0]['dashes']!='[] 0' and paths[1]['dashes']=='[] 0'
        xy=[]
        for o in paths:
            assert all(t[0]=='l' for t in o['items'])
            xy.append([o['items'][0][1]]+[t[2] for t in o['items']])
        xy=np.array(xy)
    else:
        dots=[o['rect'] for o in panel if o['fill']==(0.,0.,0.) and len(o['items'])==4 and all(t[0]=='c' for t in o['items'])]
        assert len(dots)==241 and all(.66<m.width<.8 and .66<m.height<.8 for m in dots)
        xy=np.array([[[(m.x0+m.x1)/2,(m.y0+m.y1)/2] for m in dots]])
    xx=(xy[:,:,0]-f.x0)/f.width*1200
    yy=xy[:,:,1]*slope+intercept
    assert np.max(np.abs(xx-np.arange(241)*5))<.01
    return yy

def extract(doc):
    rows=[]
    for count in range(1,5):
        page=doc[161+count]
        drawings=page.get_drawings()
        words=page.get_text('words')
        frames=[i for i,o in enumerate(drawings) if o['fill']==(1.,1.,1.) and 90<o['rect'].width<125]
        assert len(frames)==10
        frames.append(len(drawings))
        for r,depth in enumerate([1,2,4,7,10]):
            i,j,k=frames[2*r:2*r+3]
            uR,uD=read_panel(drawings[i:j],words,False)
            du,=read_panel(drawings[j:k],words,True)
            err=np.abs(du-(uD-uR)).max()
            print('F.%d row %d // min(uR)=%.5f, min(uD)=%.5f, min(du)=%.5f, max mismatch %.6f mm'%(count,r+1,uR.min(),uD.min(),du.min(),err))
            assert err<.001
            depths=[10]*(count-1)+[depth]+[0]*(4-count)
            for s in range(241):
                rows.append([count,r+1,*depths,s+1,5*s,f'{uR[s]:.6f}',f'{uD[s]:.6f}',f'{du[s]:.6f}'])
    return rows

if __name__=='__main__':
    path=wd/'ma_thesis.pdf'
    if not path.exists():
        urllib.request.urlretrieve(url,path)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha256
    with fitz.open(path) as doc:
        rows=extract(doc)
    with (wd/'ma2019_aggregate.csv').open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow('fig_F,row_id,depth425_mm,depth775_mm,depth625_mm,depth525_mm,station_id,x_mm,sum_uR_mm,sum_uD_mm,sum_du_mm'.split(','))
        w.writerows(rows)
