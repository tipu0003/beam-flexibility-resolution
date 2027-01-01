"""Reproduce measured displacement differences from Ma and Solís (2017), Figs 4,5.
Source CC BY 3.0, doi:10.1088/1742-6596/842/1/012007. Generated CSV is an
adaptation (vector plot digitisation), not the original DIC records.
Run with Python 3 and PyMuPDF 1.26.6. Do not use the fitted trend or legend.
"""
import csv
import hashlib
from pathlib import Path
import urllib.request

import fitz

url='https://idus.us.es/server/api/core/bitstreams/d5d220d9-2dca-4d17-b158-e11a445f3d72/content'
expected_sha256='07516738fdc3a9897898723fcfb890512397c3499388848f67cb8e48edab9bf7'
# Bottom, top, step in mm, read from each panel. The horizontal scale always
# runs from zero to 1200 mm with 200 mm increments.
limits=[
 (-.06,.04,.02),(-.08,.04,.02),(-.12,.02,.02),
 (-.12,.02,.02),(-.15,.05,.05),(-.20,.05,.05),
 (-.20,.05,.05),(-.20,.05,.05),(-.20,.05,.05),
 (-.20,.05,.05),(-.15,.05,.05),(-.20,.05,.05),
 (-.20,.00,.05),(-.15,.05,.05),(-.12,.02,.02),
 (-.10,.02,.02),(-.10,.02,.02),(-.10,.02,.02),
 (-.08,.02,.02),(-.06,.02,.02),(-.04,.03,.01)]
def extract(doc):
    rows=[]
    load_id=0
    for page,n in [(4,12),(5,9)]:
        drawings=doc[page].get_drawings()
        frames=[i for i,o in enumerate(drawings) if o['fill']==(1.,1.,1.) and 100<o['rect'].width<120 and 90<o['rect'].height<92]
        assert len(frames)==n
        for i,j in zip(frames,frames[1:]+[len(drawings)]):
            low,high,step=limits[load_id]
            load_id+=1
            f=drawings[i]['rect']
            panel=drawings[i:j]
            # Confirm y-tick pattern independently for every frame.
            yt=[(o['rect'].y0-f.y0)/f.height for o in panel if o['rect'].height==0 and .8<o['rect'].width<1.5 and abs(o['rect'].x0-f.x0)<.001]
            nt=round((high-low)/step)
            assert len(yt)==nt+1 and max(abs(v-(1-k/nt)) for k,v in enumerate(yt)) < .0003
            # Four Beziers forming a solid grey dot. The black trend has no fill.
            dots=[o['rect'] for o in panel if o['fill'] is not None and all(abs(c-.5)<1e-3 for c in o['fill']) and len(o['items'])==4 and all(x[0]=='c' for x in o['items'])]
            assert len(dots)==242 and all(1.56<m.width<1.6 and 1.56<m.height<1.6 for m in dots)
            xy=[(1200*((m.x0+m.x1)/2-f.x0)/f.width,high-(high-low)*((m.y0+m.y1)/2-f.y0)/f.height) for m in dots]
            # Last dot appears in the legend and lies out of order.
            assert 972<xy[-1][0]<974 and xy[-2][0]>1199
            xy=xy[:-1]
            assert all(x0<x1 for (x0,y0),(x1,y1) in zip(xy,xy[1:]))
            assert max(abs(x-5*k) for k,(x,y) in enumerate(xy))<1.4
            assert all(low-1e-6<=y<=high+1e-6 for x,y in xy)
            print('id %2d, min % .5f, max % .5f, ends % .5f % .5f'%(load_id,min(y for x,y in xy),max(y for x,y in xy),xy[0][1],xy[-1][1]))
            for k,(x,y) in enumerate(xy):
                rows.append([load_id,50+50*load_id,k+1,k*5,f'{x:.4f}',f'{y:.7f}'])
    assert len(rows)==21*241
    return rows

if __name__=='__main__':
    wd=Path(__file__).resolve().parent
    path=wd/'damas.pdf'
    if not path.exists():
        urllib.request.urlretrieve(url,path)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==expected_sha256
    with fitz.open(path) as doc:
        rows=extract(doc)
    with (wd/'ma2017_differences.csv').open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow('load_id,load_x_mm,station_id,x_nominal_mm,x_plot_mm,delta_u_mm'.split(','))
        w.writerows(rows)
