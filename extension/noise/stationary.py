"""Peshave et al. (2024), Set 1 stationary pairs. License CC BY 4.0.
DOI 10.5281/zenodo.13375616. Only the directory and selected TIFF byte
ranges are requested. Run "python stationary.py" and "python summarize.py" in this directory.
Alternatively supply a local copy of the full Repository.zip as the first argument.
Install numpy, scipy, pillow. No vendor DIC software used.
"""
import urllib.request, io, sys, zipfile, time
url='https://zenodo.org/records/13375616/files/Repository.zip?download=1'
def _fetch(span):
 with urllib.request.urlopen(urllib.request.Request(url,headers={'Range':'bytes='+span}),timeout=70) as r:
  assert r.status==206,(r.status,r.headers.get('Content-Length'))
  rng=r.headers['Content-Range']; data=r.read()
  return rng,data
def fetch(span):
 for attempt in range(3):
  try:
   return _fetch(span)
  except Exception as exc:
   if attempt==2: raise
   time.sleep(5+5*attempt)
class Archive(io.RawIOBase):
 def __init__(self):
  span,data=fetch('-262144'); self.n=int(span.split('/')[1]); self.p=0
  self.start=self.n-len(data);self.buf=data;self.cache=[]
 def seekable(self):return True
 def seek(self,offset,whence=0):self.p=[0,self.p,self.n][whence]+offset; return self.p
 def tell(self):return self.p
 def get(self,lo,hi):
  if lo>=hi:return b''
  if lo>=self.start:return self.buf[lo-self.start:hi-self.start]
  for a,b,d in self.cache:
   if lo>=a and hi<=b:return d[lo-a:hi-a]
  span,data=fetch(f'{lo}-{hi-1}')
  assert span.startswith(f'bytes {lo}-{hi-1}/') and len(data)==hi-lo
  return data
 def read(self,n=-1):
  start=self.p;self.p=min(self.n,self.p+n) if n>=0 else self.n
  return self.get(start,self.p)
r=None if len(sys.argv)>1 else Archive()
z=zipfile.ZipFile(sys.argv[1] if r is None else r)
files=z.infolist()
import numpy as np,hashlib
from scipy.ndimage import gaussian_filter,shift
from PIL import Image
def frame(f):
 a=f.header_offset; b=a+30+len(f.filename)+len(f.extra)+f.compress_size+150
 if r is not None: r.cache=[(a,b,r.get(a,b))]
 dat=z.read(f)
 return Image.open(io.BytesIO(dat)),hashlib.sha256(dat).hexdigest()
sel=[f for f in files if f.filename.startswith('Set 1/') and f.filename.endswith('_0.tiff')]
assert len(sel)==100
X=np.array([1120,1184,1248,1312,1376])
Y=np.arange(124,1925,3)
def solve(a,b,h=14):
 # Pixels in the original images. 0-based coordinates.
 I=gaussian_filter(a,1.)
 J=gaussian_filter(b,1.)
 m=.5*(I+J)
 # Fourth-order centered gradients. The margin to each window is > 6 px.
 def grad(x,d):
  return (np.roll(x,2,d)-8*np.roll(x,1,d)+8*np.roll(x,-1,d)-np.roll(x,-2,d))/12
 A=[grad(m,1),grad(m,0),m]
 target=I-J
 def avg(im):
  c=np.pad(im.cumsum(0).cumsum(1),((1,0),(1,0)))
  x=X[:,None]-1080; y=Y[None,:]-80
  return (c[y+h+1,x+h+1]-c[y+h+1,x-h]-c[y-h,x+h+1]+c[y-h,x-h])/(2*h+1)**2
 avgA=[avg(v) for v in A]; avgt=avg(target)
 H=np.stack([np.stack([avg(u*v)-p*q for v,q in zip(A,avgA)],-1) for u,p in zip(A,avgA)],-1)
 rhs=np.stack([avg(u*target)-p*avgt for u,p in zip(A,avgA)],-1)
 motion=np.linalg.solve(H,rhs[...,None])[...,0]
 return motion[:,:,0],np.max(np.linalg.cond(H))
rows=[]; files_used=[]; sha=[]; conditions=[]
for k in range(12):
 pair=[]
 for idx in [2*k,2*k+1]:
  f=sel[idx];assert f.filename==f'Set 1/Image_{idx:04d}_0.tiff'
  img,hashvalue=frame(f)
  assert img.size==(2448,2048) and img.mode=='L'
  pair.append(np.asarray(img.crop((1080,80,1416,1968)),dtype=float))
  files_used.append(f.filename);sha.append(hashvalue)
 a,b=pair
 if k==0:
  # Small prescribed motion on the measured reference texture.
  control,_=solve(a,shift(a,(-.02,.03),order=3,mode='reflect'))
  print('control',np.mean(control),np.std(control),flush=True)
 dx,cond=solve(a,b);rows.append(dx);conditions.append(cond)
 print('pair',k,'mean,sd,cond',dx.mean(),dx.std(),cond,flush=True)
 time.sleep(.45)
np.savez_compressed('stationary.npz',dx=np.array(rows,dtype=np.float32),x=X,y=Y,names=files_used,sha256=sha,control=control,max_cond=conditions)
