"""Plane-stress predictions for open top slots. Requires licensed MAPDL 2024 R1.
Run from a new output directory, or pass the output path as the first argument.
Lengths in mm, force in N. Each job starts with a new database.
"""
import os, pathlib, sys, subprocess, csv
from concurrent.futures import ThreadPoolExecutor
import numpy as np
P=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else 'jobs').resolve()
P.mkdir(parents=True,exist_ok=True)
def followup():
 rng=np.random.default_rng(361901)
 A=rng.choice(np.arange(302,600),12,replace=False)
 B=rng.choice(np.arange(601,900),12,replace=False)
 for a,b in zip(A.tolist(),B.tolist()):
  yield (2,1,b,a,-1)
  for dep in [-1,1,2,4,7,10]:
   yield (2,1,a,b,dep)
def registered():
 rng=np.random.default_rng(140122)
 A=rng.choice(np.arange(301,600),8,replace=False)
 B=rng.choice(np.arange(601,900),8,replace=False)
 pairs=list(zip(A.tolist(),B.tolist()))
 for i in [0,0,600,600]:
  a=int(rng.integers(304,434));b=int(rng.integers(a+100,596))
  pairs.append((a,b) if i==0 else (1200-a,1200-b))
 for a,b in pairs:
  for dep in [-1,1,2,4,7,10]:
   yield (2,1,a,b,dep)
def cases():
 for k,w in [(1,2),(2,2),(2,1),(4,1)]:
  for dep in [0,-1,1,2,4,7,10]:
   yield (k,w,425,775,dep)
 for a,b in [(335,665),(360,790),(390,865),(445,710),(480,840),(505,675),(545,810),(575,735)]:
  for dep in [-1,1,2,4,7,10]:
   yield (2,1,a,b,dep)
def solution(c):
 k,w,a,b,depth=c
 name=f'c{k}{w}_{a}_{b}_'+('s' if depth<0 else str(depth))
 out=P/name
 out.mkdir(exist_ok=True)
 nx,ny=1200*k,20*k
 nn=nx+1
 ap=['/batch','/prep7','/nopr','et,1,182','keyopt,1,3,3','keyopt,1,1,2','r,1,80','real,1','mp,ex,1,210000','mp,prxy,1,0.30',
     'n,1,0,0',f'n,{nn},1200,0',f'fill,1,{nn},{nx-1}',f'ngen,{ny+1},{nn},1,{nn},1,0,{1/k}',f'e,1,2,{nn+2},{nn+1}',f'egen,{nx},1,1',f'egen,{ny},{nn},1,{nx}']
 slots=[] if depth==0 else [(a,10)]+([(b,depth)] if depth>0 else [])
 for z,h in slots:
  ap+=['allsel,all',f'esel,s,cent,x,{z-w/2},{z+w/2}',f'esel,r,cent,y,{20-h},20','edele,all']
 ap+=['allsel,all','nsle,s','nsel,inve','ndele,all','allsel,all','*get,nel,elem,0,count','d,1,ux','d,1,uy',f'd,{nn},uy']
 for mm in range(150,1051,50):ap+=[f'f,{k*mm+1},fy,-1177.2']
 ap+=['finish','/gopr','/solu','antype,static','outres,all,none','outres,nsol,last','outres,rsol,last','solve','finish','/post1','set,last','*get,fl,node,1,rf,fy',f'*get,fr,node,{nn},rf,fy',f'*dim,dd,array,{nn}', '*vget,dd(1),node,1,u,y','*cfopen,uy,dat','*vwrite,nel,fl,fr','(3E24.16)',f'*vlen,{nn}','*vwrite,dd(1)','(E24.16)','*cfclos','finish','/exit,nosave']
 (out/'job.inp').write_text('\n'.join(ap)+'\n')
 exe=os.environ.get('MAPDL_EXE',str(pathlib.Path(os.environ.get('AWP_ROOT241',''))/'ansys/bin/winx64/ANSYS241.exe'))
 r=subprocess.run([exe,'-b','-smp','-np','4','-j',name,'-i','job.inp','-o','job.out'],cwd=out,capture_output=True,timeout=600)
 log=(out/'job.out').read_text(errors='ignore')
 if r.returncode or '*** ERROR ***' in log:raise RuntimeError((name,r.returncode,log[-1200:]))
 with (out/'uy.dat').open() as file:
  n,L,R=map(float,file.readline().split())
  y=-np.loadtxt(file)[::5*k]
 assert int(n)==nx*ny-w*k*k*sum(h for _,h in slots),(name,n)
 assert abs(L+R-19*1177.2)<.02 and abs(L-R)<.02 and len(y)==241 and y[120]>45 and y[120]<100,(name,L,R,y[120])
 print(name,int(n),round(y[120],4),round(L+R-19*1177.2,6),flush=True)
 return [*c,int(n),L,R,*y]
if __name__=='__main__':
 tasks=list(registered() if '--registered' in sys.argv else followup() if '--followup' in sys.argv else cases())
 if '--pilot' in sys.argv:tasks=[tasks[0],tasks[11]]
 with ThreadPoolExecutor(max_workers=int(os.environ.get('N_WORKERS',5))) as ex:
  with (P/'slot.csv').open('w',newline='') as f:
   writer=csv.writer(f)
   writer.writerow(['elements_per_mm','kerf','first','second','depth','elements','left_N','right_N']+[f'y{i}' for i in range(241)])
   for row in ex.map(solution,tasks):writer.writerow(row);f.flush()
