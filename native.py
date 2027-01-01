"""ANSYS MAPDL 2024 R1 native graphics, no external field reconstruction."""
import mapdl as m
from pathlib import Path
import os,subprocess,concurrent.futures as cf
def render(n):
    k=n//50; tag='native'+str(n)
    D=m.root/'jobs'/tag;D.mkdir(exist_ok=True,parents=True)
    b=m.setup(n,k);b.insert(b.index('et,1,182')+1,'keyopt,1,1,2')
    h=3000/n
    b+=['/prep7',f'esel,s,cent,x,{1260+.1*h},{1320-.1*h}','esel,r,cent,y,-30,-15','edele,all','allsel,all','finish']
    s=m.stage(n,k,'cut60',0,[],[.25,.75])
    b+=s[:s.index('outres,all,none')]+['outres,all,last','solve','finish','/post1','set,last',
        '/show,png,,0','/gfile,1800','/graphics,full','/view,1,0,0,1','/vup,1,y',
        '/rgb,index,100,100,100,0','/rgb,index,80,80,80,13','/rgb,index,60,60,60,14','/rgb,index,0,0,0,15',
        '/triad,off','/pnum,elem,0','/number,1','/plopts,date,0','/plopts,logo,1','/plopts,info,1',
        '/plopts,minm,0','/plopts,title,1','/plopts,frame,0','/plopts,file,0',
        'esel,s,cent,x,1140,1440','nsle,s','/auto,1','dsys,0','rsys,0',
        '/title,Plane stress - 60 mm cut - mesh detail (mm)','/edge,1,0','/number,2','eplot','/number,1',
        '/edge,1,0','/dscale,1,off','/contour,1,12,auto','/title,Axial elastic strain (mm/mm)','plnsol,epel,x,0,1',
        '/title,Engineering shear strain (mm/mm)','plnsol,epel,xy,0,1',
        '/title,Axial stress (MPa)','plnsol,s,x,0,1',
        '/title,In-plane shear stress (MPa)','plnsol,s,xy,0,1','/show,close','finish','/exit,nosave']
    inp=D/'job.inp';inp.write_text('\n'.join(b+['']))
    exe=os.environ.get('MAPDL_EXE',str(Path(os.environ['AWP_ROOT241'])/'ansys/bin/winx64/ANSYS241.exe'))
    r=subprocess.run([exe,'-b','-smp','-np','4','-j',tag,'-i','job.inp','-o','job.out'],cwd=D,timeout=450,capture_output=True)
    log=(D/'job.out').read_text(errors='ignore')
    import re
    print(n,r.returncode,[(p.name,p.stat().st_size) for p in D.glob('*.png')],re.findall(r'\*\*\* (?:WARNING|ERROR) \*\*\*.*?\n([\s\S]+?)\n\s*\n',log)[:6],flush=True)
    assert not r.returncode and '*** ERROR ***' not in log and len(list(D.glob('*.png')))>=5
if __name__=='__main__':
    with cf.ThreadPoolExecutor(2) as pool:list(pool.map(render,[800,1600]))
