"""Fifteen /POST1 views of the nominal slots. Requires ANSYS MAPDL 2024 R1.
Run as python fields.py NEW_DIRECTORY. Linear superposition of all 19 loads.
"""
from pathlib import Path
import os,sys,subprocess,shutil,hashlib
import numpy as np
import concurrent.futures as cf
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'resolution_checks'))
import mapdl_checks as m
def render(h):
    c=(2,1,425,775,h)
    row=m.solution(c)
    loc=m.P/f'c21_425_775_{h}'
    start=(loc/'job.inp').read_text().split('outres,all,none')[0]
    lines=[start,'outres,all,last','solve','finish','/post1','set,last',
           '*get,dy,node,1551,u,y','*cfopen,check,dat','*vwrite,dy','(E24.16)','*cfclos',
           '/show,png,,0','/gfile,1600','/graphics,full','/view,1,0,0,1','/vup,1,y',
           '/rgb,index,100,100,100,0','/rgb,index,80,80,80,13','/rgb,index,60,60,60,14','/rgb,index,0,0,0,15',
           '/triad,off','/pnum,elem,0','/number,1','/plopts,date,0','/plopts,logo,1','/plopts,info,1',
           '/plopts,minm,0','/plopts,title,1','/plopts,frame,0','/plopts,file,0',
           'dsys,0','rsys,0','/edge,1,0','/dscale,1,off','/contour,1,9,auto',
           'esel,s,cent,x,755,795','nsle,s','/auto,1',
           f'/title,Axial stress - {h} mm second slot (MPa)','/contour,1,16,-4800,,1600','plnsol,s,x,0,1','/contour,1,9,auto']
    if h==4:
        lines+=['/title,Second slot - 0.5 mm elements','/number,2','eplot','/number,1']
        for nm,var in [('Transverse stress (MPa)','s,y'),('In-plane shear stress (MPa)','s,xy'),
                       ('Maximum principal stress (MPa)','s,1'),('Minimum principal stress (MPa)','s,3'),
                       ('Equivalent stress (MPa)','s,eqv'),('Axial elastic strain','epel,x'),
                       ('Engineering shear strain','epel,xy'),('Transverse elastic strain','epel,y'),
                       ('Horizontal displacement (mm)','u,x'),('Vertical displacement (mm)','u,y'),
                       ('Displacement magnitude (mm)','u,sum')]:
            lines.extend(['/title,'+nm,'plnsol,'+var+',0,1'])
    tag='slot'+str(h)
    lines+=['/show,close','finish','/exit,nosave']
    (loc/'display.inp').write_text('\n'.join(lines)+'\n')
    exe=os.environ.get('MAPDL_EXE',str(Path(os.environ['AWP_ROOT241'])/'ansys/bin/winx64/ANSYS241.exe'))
    r=subprocess.run([exe,'-b','-smp','-np','4','-j',tag,'-i','display.inp','-o','display.out'],cwd=loc,timeout=500,capture_output=True)
    log=(loc/'display.out').read_text(errors='ignore')
    paths=sorted(loc.glob('slot*.png'))
    assert not r.returncode and '*** ERROR ***' not in log and len(paths)==(13 if h==4 else 1)
    assert abs(float((loc/'check.dat').read_text())+row[8+155])<1.e-7
    for p in paths:
        shutil.copy2(p,m.P/p.name)
        print(p.name,p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':
    with cf.ThreadPoolExecutor(3) as pool:list(pool.map(render,[2,4,7]))
