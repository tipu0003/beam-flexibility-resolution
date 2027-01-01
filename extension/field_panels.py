"""MAPDL 2024 R1 /POST1 exports for uniform and separated regions, N-mm-MPa."""
from pathlib import Path
import concurrent.futures as cf, os, sys, subprocess, re
import numpy as np
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent))
import mapdl as m
cases={'weak':[(.43,.035,.15)], 'uniform':[(.43,.14,.50)],'pair':[(.39,.02,1.75),(.47,.02,1.75)]}
def export(key):
    n,k=1200,24
    tag='roi'+key
    job=D/'jobs'/tag
    job.mkdir(exist_ok=True,parents=True)
    b=m.setup(n,k);b.insert(b.index('et,1,182')+1,'keyopt,1,1,2')
    for nm,groups in [('reference',[]),(key,cases[key])]:
        s=m.stage(n,k,nm,0,groups,[.25,.75])
        s[s.index('outres,all,none'):s.index('solve')]=['outres,all,last']
        s=s[:-1]
        b+=s
        if not groups:b+=['lcwrite,1,intact,l01','finish']
    left,right=(1140,1440) if key=='weak' else (990,1590)
    def window(a,z):
        return ['allsel,all',f'esel,s,cent,x,{a},{z}','nsle,s','/auto,1']
    b+=['/show,png,,0','/gfile,1800','/graphics,full','/view,1,0,0,1','/vup,1,y',
        '/rgb,index,100,100,100,0','/rgb,index,80,80,80,13','/rgb,index,60,60,60,14','/rgb,index,0,0,0,15',
        '/triad,off','/pnum,elem,0','/number,1','/plopts,date,0','/plopts,logo,1','/plopts,info,1',
        '/plopts,minm,0','/plopts,title,1','/plopts,frame,0','/plopts,file,0','dsys,0','rsys,0',
        '/edge,1,0','/dscale,1,off','/contour,1,9,auto']
    if key=='weak':
        b+=window(990,1590)+['/title,Mesh around weak zone','/number,2','eplot']
        b+=window(1220,1360)+['/title,Mesh at material interfaces','/pnum,mat,1','/number,1','eplot','/pnum,mat,0']
        b+=['allsel,all','/auto,1','/title,Vertical displacement (mm)','/dscale,1,35','plnsol,u,y,0,1','/dscale,1,off']
    b+=window(left,right)+['/title,Axial elastic strain (mm/mm)','/contour,1,9,-0.00030,,0.00030','plnsol,epel,x,0,1',
        '/contour,1,9,auto','/title,Axial stress (MPa)','plnsol,s,x,0,1',
        '/title,Shear stress (MPa)','plnsol,s,xy,0,1',
        '/title,Vertical displacement (mm)','plnsol,u,y,0,1',
        'allsel,all','lcfile,1,intact,l01','lcoper,sub,1',
        '*vget,dy(1),node,14413,u,y','*cfopen,difference,dat',f'*vlen,{n+1}','*vwrite,dy(1)','(E24.16)','*cfclos']
    b+=window(left,right)+['/title,Change in vertical displacement (mm)','/contour,1,9,auto','plnsol,u,y,0,1',
        '/title,Change in axial strain (mm/mm)','plnsol,epel,x,0,1','/show,close','finish','/exit,nosave']
    (job/'job.inp').write_text('\n'.join(b+['']))
    exe=str(Path(os.environ['AWP_ROOT241'])/'ansys/bin/winx64/ANSYS241.exe')
    r=subprocess.run([exe,'-b','-smp','-np','4','-j',tag,'-i','job.inp','-o','job.out'],cwd=job,timeout=450,capture_output=True)
    log=(job/'job.out').read_text(errors='ignore')
    print(tag,r.returncode,len(list(job.glob('*.png'))),re.findall(r'\*\*\* (?:WARNING|ERROR) \*\*\*.*?\n([\s\S]+?)\n\s*\n',log)[:4],flush=True)
    assert not r.returncode and '*** ERROR ***' not in log
    val=lambda nm:np.loadtxt(job/(nm+'.dat'))
    y=val(key)-val('reference')
    err=np.max(abs(val('difference')-y))
    print(key,'max difference from direct subtraction',err,'center:',y[516],flush=True)
    assert err<1.e-7
if __name__=='__main__':
    with cf.ThreadPoolExecutor(3) as pool:list(pool.map(export,cases))
