"""Paired and exterior-load verification, mm, N, MPa. Requires licensed MAPDL."""
import concurrent.futures as cf,os,subprocess,sys,time,hashlib,csv
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
# Intervals use normalized span. Extra compliance is additive relative to intact.
def scenarios(kind):
    yield 'base',0,[],[.25,.75]
    if kind=='survey':
        for j,c in enumerate([.35,.43,.52,.63,.665]):
            for k,w in enumerate([.035,.07,.105,.14]):
                for m,h in enumerate([.15,.5,1.]):
                    drift=[-.02,0,.02][(j+k+m)%3]
                    yield 's%d%d%d'%(j,k,m),drift,[(c,w,h)],[.25,.75]
    elif kind=='equiv':
        for i,f in enumerate([[.10],[.20],[.25],[.75],[.80],[.90],[.25,.75]]):
            for name,groups in [('uni',[(.43,.14,.5)]),('two',[(.39,.02,1.75),(.47,.02,1.75)])]:
                yield name+str(i),0,groups,f
    else:
        for name,groups in [('uni',[(.43,.14,.5)]),('two',[(.39,.02,1.75),(.47,.02,1.75)]),
                             ('thin',[(.43,.04,.5)]),('weak',[(.43,.04,.15)]),('shift',[(.61,.08,.5)])]:
            yield name,0,groups,[.25,.75]
def setup(n,m):
    j=m//2*(n+1)
    b=['/batch','/prep7','/nopr']
    if m:
        b+=['et,1,182','keyopt,1,3,3','r,1,60','real,1',f'*do,jj,0,{m}',f'*do,ii,0,{n}',
            f'n,1+ii+jj*{n+1},ii*3000/{n},jj*60/{m}-30','*enddo','*enddo',
            f'*do,jj,0,{m-1}',f'*do,ii,1,{n}',f'nn=ii+jj*{n+1}',f'e,nn,nn+1,nn+{n+2},nn+{n+1}','*enddo','*enddo']
    else:
        b+=['et,1,188','keyopt,1,3,3','sectype,1,beam,rect','secdata,60,60',f'*do,ii,0,{n}',
             f'n,ii+1,ii*3000/{n},0,0','*enddo',f'*do,ii,1,{n}','e,ii,ii+1','*enddo',
             'd,all,uz','d,all,rotx','d,all,roty']
    b+=[f'd,{j+1},ux',f'd,{j+1},uy',f'd,{j+n+1},uy',f'*dim,dy,array,{n+1}','/gopr','finish']
    return b
def stage(n,m,name,beta,patches,loads):
    j=m//2*(n+1)
    b=['/prep7','allsel,all','fdele,all,all',f'mp,ex,1,{200000/(1+beta):.13f}','mp,prxy,1,0.3','emodif,all,mat,1']
    # SET can replace the constraint set when only nodal results were written.
    if m==0:b+=['d,all,uz','d,all,rotx','d,all,roty']
    b+=[f'd,{j+1},ux',f'd,{j+1},uy',f'd,{j+n+1},uy']
    for idx,(c,w,h) in enumerate(patches,2):
        u,v=(c-w/2)*n,(c+w/2)*n
        assert abs(round(u)-u)+abs(round(v)-v)<1e-7
        b+=[f'mp,ex,{idx},{200000/(1+beta+h):.13f}',f'mp,prxy,{idx},0.3',
            f'esel,s,cent,x,{u*3000/n+.1*3000/n:.8f},{v*3000/n-.1*3000/n:.8f}',f'emodif,all,mat,{idx}','allsel,all']
    for f in loads:b+=[f'f,{j+1+round(n*f)},fy,-1000']
    b+=['finish','/solu','antype,static','outres,all,none','outres,nsol,last','solve','finish','/post1','set,last',
        f'*vget,dy(1),node,{j+1},u,y',f'*cfopen,{name},dat',f'*vlen,{n+1}','*vwrite,dy(1)','(E24.16)','*cfclos','finish']
    return b
def run(item):
    nm,n,m,cases,threads=item
    D=root/'jobs'/nm
    D.mkdir(exist_ok=True,parents=True)
    b=setup(n,m)
    for case in cases:b+=stage(n,m,*case)
    (D/'job.inp').write_text('\n'.join(b+['/exit,nosave','']))
    exe=os.environ.get('MAPDL_EXE',str(Path(os.environ['AWP_ROOT241'])/'ansys/bin/winx64/ANSYS241.exe'))
    res=subprocess.run([exe,'-b','-smp','-np',str(threads),'-j',nm,'-i','job.inp','-o','job.out'],cwd=D,capture_output=True,timeout=800)
    log=(D/'job.out').read_text(errors='replace')
    err=[s.strip() for s in log.splitlines() if '*** ERROR ***' in s]
    if err or res.returncode:
        print('FAILED',nm,res.returncode,err[:2],res.stdout[-200:],flush=True)
        return False
    out=root/'fe'
    out.mkdir(exist_ok=True)
    dest=out/(nm+'.csv')
    with dest.open('w',newline='') as fh:
        writer=csv.writer(fh);writer.writerow(['case','x_over_L','down_mm'])
        for name,*_ in cases:
            z=-np.loadtxt(D/(name+'.dat'))
            assert len(z)==n+1 and abs(z[n//2])>.1 and abs(z[0])+abs(z[-1])<1.e-8
            for i,y in enumerate(z):writer.writerow([name,format(i/n,'.12g'),format(y,'.15g')])
    print(nm,len(cases),hashlib.sha256(dest.read_bytes()).hexdigest()[:16],flush=True)
    return True
def tasks():
    ss=list(scenarios('survey'))
    for i in range(3):yield 'survey'+str(i),1200,0,[ss[0]]+ss[1+i::3],4
    yield 'equiv',1200,0,list(scenarios('equiv')),4
    for i in [400,800,1600]:yield 'plane'+str(i),i,i//50,list(scenarios('plane')),4
if __name__=='__main__':
    jobs=[t for t in tasks() if len(sys.argv)==1 or t[0] in sys.argv[1:]]
    with cf.ThreadPoolExecutor(max_workers=int(os.environ.get('N_WORKERS',7))) as pool:
        if not all(list(pool.map(run,jobs))):sys.exit(1)
