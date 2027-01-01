"""Additional planar cuts and moment-matched zones with enhanced strain."""
from mapdl import *
def cases():
    return {'base':None,'cut15':15,'cut60':60,'cut120':120,'cut240':240,'uni':[(.43,.14,.5)],'two':[(.39,.02,1.75),(.47,.02,1.75)]}
def solve(q):
    n,k=q; m=n//50; name='x%d_%s'%(n,k)
    D=root/'jobs'/name;D.mkdir(exist_ok=True,parents=True)
    b=setup(n,m); b.insert(b.index('et,1,182')+1,'keyopt,1,1,2')
    val=cases()[k]; h=3000/n
    if isinstance(val,int):
        assert (val/2/h)%1==0
        b+=['/prep7',f'esel,s,cent,x,{1290-val/2+.1*h},{1290+val/2-.1*h}','esel,r,cent,y,-30,-15','edele,all','allsel,all','finish']
    b+=stage(n,m,k,0,val if isinstance(val,list) else [],[.25,.75])
    (D/'job.inp').write_text('\n'.join(b+['/exit,nosave','']))
    exe=os.environ.get('MAPDL_EXE',str(Path(os.environ['AWP_ROOT241'])/'ansys/bin/winx64/ANSYS241.exe'))
    r=subprocess.run([exe,'-b','-smp','-np','4','-j',name,'-i','job.inp','-o','job.out'],cwd=D,capture_output=True,timeout=420)
    log=(D/'job.out').read_text(errors='replace')
    if r.returncode or '*** ERROR ***' in log:
        i=log.find('*** ERROR ***');raise RuntimeError(name+log[i:i+300])
    arr=-np.loadtxt(D/(k+'.dat'))
    assert len(arr)==n+1 and 3<arr[n//2]<6
    print(name,arr[n//2],log.count('*** WARNING ***'),flush=True)
    return name,arr
if __name__=='__main__':
    with cf.ThreadPoolExecutor(max_workers=int(os.environ.get('N_WORKERS',7))) as p:
        pack=dict(p.map(solve,[(n,k) for n in (400,800,1600) for k in cases()]))
    np.savez_compressed(root/'checks.npz',**pack)
