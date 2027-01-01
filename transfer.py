"""Additional planar cuts and moment-matched zones with enhanced strain."""
from mapdl import *
def cases():
    # One proportional correction from the left loading station on the 800 mesh only.
    z=np.load(root/'checks.npz')
    b=z['x800_base'][200]
    h=1.75*(z['x800_uni'][200]-b)/(z['x800_two'][200]-b)
    return {'base':None,'adjust':[(.39,.02,h),(.47,.02,h)],'cut15':15,'cut60':60,'cut120':120,'cut240':240,'uni':[(.43,.14,.5)],'two':[(.39,.02,1.75),(.47,.02,1.75)]}
def solve(q):
    n,k=q; m=n//50; name='r%d_%s'%(n,k)
    D=root/'jobs'/name;D.mkdir(exist_ok=True,parents=True)
    b=setup(n,m); b.insert(b.index('et,1,182')+1,'keyopt,1,1,2')
    val=cases()[k]; h=3000/n
    if isinstance(val,int):
        assert (val/2/h)%1==0
        b+=['/prep7',f'esel,s,cent,x,{1290-val/2+.1*h},{1290+val/2-.1*h}','esel,r,cent,y,-30,-15','edele,all','allsel,all','finish']
    b+=stage(n,m,k,0,val if isinstance(val,list) else [],[.25,.75])
    if k=='cut60' and n==1600:
        N=(m+1)*(n+1)
        b=b[:-1]+[f'*dim,xx,array,{N}',f'*dim,yy,array,{N}','*vget,xx(1),node,1,u,x','*vget,yy(1),node,1,u,y','*cfopen,allxy,dat',f'*vlen,{N}','*vwrite,xx(1),yy(1)','(2E24.16)','*cfclos','finish']
    (D/'job.inp').write_text('\n'.join(b+['/exit,nosave','']))
    exe=os.environ.get('MAPDL_EXE',str(Path(os.environ['AWP_ROOT241'])/'ansys/bin/winx64/ANSYS241.exe'))
    r=subprocess.run([exe,'-b','-smp','-np','4','-j',name,'-i','job.inp','-o','job.out'],cwd=D,capture_output=True,timeout=420)
    log=(D/'job.out').read_text(errors='replace')
    if r.returncode or '*** ERROR ***' in log:
        i=log.find('*** ERROR ***');raise RuntimeError(name+log[i:i+300])
    arr=-np.loadtxt(D/(k+'.dat'))
    assert len(arr)==n+1 and 3<arr[n//2]<6
    print(name,arr[n//2],log.count('*** WARNING ***'),flush=True)
    if k=='cut60' and n==1600:
        U=np.loadtxt(D/'allxy.dat').reshape(m+1,n+1,2)
        # include 150 mm on either side, mask cells during plotting
        np.savez_compressed(root/'notch.npz',U=U[:,608:769,:])
    return name,arr

if __name__=='__main__':
    items=[(1600,'adjust'),(1600,'cut60'),(800,'adjust')]+[(3200,k) for k in cases()]
    with cf.ThreadPoolExecutor(max_workers=int(os.environ.get('N_WORKERS',5))) as p:
        pack=dict(p.map(solve,items))
    np.savez_compressed(root/'transfer.npz',**pack)
