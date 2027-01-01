"""Additional single-scan beam, plane and concentrated rotation checks, N-mm."""
from mapdl import *
import fresh
# Case design in 2.5 mm steps; no location repeats in this random draw.
def newcases():
    rng=np.random.default_rng(830179)
    for i,c in enumerate(rng.choice(np.arange(355,846),24,replace=False)):
        yield 'w%02d'%i,float(rng.uniform(-.02,.02)),[(c/1200,.035,.15)],[.25,.75]
def panels():
    for n in [1200,2400]:
        yield 'p'+str(n),n,n//50,[('base',0,[],[.25,.75])]+list(newcases())[:6],4
def spring(n,at):
    # Duplicate the left end of element at+1. Tie both translations and
    # transfer moment via a COMBIN14 rotational spring.
    b=setup(n,0)
    loc=b.index('e,ii,ii+1')
    b[loc:loc+1]=[f'*if,ii,eq,{at+1},then',f'n,{n+2},{at*3000/n},0,0',f'e,{n+2},ii+1','*else','e,ii,ii+1','*endif']
    loc=b.index('d,all,uz')
    b[loc:loc]=[f'cp,1,ux,{at+1},{n+2}',f'cp,2,uy,{at+1},{n+2}', 'et,2,14','keyopt,2,2,6','type,2','r,1,13714285714.285714','real,1',f'e,{at+1},{n+2}']
    return b
def extra(q):
    tag,n,m,cases,threads=q
    D=root/'jobs'/tag;D.mkdir(exist_ok=True,parents=True)
    if m:
        b=setup(n,m);b.insert(b.index('et,1,182')+1,'keyopt,1,1,2')
    else:
        b=spring(n,int(tag[1:]))
    for case in cases:
        s=stage(n,m,*case)
        if not m:s=[p for p in s if 'emodif' not in p]
        b+=s
    (D/'job.inp').write_text('\n'.join(b+['/exit,nosave','']))
    exe=os.environ.get('MAPDL_EXE',str(Path(os.environ['AWP_ROOT241'])/'ansys/bin/winx64/ANSYS241.exe'))
    r=subprocess.run([exe,'-b','-smp','-np',str(threads),'-j',tag,'-i','job.inp','-o','job.out'],cwd=D,capture_output=True,timeout=900)
    log=(D/'job.out').read_text(errors='replace')
    if r.returncode or '*** ERROR ***' in log:
        i=log.find('*** ERROR ***');raise RuntimeError(tag+log[i:i+400])
    print(tag,len(cases),log.count('*** WARNING ***'),flush=True)
    return True
def more():
    items=list(panels())
    for i in [395,470,583,606,775,818]:
        items.append(('s'+str(i),1200,0,[('point',.012,[],[.25,.75])],4))
    return items
def tasks2():
    for i in range(3):yield 'v'+str(i),1200,0,[('base',0,[],[.25,.75])]+list(newcases())[i::3],4
def dispatch(q):
    return run(q) if q[0].startswith(('v','fresh')) else extra(q)
if __name__=='__main__':
    # --reuse-fresh only skips rerunning existing raw FE jobs on disk.
    tasks=list(tasks2())+more()+list(fresh.batch())
    with cf.ThreadPoolExecutor(max_workers=int(os.environ.get('N_WORKERS',7))) as pool:
        assert all(list(pool.map(dispatch,[q for q in tasks if not ('--reuse-fresh' in sys.argv and q[0].startswith('fresh'))])))
    d={}
    for tag,n,m,cases,_ in tasks:
        for k,*_ in cases:
            y=-np.loadtxt(root/'jobs'/tag/(k+'.dat'))
            assert len(y)==n+1 and np.max(y)>3
            d[tag+'_'+k]=y[::n//1200]
    np.savez_compressed(root/'scan_fe.npz',**d)
