"""Post-development verification of the unknown-scale decision on fresh models."""
from scan_mapdl import *
def configs():
    rng=np.random.default_rng(921364)
    for j in range(4):
        tests=[('base',0,[],[.25,.75])]
        for i in range(4):
            x=int(rng.integers(380,821))
            tests.append((f'a{j}{i}',rng.uniform(-.03,.03),[(x/1200,.035,.15)],[.25,.75]))
        yield 'test'+str(j),1200,24,tests,4
    for k in [380,401,529,550,612,663,714,777]:
        yield 's'+str(k),1200,0,[('point',float(rng.uniform(-.03,.03)),[],[.25,.75])],4
if __name__=='__main__':
    jobs=list(configs())
    with cf.ThreadPoolExecutor(max_workers=int(os.environ.get('N_WORKERS',7))) as pool:
        assert all(list(pool.map(extra,jobs)))
    raw={tag+'_'+case[0]:-np.loadtxt(root/'jobs'/tag/(case[0]+'.dat')) for tag,_,_,ls,_ in jobs for case in ls}
    np.savez_compressed(root/'scan_external.npz',**raw)
