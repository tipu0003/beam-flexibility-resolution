"""Independent design generated after freezing the 0.07-span balancing rule."""
import mapdl as m
import numpy as np
import os,concurrent.futures as cf
def batch():
    rng=np.random.default_rng(8829727)
    for j in range(6):
        data=[('base',0,[],[.25,.75])]
        for i in range(12):
            c=int(rng.integers(387,814))/1200
            w=int(rng.integers(3,13))*14/1200 if i<8 else .035
            h=rng.uniform(.15,1) if i<8 else (.15 if i%2==0 else .50)
            beta=rng.uniform(-.02,.02)
            g=[(c,w,h)] if i<4 or i>=8 else [(c-2*w/7,w/7,h*3.5),(c+2*w/7,w/7,h*3.5)]
            data.append((f'f{j}{i:02d}',beta,g,[.25,.75]))
        yield 'fresh'+str(j),1200,0,data,4
if __name__=='__main__':
    with cf.ThreadPoolExecutor(max_workers=int(os.environ.get('N_WORKERS',6))) as p:
        assert all(list(p.map(m.run,batch())))
    pack={}
    for name,_,_,cases,_ in batch():
        for k,*_ in cases:
            u=-np.loadtxt(m.root/'jobs'/name/(k+'.dat'))
            # Only stations actually available to the analysis
            pack[name+'_'+k]=u[::6]
    np.savez_compressed(m.root/'fresh.npz',**pack)
