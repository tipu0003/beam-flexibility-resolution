"""Simulate parallel optical channels with the same response and distinct noise in the same frames."""
from replay import *
def run(new=False):
    noise=np.load(here/'noise'/'stationary.npz')['dx'].astype(float)
    a=noise[:6].reshape(-1,len(x))
    a-=np.linalg.lstsq(aff,a.T,rcond=None)[0].T@aff.T
    acf=np.mean([np.correlate(v,v,'full')[600:]/601 for v in a],axis=0)
    scale=np.sqrt(acf[0])
    R=toeplitz((acf/acf[0])*np.exp(-np.arange(601)/60))
    if new:
        data=np.load(here/'noise'/'confirm.npz')['dx'].astype(float)
        assert data.shape==(12,9,601)
        data=data[:,:9,:]
        groups=[[4],[0,4,8],[0,2,4,6,8],list(range(9))]
        f='channel_check'
    else:
        data=noise[6:]
        groups=[[2],[0,2,4],list(range(5))]
        f='channel_design'
    allcases=list(extra_cases())
    rows=[]
    for kind in ['external','null2']:
        sel=[z for z in allcases if z[0]==kind]
        Y=[];ms=[]
        for g in groups:
            eps=data[:,g].mean(axis=1)*(.20*2**.5/scale)
            for j,z in enumerate(sel):
                Y.extend(z[7][::2]+eps)
                ms.extend([[kind,z[1],i,len(g)] for i in range(len(eps))])
        yes=dense(sel[0][6][::2],np.array(Y),R)
        rows.extend([m+[int(y)] for m,y in zip(ms,yes)])
    df=pd.DataFrame(rows,columns='kind case pair channels reject'.split())
    df.to_csv(out/(f+'.csv'),index=False)
    print(df.groupby(['kind','channels']).reject.agg(['sum','count','mean']))
if __name__=='__main__':run();run(True)
