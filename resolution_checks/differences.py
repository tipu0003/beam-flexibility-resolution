"""Audit all same-setup increments by the weaker of the two side increments."""
from check import data,base,pd,np,out
d=pd.read_csv(base/'extension/ma2019_aggregate.csv').iloc[::241,2:6].to_numpy()
i=pd.read_csv(out/'increments.csv')
j=pd.read_csv(out/'comparison.csv').query('set=="increment"').reset_index(drop=True)
D=d[i.stop-1]-d[i.start-1]
assert np.all(D>=0)
V=np.array([np.max(D[:,[0,3]],1),np.max(D[:,[1,2]],1)])
i['smaller_mm']=V.min(0)
i['scan']=j.scan
i['whole']=j.whole
i['score']=j[['left','right']].min(axis=1)
i.to_csv(out/'sides.csv',index=False)
print(i.groupby(['opposite','smaller_mm','sites']).agg(n=('scan','size'),raw=('screened','sum'),scan=('scan','sum'),whole=('whole','sum'),maximum=('score','max')))
