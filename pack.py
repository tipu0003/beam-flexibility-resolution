"""Collect the first 96 neutral-axis data arrays after a MAPDL rerun."""
import numpy as np
from mapdl import root,tasks
pack={}
for name,*_ in tasks():
    d=np.genfromtxt(root/'fe'/(name+'.csv'),delimiter=',',names=True,dtype=None,encoding='utf8')
    for k in np.unique(d['case']):
        pack[name+'_'+k]=d['down_mm'][d['case']==k]
assert len(pack)==96
np.savez_compressed(root/'ansys.npz',**pack)
