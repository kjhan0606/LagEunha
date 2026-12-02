import os,sys
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gresho2d_compare.py')).read().split('def E(z)')[0])
import numpy as np
from scipy.spatial import cKDTree
for k,cp in runs.items():
    z=read_state(cp);x=z[:,:2]%1.0;r=np.linalg.norm(z[:,:2]-.5,axis=1);zone=(r>.2)&(r<.375)
    d,_=cKDTree(x,boxsize=1.0).query(x,k=2);dm=d[:,1]/np.sqrt(z[:,8])
    print('%-8s zone n=%d dmin/h: min %.3f p1 %.3f p10 %.3f median %.3f ; n(<0.2)=%d n(<0.3)=%d n(<0.35)=%d ; mass spread max|m/m0-1|=%.2e'%(k,zone.sum(),dm[zone].min(),np.percentile(dm[zone],1),np.percentile(dm[zone],10),np.median(dm[zone]),(dm[zone]<.2).sum(),(dm[zone]<.3).sum(),(dm[zone]<.35).sum(),np.abs(z[:,6]/np.median(z[:,6])-1).max()))
