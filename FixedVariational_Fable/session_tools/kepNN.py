import sys,numpy as np
sys.path.insert(0,'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as k
from scipy.spatial import cKDTree
a=k.state(sys.argv[1]);x,y=a[:,0]-3,a[:,1]-3;R=np.hypot(x,y);h=np.sqrt(a[:,8])
d,j=cKDTree(a[:,:2]).query(a[:,:2],2);d=d[:,1];j=j[:,1]
o=np.argsort(d/h)[:10]
for i in o:
    q=j[i];vr=lambda c:(x[c]*a[c,2]+y[c]*a[c,3])/R[c]
    print('id %d-%d d/h %.4g R %.5f %.5f vr %.3e %.3e W/h2 %.3e %.3e V %.4g %.4g U %.3g %.3g'%(a[i,12],a[q,12],d[i]/h[i],R[i],R[q],vr(i),vr(q),a[i,9]/a[i,8],a[q,9]/a[q,8],a[i,8],a[q,8],a[i,7],a[q,7]))
ev=a[:,12]<49185
print('evolved R range',R[ev].min(),R[ev].max(),'max |vr| evolved',np.abs((x*a[:,2]+y*a[:,3])/R)[ev].max())
