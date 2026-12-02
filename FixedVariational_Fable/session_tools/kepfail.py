import sys,numpy as np
sys.path.insert(0,'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as k
from scipy.spatial import cKDTree
for p in sys.argv[1:]:
    a=k.state(p);x,y=a[:,0]-3,a[:,1]-3;R=np.hypot(x,y);h2=np.median(a[a[:,12]<49185,8]);ev=a[:,12]<49185
    print(p[-70:],'t',k.stamp(p))
    for lo,hi in ((.5,.52),(.52,.56),(.56,.7),(.7,1.),(1.,1.5),(1.5,1.9),(1.9,1.96),(1.96,2.0)):
        s=ev&(R>=lo)&(R<hi);w=abs(a[s,9])/h2
        vr=(x[s]*a[s,2]+y[s]*a[s,3])/R[s]
        print(' R %.2f-%.2f n %5d |W|/h2 med %.3g max %.3g  V/h2 min %.3f max %.3f  |vr| max %.2e  U min %.3g'%(lo,hi,s.sum(),np.median(w),w.max(),a[s,8].min()/h2,a[s,8].max()/h2,abs(vr).max(),a[s,7].min()))
    d,j=cKDTree(a[:,:2]).query(a[:,:2],2);d=d[:,1]/np.sqrt(h2);j=j[:,1]
    for i in np.argsort(np.where(ev,d,9))[:5]:print('  close pair d/h %.4g ids %d %d R %.4f %.4f W/h2 %.3g %.3g V/h2 %.3g %.3g'%(d[i],a[i,12],a[j[i],12],R[i],R[j[i]],a[i,9]/h2,a[j[i],9]/h2,a[i,8]/h2,a[j[i],8]/h2))
    i=np.argmin(np.where(ev,a[:,8],9));print('  min V evolved: id %d R %.4f V/h2 %.3g W/h2 %.3g'%(a[i,12],R[i],a[i,8]/h2,a[i,9]/h2))
