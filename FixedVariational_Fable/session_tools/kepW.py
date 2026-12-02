import sys,numpy as np
sys.path.insert(0,'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as k
for p in sys.argv[1:]:
    a=k.state(p); ev=a[:,12]<49185
    x,y=a[:,0]-3,a[:,1]-3;R=np.hypot(x,y)
    print(p[-60:],'cols sample',a[0])
    for c in range(4,12):
        v=a[ev,c];print(c,'min %.4g max %.4g at R=%.4f / R=%.4f'%(v.min(),v.max(),R[ev][v.argmin()],R[ev][v.argmax()]))
