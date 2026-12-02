import sys,numpy as np
sys.path.insert(0,'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as K
from scipy.spatial import cKDTree
for f in sys.argv[1:]:
    a=K.state(f);t=K.stamp(f)
    V=a[:,8];rho=a[:,6]/V;u=a[:,7]/a[:,6]
    o=np.argsort(V)[:6]
    tr=cKDTree(a[:,:2]);d,j=tr.query(a[:,:2],k=2)
    print('t=%.6f N=%d Vmin=%.3e Vmed=%.3e  rho max %.3f  dmin=%.3e (spacing %.3e)'%(t,len(a),V.min(),np.median(V),rho.max(),d[:,1].min(),np.sqrt(np.median(V))))
    for i in o:
        print('  id %d x=%.4f y=%.4f v=(%.3f,%.3f) m=%.3e V=%.3e rho=%.3f u=%.3e W=%.3e nn d=%.3e nn id %d rho_nn %.3f W_nn %.3e'%(a[i,12],a[i,0],a[i,1],a[i,2],a[i,3],a[i,6],V[i],rho[i],u[i],a[i,9],d[i,1],a[j[i,1],12],rho[j[i,1]],a[j[i,1],9]))
