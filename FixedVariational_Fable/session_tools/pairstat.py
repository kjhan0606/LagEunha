import sys, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import cKDTree
for spec in sys.argv[1:]:
    name, f = spec.split('=', 1); z = ks.state(f); t = ks.stamp(f); x = z[:, :2] % 1; dd, nn = cKDTree(x, boxsize=1).query(x, 2); d = dd[:, 1]; j = nn[:, 1]
    q = d/np.sqrt(.5*(z[:, 8]+z[j, 8])); win = (abs(z[:, 0]-.5) < 1/6) & (abs(z[:, 1]-.5) < 1/6); q = q[win]
    print('%-22s t=%.5f cells %6d  pairs d/sqrtV < 0.5: %5d  < 0.25: %4d  < 0.1: %3d  < 0.03: %3d   min %.4f' % (name, t, win.sum(), (q < .5).sum()//2, (q < .25).sum()//2, (q < .1).sum()//2, (q < .03).sum()//2, q.min()))
