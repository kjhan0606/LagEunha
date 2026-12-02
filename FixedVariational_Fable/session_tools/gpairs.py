import sys, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import cKDTree
for spec in sys.argv[1:]:
    name, d = spec.split('=', 1); f = max(glob.glob(d+'/khout.*.dat'), key=ks.stamp); z = ks.state(f); x = z[:, :2] % 1; dd, nn = cKDTree(x, boxsize=1).query(x, 2)
    q = dd[:, 1]/np.sqrt(.5*(z[:, 8]+z[nn[:, 1], 8])); print('%-8s t=%.3f  min d/sqrtV %.4f  cells with d < 0.3: %4d  < 0.2: %4d  < 0.1: %3d   max |W|/V %.3f' % (name, ks.stamp(f), q.min(), (q < .3).sum(), (q < .2).sum(), (q < .1).sum(), np.max(abs(z[:, 9]-np.median(z[:, 9]))/z[:, 8])))
