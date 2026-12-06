# Closest neighbour pairs and generator-to-wall statistics near the cylinder (any generators, no fixed id list).
# python3 cyl_close_pairs.py <snapshot...>
import sys, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import cKDTree
C = np.array([2.5, 2.0]); Rc = 0.5
print('       t   pairs d<0.1h  d<0.03h  d<0.01h   smallest d/h (angle)   max |dW|/d^2 of pairs d<0.3h   generators within 0.02h of wall / inside')
for f in sys.argv[1:]:
    S = ks.state(f); h = np.sqrt(np.median(S[:, 8])); r = np.hypot(S[:, 0]-C[0], S[:, 1]-C[1]); P = S[r < 3]
    T = cKDTree(P[:, :2]); pr = T.query_pairs(0.3*h, output_type='ndarray')
    d = np.hypot(*(P[pr[:, 0], :2]-P[pr[:, 1], :2]).T); s = np.abs(P[pr[:, 0], 9]-P[pr[:, 1], 9])/d**2
    k = d.argmin(); a = np.degrees(np.arctan2(P[pr[k, 0], 1]-C[1], P[pr[k, 0], 0]-C[0])) % 360
    g = (np.hypot(P[:, 0]-C[0], P[:, 1]-C[1])-Rc)/h
    print('%8.4f   %6d   %6d   %6d      %.2e (%5.1f)        %9.3g               %4d / %d' % (ks.stamp(f), (d < 0.1*h).sum(), (d < 0.03*h).sum(), (d < 0.01*h).sum(), d[k]/h, a, s.max(), (g < 0.02).sum(), (g < 0).sum()))
