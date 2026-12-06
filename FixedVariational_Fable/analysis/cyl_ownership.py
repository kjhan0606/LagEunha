# Where does a face between two neighbouring generators NOT lie between them (|W_i - W_j| > d^2)?  Delaunay neighbours
# of the generators within rmax of the cylinder centre.  python3 cyl_ownership.py <snapshot> [rmax]
import sys, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import Delaunay
C = np.array([2.5, 2.0]); Rc = 0.5
S = ks.state(sys.argv[1]); rmax = float(sys.argv[2]) if len(sys.argv) > 2 else 1.5
r = np.hypot(S[:, 0]-C[0], S[:, 1]-C[1]); sel = np.where(r < rmax)[0]; P = S[sel]
tri = Delaunay(P[:, :2]); e = np.vstack([tri.simplices[:, [0, 1]], tri.simplices[:, [1, 2]], tri.simplices[:, [2, 0]]]); e.sort(1); e = np.unique(e, axis=0)
d2 = ((P[e[:, 0], :2]-P[e[:, 1], :2])**2).sum(1); dW = np.abs(P[e[:, 0], 9]-P[e[:, 1], 9]); s = dW/d2
h = np.sqrt(np.median(S[:, 8])); ok = np.sqrt(d2) < 3*h          # true neighbours only (the hull of the selection has long edges)
viol = np.where((s > 1) & ok)[0]
cells = np.unique(e[viol].ravel())
print('%s: %d generators within %.2f of the centre, %d neighbour pairs, %d pairs with |dW| > d^2 (%d generators involved)' % (sys.argv[1].split('/')[-1], len(sel), rmax, ok.sum(), len(viol), len(cells)))
ang = np.degrees(np.arctan2(P[cells, 1]-C[1], P[cells, 0]-C[0])); gap = np.hypot(P[cells, 0]-C[0], P[cells, 1]-C[1])-Rc
for lo, hi, nm in ((150, 180.01, 'front upper'), (-180, -150, 'front lower'), (-30, 30, 'rear'), (30, 150, 'top'), (-150, -30, 'bottom')):
    m = (ang >= lo) & (ang < hi); print('  %-12s generators involved %4d, of them within 0.02 of the wall %4d, farthest from the wall %.3f' % (nm, m.sum(), (m & (gap < 0.02)).sum(), gap[m].max() if m.any() else 0))
o = np.argsort(-s*ok)[:8]
print('largest |dW|/d^2:')
for k in o:
    a, b = P[e[k, 0]], P[e[k, 1]]
    print('  ids %9d %9d  |dW|/d^2 %.3g  d/h %.2e  angle %.1f  wall gaps %.2e %.2e' % (a[12], b[12], s[k], np.sqrt(d2[k])/h, np.degrees(np.arctan2(a[1]-C[1], a[0]-C[0])), np.hypot(*(a[:2]-C))-Rc, np.hypot(*(b[:2]-C))-Rc))
# generators of wall cells: gap distribution
wall = np.where(np.hypot(P[:, 0]-C[0], P[:, 1]-C[1])-Rc < 0.2*h)[0]
print('generators closer than 0.2 h to the wall: %d; by angle from the front (deg): %s' % (len(wall), np.histogram(np.abs(np.degrees(np.arctan2(P[wall, 1]-C[1], P[wall, 0]-C[0]))), bins=[0, 30, 60, 90, 120, 150, 170, 180.01])[0]))
