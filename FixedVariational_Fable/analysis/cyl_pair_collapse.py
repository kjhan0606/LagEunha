# Close generator pairs near the front of the cylinder in a run directory: python3 cyl_pair_collapse.py <dir> [more dirs ...]
# Columns of the snapshots (kepler_score.state): x y vx vy ax ay mass U V W pi inertia id
import sys, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import cKDTree
C = np.array([2.5, 2.0]); Rc = 0.5
files = []
for d in sys.argv[1:]:
    files += sorted(glob.glob(d+'/cylmat.*.dat'), key=ks.stamp) + sorted(glob.glob(d+'/khdiag.*stop.dat'))
last = ks.state(files[-1]); n = len(last)
h = np.sqrt(np.median(last[:, 8]))                      # typical spacing from the median cell volume
r = np.hypot(last[:, 0]-C[0], last[:, 1]-C[1])
sel = np.where((r < Rc+0.15) & (last[:, 0] < C[0]))[0]   # front half, within 0.15 of the wall
T = cKDTree(last[sel, :2]); dd, jj = T.query(last[sel, :2], k=2)
o = np.argsort(dd[:, 1])[:12]
print('last file %s  cells %d  median spacing %.5f' % (files[-1].split('/')[-1], n, h))
print('closest pairs in the front region of the last state (distance / spacing):')
pairs = []
for k in o:
    a, b = sel[k], sel[jj[k, 1]]
    if (b, a) in pairs: continue
    pairs.append((a, b))
    A, B = last[a], last[b]
    ang = lambda P: np.degrees(np.arctan2(P[1]-C[1], P[0]-C[0]))
    print('  ids %6d %6d  d %.3e (%.2e h)  wall gap %.2e %.2e  angle %.2f %.2f  V %.2e %.2e  rho %.3f %.3f  P %.3f %.3f' % (A[12], B[12], dd[k, 1], dd[k, 1]/h,
          np.hypot(*(A[:2]-C))-Rc, np.hypot(*(B[:2]-C))-Rc, ang(A), ang(B), A[8], B[8], A[6]/A[8], B[6]/B[8], 0.4*A[7]/A[8], 0.4*B[7]/B[8]))
ida, idb = last[pairs[0][0], 12], last[pairs[0][1], 12]
print('history of the closest pair (ids %d %d): t, distance, distance/h, wall gaps, relative speed along the line of centres, strain rate -d(ln d)/dt' % (ida, idb))
prev = None
for f in files:
    S = ks.state(f); t = ks.stamp(f) if 'khdiag' not in f else float('nan')
    ia = np.where(S[:, 12] == ida)[0]; ib = np.where(S[:, 12] == idb)[0]
    if not len(ia) or not len(ib): continue
    A, B = S[ia[0]], S[ib[0]]; e = B[:2]-A[:2]; d = np.hypot(*e); e /= d
    vrel = np.dot(B[2:4]-A[2:4], e)
    rate = '' if prev is None or not np.isfinite(t) else '%.3f' % (-(np.log(d)-np.log(prev[1]))/(t-prev[0]))
    print('  %-28s t %8.5f  d %.3e (%.2e h)  gaps %.2e %.2e  v_rel %+.3e  |v| %.3e %.3e  rate %s' % (f.split('/')[-1][:28], t, d, d/h, np.hypot(*(A[:2]-C))-Rc, np.hypot(*(B[:2]-C))-Rc, vrel, np.hypot(*A[2:4]), np.hypot(*B[2:4]), rate))
    if np.isfinite(t): prev = (t, d)
