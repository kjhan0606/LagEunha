#!/usr/bin/env python3
"""Close pairs at the cylinder wall: find the closest pairs of the failure state and follow them back in time.
  cyl_pair_track.py <run_dir> <failure_snapshot> [x y]   (x y: position to look at; default the closest pair)"""
import sys, glob
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler_score as ks

run, fail = sys.argv[1], sys.argv[2]
C, R0 = np.array([2.5, 2.0]), 0.5
s = ks.state(fail)
t_fail = ks.stamp(fail)
xy = s[:, :2]
tree = cKDTree(xy)
d, j = tree.query(xy, k=2)
order = np.argsort(d[:, 1])
print('failure state t=%.6f  cells %d' % (t_fail, len(s)))
print('closest pairs (separation, position, wall distance, ids):')
seen = set()
pairs = []
for i in order[:40]:
    k = j[i, 1]
    key = tuple(sorted((int(s[i, 12]), int(s[k, 12]))))
    if key in seen:
        continue
    seen.add(key)
    wall = np.hypot(*(xy[i]-C))-R0
    rel = s[k, 2:4]-s[i, 2:4]
    sep = xy[k]-xy[i]
    closing = np.dot(rel, sep)/np.linalg.norm(sep)
    print('  d %.3e at (%.6f, %.6f) wall %.3e ids %d %d | V %.3e %.3e U/m %.4g %.4g W %.3e %.3e | closing speed %.3e' % (
        d[i, 1], *xy[i], wall, *key, s[i, 8], s[k, 8], s[i, 7]/s[i, 6], s[k, 7]/s[k, 6], s[i, 9], s[k, 9], closing))
    pairs.append(key)
    if len(pairs) == 6:
        break
ids = pairs[0] if len(sys.argv) < 5 else None
if len(sys.argv) >= 5:
    p = np.array([float(sys.argv[3]), float(sys.argv[4])])
    dd, ii = tree.query(p, k=2)
    ids = tuple(sorted(int(s[q, 12]) for q in ii))
print('history of the pair', ids)
fs = sorted(glob.glob(run+'/to_t*/cylmat.*.dat'), key=ks.stamp)
fs = [f for f in fs if ks.stamp(f) <= t_fail+1e-9][-40:] + [fail]
h = 2*np.sqrt(4*12/127176.)      # mean spacing of the box 12 x 4 with 127176 cells (approximate)
for f in fs:
    a = ks.state(f)
    at = {int(r[12]): r for r in a if int(r[12]) in ids}
    if len(at) < 2:
        print('  t=%.5f: ids missing' % ks.stamp(f))
        continue
    p, q = at[ids[0]], at[ids[1]]
    sep = q[:2]-p[:2]
    dist = np.linalg.norm(sep)
    rel = q[2:4]-p[2:4]
    closing = np.dot(rel, sep)/dist
    wp, wq = np.hypot(*(p[:2]-C))-R0, np.hypot(*(q[:2]-C))-R0
    print('  t=%.5f  d %.3e  wall %.3e %.3e  v1 (%.2e %.2e) v2 (%.2e %.2e)  closing %.3e  V %.2e %.2e  rho %.3f %.3f  U/m %.4g %.4g  W %.2e %.2e' % (
        ks.stamp(f), dist, wp, wq, *p[2:4], *q[2:4], closing, p[8], q[8], p[6]/p[8], q[6]/q[8], p[7]/p[6], q[7]/q[6], p[9], q[9]))
