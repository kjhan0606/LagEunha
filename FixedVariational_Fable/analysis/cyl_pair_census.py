#!/usr/bin/env python3
"""Census of close generator pairs and of generators inside the solid, over the snapshots of a cylinder run.
  cyl_pair_census.py <run_dir> [extra_snapshot ...]"""
import sys, glob
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler_score as ks

run = sys.argv[1]
C, R0 = np.array([2.5, 2.0]), 0.5
fs = sorted(glob.glob(run+'/to_t*/cylmat.*.dat'), key=ks.stamp) + sys.argv[2:]
ts = np.array([ks.stamp(f) for f in fs])
pick = []
for t in np.arange(np.floor(ts.min()), ts.max()+1e-9, 0.5):
    k = int(np.argmin(abs(ts-t)))
    if k not in pick:
        pick.append(k)
for f in sys.argv[2:]:
    pick.append(fs.index(f))
print('  t      cells  r<0.1  r<0.03 r<0.01 (r = nearest distance / sqrt(V));  in front region (x<2.5, wall<0.15): r<0.1 r<0.03 r<0.01 | inside the solid: count, deepest | min r at')
for k in pick:
    s = ks.state(fs[k])
    xy = s[:, :2]
    d, j = cKDTree(xy).query(xy, k=2)
    r = d[:, 1]/np.sqrt(s[:, 8])
    wall = np.hypot(xy[:, 0]-C[0], xy[:, 1]-C[1])-R0
    front = (xy[:, 0] < 2.5) & (wall < 0.15)
    inside = wall < 0
    i = int(np.argmin(r))
    print('%7.3f %7d %6d %6d %6d                                          %6d %6d %6d | %5d %9.2e | %.2e at (%.4f, %.4f) wall %.2e' % (
        ts[k], len(s), (r < .1).sum(), (r < .03).sum(), (r < .01).sum(), (front & (r < .1)).sum(), (front & (r < .03)).sum(),
        (front & (r < .01)).sum(), inside.sum(), wall.min(), r[i], *xy[i], wall[i]))
