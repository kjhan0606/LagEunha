#!/usr/bin/env python3
"""Signed distance of the generators to the 128-gon of the cylinder (negative = inside the solid polygon) over snapshots,
and of the failing pair. cyl_polygon_dist.py <run_dir> <failure_snapshot> <id1> <id2>"""
import sys, glob, re, math
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler_score as ks
M = '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'
t = open(M+'/Exam/gfs_material_fixed_cylinder_data.h').read()
X = np.array([float.fromhex(v) for v in re.search(r'gfs_fixed_cylinder_x\[128\]=\{([^}]*)\}', t).group(1).split(',')])
Y = np.array([float.fromhex(v) for v in re.search(r'gfs_fixed_cylinder_y\[128\]=\{([^}]*)\}', t).group(1).split(',')])
ex, ey = np.roll(X, -1)-X, np.roll(Y, -1)-Y
L = np.hypot(ex, ey)
nx, ny = ey/L, -ex/L                       # outward if the vertices run counter-clockwise; fixed below
if np.mean(nx*(X-2.5)+ny*(Y-2)) < 0:
    nx, ny = -nx, -ny
def sdist(p):
    d = (p[:, 0, None]-X[None])*nx[None]+(p[:, 1, None]-Y[None])*ny[None]   # signed distance to every facet line
    return d.max(1)                                                          # convex polygon: > 0 outside
run, fail, i1, i2 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
fs = sorted(glob.glob(run+'/to_t*/cylmat.*.dat'), key=ks.stamp)+[fail]
ts = np.array([ks.stamp(f) for f in fs])
print('  t       inside the polygon: count, deepest | wall cells (d<0.004): count | pair: polygon distance, angle')
for k in list(range(0, len(fs)-1, max(1, (len(fs)-1)//12)))+[len(fs)-1]:
    s = ks.state(fs[k]); xy = s[:, :2]
    near = np.hypot(xy[:, 0]-2.5, xy[:, 1]-2) < .52
    d = np.full(len(s), np.inf); d[near] = sdist(xy[near])
    pr = [r for r in s if int(r[12]) in (i1, i2)]
    pd = sdist(np.array([r[:2] for r in pr])) if pr else []
    ang = [math.atan2(r[1]-2, 2.5-r[0]) for r in pr]
    print('%8.4f  %5d %10.2e | %5d | %s' % (ts[k], (d < 0).sum(), d.min(), (d < .004).sum(), '  '.join('%.2e %.4f' % (a, b) for a, b in zip(pd, ang))))
