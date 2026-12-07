#!/usr/bin/env python3
"""2D toy (user 2026-12-07): generators on a lattice (optionally jittered), uniform gas rho = P = 1 in the periodic unit box;
the left half moves to the right at mach*c, the right half is at rest: do generators stick together at the shock front?
  collide_ic.py <out dir> [--n 64] [--mach 2] [--jitter 0.0] [--seed 1]"""
import argparse, json, struct, sys
from pathlib import Path
import numpy as np
from scipy.spatial import Voronoi
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kepler_ic import fnv64, REC, MAGIC
from ic2d import T

ap = argparse.ArgumentParser(); ap.add_argument('out', type=Path); ap.add_argument('--n', type=int, default=64)
ap.add_argument('--mach', type=float, default=2.); ap.add_argument('--jitter', type=float, default=0.); ap.add_argument('--seed', type=int, default=1); ap.add_argument('--gamma', type=float, default=1.4); ap.add_argument('--mirror', action='store_true', help='explicit mirror particles: positions mirrored about x = 0.5, right half moves left at the same speed (a wall at x = 0.5 made of real mirror generators)')
a = ap.parse_args(); n = a.n; h = 1/n; N = n*n; g = a.gamma; c = np.sqrt(g)
gx, gy = np.meshgrid((np.arange(n)+.5)*h, (np.arange(n)+.5)*h); x = np.c_[gx.ravel(), gy.ravel()]
if a.jitter: x = (x+np.random.default_rng(a.seed).uniform(-a.jitter*h, a.jitter*h, x.shape)) % 1
if a.mirror:      # the right half is the mirror image of the left half
    L = x[x[:, 0] < .5]; x = np.r_[L, np.c_[1-L[:, 0], L[:, 1]]]; assert len(x) == N
sh = np.array([(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)], float); o = np.argsort(abs(sh).sum(1) > 0, kind='stable'); sh = sh[o]
vor = Voronoi((x[None]+sh[:, None]).reshape(-1, 2)); V = np.empty(N); cen = np.empty((N, 2))
for i in range(N):
    p = vor.vertices[vor.regions[vor.point_region[i]]]; q = p-p.mean(0); k = np.argsort(np.arctan2(q[:, 1], q[:, 0])); p = p[k]
    w = p[:, 0]*np.roll(p[:, 1], -1)-p[:, 1]*np.roll(p[:, 0], -1); V[i] = .5*abs(w.sum()); cen[i] = ((p+np.roll(p, -1, 0))*w[:, None]).sum(0)/(3*w.sum())
assert abs(V.sum()-1) < 1e-10, V.sum()
# left half moves to the right at mach*c (smooth ramp from 0.05 to 0.30 behind it, so the periodic seam stays gentle); right half at rest
s_ = np.clip((x[:, 0]-.05)/.25, 0, 1); ramp = s_*s_*(3-2*s_)
v = np.zeros((N, 2)); v[:, 0] = np.where(x[:, 0] < .5, a.mach*c*ramp, 0.)
if a.mirror:
    sm = np.clip((1-x[:, 0]-.05)/.25, 0, 1); v[:, 0] = np.where(x[:, 0] < .5, v[:, 0], -a.mach*c*sm*sm*(3-2*sm))
vn = vt = 0.; A = B = 0
rho = np.ones(N); P = np.ones(N)
m = V*rho; U = P*V/(g-1)
a.out.mkdir(parents=True, exist_ok=False)
raw = (T/'khout.000001.dat').read_bytes(); head = struct.unpack('<iIQIIQQQIIQ', raw[:64]); assert head[3] == REC
rec = np.zeros((N, REC), 'u1')


def put(off, val, dt='<f8'):
    np.ndarray((N,), dt, rec, off, (REC,))[:] = val


put(8, np.arange(N, dtype='u8'), '<u8'); put(600, MAGIC, '<u8')
for off, val in ((24, x[:, 0]), (32, x[:, 1]), (48, m), (56, v[:, 0]), (64, v[:, 1]), (552, P), (592, rho), (672, U), (688, V)): put(off, val)
for off, val in ((104, rho), (108, P), (112, P), (116, U), (124, np.sqrt(g*P/rho)), (132, V)): put(off, val, '<f4')
body = rec.tobytes()+struct.pack('<d12xiiddd', 0., n, n, 1., 1., 0.)
(a.out/'khout.000001.dat').write_bytes(struct.pack('<iIQIIQQQIIQ', head[0], head[1], N, head[3], head[4], head[5], head[6], N*REC, head[8], head[9], fnv64(body, a.out))+body)
par = []
for line in (T/'params.dat').read_text().splitlines():
    for key, val in (('define Nx ', n), ('define Ny ', n), ('define KH Xmax', '1'), ('define KH Ymax', '1'), ('define Gamma_hydro', '%.17g' % g)):
        if line.startswith(key): line = line.split('=')[0]+'= %s #%s' % (val, line.partition('#')[2])
    par.append(line)
(a.out/'params.dat').write_text('\n'.join(par)+'\n')
info = dict(kind='collide', n=n, mach=a.mach, jitter=a.jitter, seed=a.seed, gamma=g,
            kinetic=float(.5*(m*(v**2).sum(1)).sum()), thermal=float(U.sum()))
(a.out/'ic.json').write_text(json.dumps(info, indent=1)+'\n'); print(json.dumps(info))
