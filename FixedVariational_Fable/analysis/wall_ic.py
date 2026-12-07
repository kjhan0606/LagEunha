#!/usr/bin/env python3
"""2D toy with a hard wall (user 2026-12-07): RT-mode box 0.5 x 1 (x periodic, reflecting walls at y = 0 and 1), uniform gas
rho = P = 1, generators on a lattice (optionally jittered); the gas of the upper part moves towards the top wall at mach*c
(smooth ramp from y = 0.55 to 0.80). Counterpart of collide_ic.py --mirror (real mirror particles).
  wall_ic.py <out dir> [--n 32] [--mach 2] [--jitter 0.0] [--seed 1]"""
import argparse, json, struct, sys
from pathlib import Path
import numpy as np
from scipy.spatial import Voronoi
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kepler_ic import fnv64, REC, MAGIC
TP = Path('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/id235/rt_v235')
ap = argparse.ArgumentParser(); ap.add_argument('out', type=Path); ap.add_argument('--n', type=int, default=32)
ap.add_argument('--mach', type=float, default=2.); ap.add_argument('--jitter', type=float, default=0.); ap.add_argument('--seed', type=int, default=1); ap.add_argument('--gamma', type=float, default=1.4); ap.add_argument('--step', action='store_true', help='no ramp: the slab 0.3 < y < 0.5 moves at mach*c, the rest is at rest (the 1D case wallslab)'); ap.add_argument('--mirror', action='store_true', help='box 0.5 x 1: the lower half as --half, the upper half its real mirror image moving down (same RT environment as the wall runs)'); ap.add_argument('--half', action='store_true', help='box 0.5 x 0.5, wall at y = 0.5, ramp 0.05-0.30: the geometry of collide_ic.py --mirror')
a = ap.parse_args(); nx, ny = a.n, (a.n if a.half else 2*a.n); LY = .5 if a.half else 1.; h = .5/nx; N = nx*ny; g = a.gamma; c = np.sqrt(g)
gx, gy = np.meshgrid((np.arange(nx)+.5)*h, (np.arange(ny)+.5)*h); x = np.c_[gx.ravel(), gy.ravel()]
if a.jitter:
    x = x+np.random.default_rng(a.seed).uniform(-a.jitter*h, a.jitter*h, x.shape); x[:, 0] %= .5; x[:, 1] = np.clip(x[:, 1], .05*h, LY-.05*h)
im = [x+np.array([sx*.5, 0]) for sx in (0, -1, 1)]
im += [np.c_[p[:, 0], -p[:, 1]] for p in im[:3]]+[np.c_[p[:, 0], 2*LY-p[:, 1]] for p in im[:3]]
if a.mirror:
    assert not a.half; L = x[x[:, 1] < .5]; x = np.r_[L, np.c_[L[:, 0], 1-L[:, 1]]]; assert len(x) == N
    im = [x+np.array([sx*.5, 0]) for sx in (0, -1, 1)]; im += [np.c_[p[:, 0], -p[:, 1]] for p in im[:3]]+[np.c_[p[:, 0], 2*LY-p[:, 1]] for p in im[:3]]
vor = Voronoi(np.concatenate(im)); V = np.empty(N)
for i in range(N):
    p = vor.vertices[vor.regions[vor.point_region[i]]]; q = p-p.mean(0); k = np.argsort(np.arctan2(q[:, 1], q[:, 0])); p = p[k]
    w = p[:, 0]*np.roll(p[:, 1], -1)-p[:, 1]*np.roll(p[:, 0], -1); V[i] = .5*abs(w.sum())
assert abs(V.sum()-.5*LY) < 1e-10, V.sum()
s_ = np.clip((x[:, 1]-(.05 if a.half else .55))/.25, 0, 1); v = np.zeros((N, 2)); v[:, 1] = a.mach*c*s_*s_*(3-2*s_)
if a.mirror:
    yy = np.where(x[:, 1] < .5, x[:, 1], 1-x[:, 1]); sm = np.clip((yy-.05)/.25, 0, 1); v[:, 1] = np.where(x[:, 1] < .5, 1, -1)*a.mach*c*sm*sm*(3-2*sm)
if a.step:
    yy = np.where(x[:, 1] < .5, x[:, 1], 1-x[:, 1]); v[:, 1] = np.where(yy > .3, np.where(x[:, 1] < .5, 1, -1)*a.mach*c, 0.)
rho = np.ones(N); P = np.ones(N); m = V*rho; U = P*V/(g-1)
a.out.mkdir(parents=True, exist_ok=False)
raw = (TP/'rtout.000001.dat').read_bytes(); head = struct.unpack('<iIQIIQQQIIQ', raw[:64]); assert head[3] == REC
rec = np.zeros((N, REC), 'u1')
def put(off, val, dt='<f8'): np.ndarray((N,), dt, rec, off, (REC,))[:] = val
put(8, np.arange(N, dtype='u8'), '<u8'); put(600, MAGIC, '<u8')
for off, val in ((24, x[:, 0]), (32, x[:, 1]), (48, m), (56, v[:, 0]), (64, v[:, 1]), (552, P), (592, rho), (672, U), (688, V)): put(off, val)
for off, val in ((104, rho), (108, P), (112, P), (116, U), (124, np.sqrt(g*P/rho)), (132, V)): put(off, val, '<f4')
body = rec.tobytes()+struct.pack('<d12xiiddd', 0., nx, ny, .5, LY, 0.)
(a.out/'rtout.000001.dat').write_bytes(struct.pack('<iIQIIQQQIIQ', head[0], head[1], N, head[3], head[4], head[5], head[6], N*REC, head[8], head[9], fnv64(body, a.out))+body)
par = []
for line in (TP/'params.dat').read_text().splitlines():
    for key, val in (('define Nx ', nx), ('define Ny ', ny), ('define RT External Force', '0'), ('define RT maximum y (box)', '%g' % LY), ('define RT Vel Perturb Amp', '0'), ('define Gamma_hydro', '%.17g' % g)):
        if line.startswith(key): line = line.split('=')[0]+'= %s #%s' % (val, line.partition('#')[2])
    par.append(line)
(a.out/'params.dat').write_text('\n'.join(par)+'\n')
info = dict(kind='wall', nx=nx, ny=ny, mach=a.mach, jitter=a.jitter, kinetic=float(.5*(m*(v**2).sum(1)).sum()), thermal=float(U.sum()))
(a.out/'ic.json').write_text(json.dumps(info)+'\n'); print(json.dumps(info))
