#!/usr/bin/env python3
"""Uniform gas at rest on a regular lattice with one close generator pair (periodic unit box), for both 2D runners.

  pair_ic.py <out dir> [--n 32] [--sep 0.05] [--angle 30] [--vrel vn,vt] [--noise 0.0] [--seed 1] [--gamma 1.4]
             [--pulse eps,sigma,offset]

Generator A = lattice site (n/2-1, n/2) is moved to the distance sep*h from generator B = site (n/2, n/2), in the
direction angle (degrees) from the x axis. rho = 1 and P = 1 everywhere: m = V, U = V/(gamma-1) with the Voronoi
volumes V of the periodic generator set (weights zero). --vrel gives the pair the relative velocity (normal, tangential)
of B with respect to A in units of the sound speed, split equally (zero momentum). --noise adds Gaussian velocity
noise of that rms (units of the sound speed) to every cell, with the mass-weighted mean removed.
--pulse adds a right-going plane sound pulse, delta = eps exp(-(x-xB+offset)^2/(2 sigma^2)) (periodic images
included): rho = 1+delta, P = rho^gamma at the cell centroids, u_x = c delta at the generators."""
import argparse, json, struct, sys
from pathlib import Path
import numpy as np
from scipy.spatial import Voronoi
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kepler_ic import fnv64, REC, MAGIC
from ic2d import T

ap = argparse.ArgumentParser(); ap.add_argument('out', type=Path); ap.add_argument('--n', type=int, default=32)
ap.add_argument('--sep', type=float, default=.05); ap.add_argument('--angle', type=float, default=30.); ap.add_argument('--vrel', default='0,0')
ap.add_argument('--noise', type=float, default=0.); ap.add_argument('--seed', type=int, default=1); ap.add_argument('--gamma', type=float, default=1.4); ap.add_argument('--pulse')
a = ap.parse_args(); n = a.n; h = 1/n; N = n*n; g = a.gamma; c = np.sqrt(g)
gx, gy = np.meshgrid((np.arange(n)+.5)*h, (np.arange(n)+.5)*h); x = np.c_[gx.ravel(), gy.ravel()]
A, B = (n//2)*n+n//2-1, (n//2)*n+n//2; th = np.radians(a.angle); e = np.array([np.cos(th), np.sin(th)]); t = np.array([-e[1], e[0]])
x[A] = x[B]-a.sep*h*e
sh = np.array([(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)], float); o = np.argsort(abs(sh).sum(1) > 0, kind='stable'); sh = sh[o]
vor = Voronoi((x[None]+sh[:, None]).reshape(-1, 2)); V = np.empty(N); cen = np.empty((N, 2))
for i in range(N):
    p = vor.vertices[vor.regions[vor.point_region[i]]]; q = p-p.mean(0); k = np.argsort(np.arctan2(q[:, 1], q[:, 0])); p = p[k]
    w = p[:, 0]*np.roll(p[:, 1], -1)-p[:, 1]*np.roll(p[:, 0], -1); V[i] = .5*abs(w.sum()); cen[i] = ((p+np.roll(p, -1, 0))*w[:, None]).sum(0)/(3*w.sum())
assert abs(V.sum()-1) < 1e-12, V.sum()
v = np.zeros((N, 2)); vn, vt = map(float, a.vrel.split(',')); dv = c*(vn*e+vt*t); mA, mB = V[A], V[B]
v[B] += dv*mA/(mA+mB); v[A] -= dv*mB/(mA+mB)
if a.noise:
    z = np.random.default_rng(a.seed).normal(0, a.noise*c, (N, 2)); v += z-(V[:, None]*z).sum(0)/V.sum()
rho = np.ones(N); P = np.ones(N)
if a.pulse:
    eps, sig, off = map(float, a.pulse.split(',')); f = lambda X: eps*sum(np.exp(-(X-x[B, 0]+off+k)**2/(2*sig*sig)) for k in (-1, 0, 1))
    rho = 1+f(cen[:, 0]); P = rho**g; v[:, 0] += c*f(x[:, 0])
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
info = dict(kind='pair', n=n, sep=a.sep, angle=a.angle, vrel=[vn, vt], noise=a.noise, pulse=a.pulse, seed=a.seed, gamma=g, A=int(A), B=int(B), VA=float(V[A]/h**2), VB=float(V[B]/h**2),
            kinetic=float(.5*(m*(v**2).sum(1)).sum()), thermal=float(U.sum()))
(a.out/'ic.json').write_text(json.dumps(info, indent=1)+'\n'); print(json.dumps(info))
