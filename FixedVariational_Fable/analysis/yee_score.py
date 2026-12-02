#!/usr/bin/env python3
"""Errors of an isentropic-vortex run (analysis/ic2d.py yee) against the steady exact solution.

  yee_score.py <time> name=<run dir glob> [name=<run dir glob> ...] [--boost vx,vy] [--beta 5] [--gamma 1.6666666666666667]

For every run: the checkpoint with the time stamp closest to <time>; volume-weighted mean absolute errors of the cell
density m/V, of the velocity vector (relative to the peak speed beta/2pi) and of the pressure (gamma-1)U/V (relative to
1), evaluated at the generators; and the observed order between consecutive runs (resolution = sqrt of cell count)."""
import glob, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler_score as ks
from ic2d import yee_state
args = [a for a in sys.argv[1:] if not a.startswith('--')]; opt = dict(zip(sys.argv[1:], sys.argv[2:]))
t = float(args[0]); beta = float(opt.get('--beta', 5)); gamma = float(opt.get('--gamma', 5/3))
bx, by = map(float, opt.get('--boost', '0,0').split(','))
rows = []
for spec in args[1:]:
    name, _, pat = spec.partition('=')
    files = [f for d in glob.glob(pat) for f in glob.glob(d+'/khout.*.dat')]
    cp = min(files, key=lambda f: abs(ks.stamp(f)-t)); ts = ks.stamp(cp); assert abs(ts-t) < 1e-6, (cp, ts)
    a = ks.state(cp); x, y, vx, vy, m, U, V = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 6], a[:, 7], a[:, 8]
    cx, cy = (.5+bx*ts) % 1, (.5+by*ts) % 1
    dx, dy = (x-cx+.5) % 1-.5, (y-cy+.5) % 1-.5
    rho, ux, uy, P = yee_state(dx+.5, dy+.5, beta, gamma)
    w = V/V.sum()
    e = [np.sum(w*abs(m/V-rho)), np.sum(w*np.hypot(vx-bx-ux, vy-by-uy))/(beta/(2*np.pi)), np.sum(w*abs((gamma-1)*U/V-P))]
    rmin = (m/V).min(); rows.append((name, len(a), ts, *e, rmin, yee_state(.5, .5, beta, gamma)[0]))
print('%-14s %8s %7s %11s %11s %11s %9s %7s %7s %7s' % ('run', 'cells', 't', 'L1 rho', 'L1 v', 'L1 P', 'rho min', 'ord rho', 'ord v', 'ord P'))
for k, r in enumerate(rows):
    o = ['', '', '']
    if k:
        q = rows[k-1]; s = np.log(np.sqrt(r[1]/q[1]))
        o = ['%7.2f' % (np.log(q[3+j]/r[3+j])/s) for j in range(3)]
    print('%-14s %8d %7.4f %11.4e %11.4e %11.4e %9.5f %7s %7s %7s' % (*r[:7], *o))
print('exact central density %.5f' % rows[0][7])
