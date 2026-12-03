#!/usr/bin/env python3
"""Density of the 3D Taylor-Green vortex (64^3, Re = 1600) in two planes, DV (runs/kg_tgv64) and DR (runs/tgv64_riemann):
flat panels, one colour range per time (the 99.5th percentile of |rho - 1| of the DV run), inverse-distance average over the
8 nearest generators (2026-12-04, user: the cut-box figure was poor).

  tgv_density_slices.py <out.png> [t1 t2 ...]"""
import sys, glob
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common'); import lag3d_io
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'stix'})
out = sys.argv[1]; times = [float(a) for a in sys.argv[2:]] or [1, 3, 5, 9, 16]
runs = (('DV', 'runs/kg_tgv64'), ('DR', 'runs/tgv64_riemann'))
planes = (('$x$', '$z$', lambda a, b: (a, np.full_like(a, L/8), b), r'$y=\pi/4$'), ('$x$', '$y$', lambda a, b: (a, b, np.full_like(a, L/8)), r'$z=\pi/4$'))
N = 400; L = 2*np.pi


def snap(run, t):
    for p in sorted(glob.glob(str(ROOT/run/'snap_*.l3d'))):
        d, m = lag3d_io.read_l3d(p)
        if abs(m['time']-t) < 1e-3: return np.c_[d['x'], d['y'], d['z']] % L, lag3d_io.density(d)
    return None


nr = len(runs)*len(planes); nc = len(times); pw = 1.42
fig = plt.figure(figsize=(.45+nc*pw+.1, .3+nr*pw+.5)); W, H = fig.get_size_inches()
u = (np.arange(N)+.5)/N*L; A, B = np.meshgrid(u, u)
for c, t in enumerate(times):
    vm = None
    for r, (lab, run) in enumerate(runs):
        s = snap(run, t)
        for k, (la, lb, f, pl) in enumerate(planes):
            row = k*len(runs)+r
            ax = fig.add_axes([(.45+c*pw)/W, (.5+(nr-1-row)*pw)/H, pw/W*.97, pw/H*.97])
            ax.set_xticks([]); ax.set_yticks([])
            if c == 0: ax.set_ylabel('%s   %s' % (lab, pl), fontsize=8)
            if row == 0: ax.set_title('$t=%g$' % t, fontsize=9, pad=3)
            if s is None:
                ax.text(.5, .5, 'not reached', transform=ax.transAxes, ha='center', va='center', color='.55', fontsize=7); continue
            x, rho = s
            if vm is None: vm = np.percentile(np.abs(rho-1), 99.5)
            d, i = cKDTree(x, boxsize=L).query(np.c_[[q.ravel() for q in f(A, B)]].T % L, k=8)
            w = 1/(d+1e-3*L/64)**2; v = ((rho[i]*w).sum(1)/w.sum(1)).reshape(A.shape)
            im = ax.imshow(v, origin='lower', extent=[0, L, 0, L], cmap='RdBu_r', vmin=1-vm, vmax=1+vm, interpolation='bilinear')
    cax = fig.add_axes([(.45+c*pw+.08*pw)/W, .3/H, .8*pw/W, .07/H])
    cb = fig.colorbar(im, cax=cax, orientation='horizontal', ticks=[1-vm, 1, 1+vm]); cb.ax.set_xticklabels(['%.3f' % (1-vm), r'$\rho=1$', '%.3f' % (1+vm)], fontsize=6.5)
    print(t, vm, flush=True)
fig.savefig(out, dpi=200); print('wrote', out)
