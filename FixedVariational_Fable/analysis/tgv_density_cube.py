#!/usr/bin/env python3
"""Density of the 3D Taylor-Green vortex (64^3, Re = 1600) on three faces of a cut box, DV (runs/kg_tgv64) and DR
(runs/tgv64_riemann) at several times (2026-12-04, user: show the 3D density field). Nearest-generator sampling.

  tgv_density_cube.py <out.png> [t1 t2 ...]"""
import sys, glob
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common'); import lag3d_io
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import cm, colors

ROOT = Path(__file__).resolve().parent.parent
plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'stix'})
out = sys.argv[1]; times = [float(a) for a in sys.argv[2:]] or [1, 3, 5, 9, 16]
runs = (('DV', 'runs/kg_tgv64'), ('DR', 'runs/tgv64_riemann'))
N = 160; L = 2*np.pi; xc, yc, zc = .62*L, .10*L, .62*L
norm = colors.Normalize(.988, 1.012); cmap = cm.RdBu_r


def snap(run, t):
    for p in sorted(glob.glob(str(ROOT/run/'snap_*.l3d'))):
        d, m = lag3d_io.read_l3d(p)
        if abs(m['time']-t) < 1e-3: return np.c_[d['x'], d['y'], d['z']] % L, lag3d_io.density(d)
    return None


fig = plt.figure(figsize=(1.75*len(times)+.5, 3.9))
for r, (lab, run) in enumerate(runs):
    for c, t in enumerate(times):
        ax = fig.add_axes([.005+c*.91/len(times), .52-r*.47, .91/len(times), .45], projection='3d')
        ax.set_axis_off(); s = snap(run, t)
        if s is None:
            ax.text2D(.5, .5, 'not reached', transform=ax.transAxes, ha='center', color='.5'); continue
        x, rho = s; tree = cKDTree(x, boxsize=L)
        u = np.linspace(0, 1, N)
        # top z = zc over x in [0,xc], y in [yc,L]; front y = yc over x, z in [0,zc]; right x = xc over y, z
        X, Y = np.meshgrid(u*xc, yc+u*(L-yc)); Z = np.full_like(X, zc)
        for A, B, C in ((X, Y, Z), (*np.meshgrid(u*xc, u*zc)[:1], np.full((N, N), yc), np.meshgrid(u*xc, u*zc)[1]),
                        (np.full((N, N), xc), *np.meshgrid(yc+u*(L-yc), u*zc))):
            q = np.c_[A.ravel(), B.ravel(), C.ravel()] % L; v = rho[tree.query(q)[1]].reshape(A.shape)
            ax.plot_surface(A, B, C, facecolors=cmap(norm(v)), rstride=1, cstride=1, shade=False, antialiased=False, linewidth=0)
        ax.set_box_aspect((xc, L-yc, zc)); ax.view_init(24, -52)
        ax.set_xlim(0, xc); ax.set_ylim(yc, L); ax.set_zlim(0, zc)
        ax.text2D(.5, .97, '%s   $t=%g$   [%.3f, %.3f]' % (lab, t, rho.min(), rho.max()), transform=ax.transAxes, ha='center', va='top', fontsize=7.5)
        print(lab, t, rho.min(), rho.max(), flush=True)
cax = fig.add_axes([.925, .2, .012, .6]); cb = fig.colorbar(cm.ScalarMappable(norm, cmap), cax=cax, extend='both'); cb.set_label(r'$\rho$')
fig.savefig(out, dpi=170); print('wrote', out)
