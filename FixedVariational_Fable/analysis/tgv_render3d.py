#!/usr/bin/env python3
"""3D rendering of the Taylor-Green vortex (64^3, Re = 1600): iso-surfaces of the vorticity magnitude, coloured by the
density, DV (runs/kg_tgv64) and DR (runs/tgv64_riemann) (2026-12-04, user: a 3D rendering instead of slices).
Velocity and density are put on an n^3 grid by the inverse-distance average of the 8 nearest generators; the vorticity
is the centred periodic difference; the iso-level is LEVEL x the rms vorticity of the DV run at that time.

  tgv_render3d.py <out.png> [n=96] [LEVEL=1.6] [t1 t2 ...]     (scikit-image from session_tools/pylib)"""
import sys, glob
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT/'session_tools'/'pylib'))
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common'); import lag3d_io
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter
from skimage.measure import marching_cubes
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from matplotlib import cm, colors

plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'stix'})
a = sys.argv[1:]; out = a[0]; n = int(a[1]) if len(a) > 1 else 96; LEVEL = float(a[2]) if len(a) > 2 else 1.6
times = [float(x) for x in a[3:]] or [1, 3, 5, 9, 16]; SIG = 1.5
runs = (('DV', 'runs/kg_tgv64'), ('DR', 'runs/tgv64_riemann')); L = 2*np.pi; h = L/n


def fields(run, t):
    for p in sorted(glob.glob(str(ROOT/run/'snap_*.l3d'))):
        d, m = lag3d_io.read_l3d(p)
        if abs(m['time']-t) > 1e-3: continue
        x = np.c_[d['x'], d['y'], d['z']] % L; g = (np.arange(n)+.5)*h
        q = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3)
        dist, i = cKDTree(x, boxsize=L).query(q, k=8, workers=3); w = 1/(dist+1e-3*L/64)**2; w /= w.sum(1)[:, None]
        f = lambda v: gaussian_filter((v[i]*w).sum(1).reshape(n, n, n), SIG, mode='wrap')   # SIG grid cells: removes the mosaic of the generators
        v = [f(d[k]) for k in ('vx', 'vy', 'vz')]; rho = f(lag3d_io.density(d))
        D = lambda u, ax: (np.roll(u, -1, ax)-np.roll(u, 1, ax))/(2*h)
        om = np.sqrt((D(v[2], 1)-D(v[1], 2))**2+(D(v[0], 2)-D(v[2], 0))**2+(D(v[1], 0)-D(v[0], 1))**2)
        return om, rho
    return None


light = np.array([-.35, -.55, .76]); light /= np.linalg.norm(light)
nc = len(times); pw = 2.3
fig = plt.figure(figsize=(nc*pw+.1, 2*pw+.55), facecolor='k'); W, H = fig.get_size_inches()
for c, t in enumerate(times):
    lev = vm = None
    for r, (lab, run) in enumerate(runs):
        ax = fig.add_axes([c*pw/W, (.5+(1-r)*pw)/H, pw/W, pw/H], projection='3d', facecolor='k'); ax.set_axis_off()
        s = fields(run, t)
        if s is None:
            ax.text2D(.5, .5, '%s: not reached' % lab, transform=ax.transAxes, ha='center', color='.5', fontsize=7); continue
        om, rho = s
        if lev is None: lev = LEVEL*np.sqrt((om**2).mean()); vm = np.percentile(np.abs(rho-1), 99.5)
        pad = lambda u: np.pad(u, ((0, 1),)*3, mode='wrap')
        V, F, _, _ = marching_cubes(pad(om), lev, spacing=(h, h, h))
        tri = V[F]; cen = tri.mean(1); idx = np.minimum((cen/h).astype(int), n-1) % n
        col = cm.RdBu_r(colors.Normalize(1-vm, 1+vm)(rho[idx[:, 0], idx[:, 1], idx[:, 2]]))
        nrm = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0]); nrm /= np.linalg.norm(nrm, axis=1)[:, None]+1e-30
        sh = .3+.7*np.abs(nrm@light)**.8; col[:, :3] *= sh[:, None]
        ax.add_collection3d(Poly3DCollection(tri, facecolors=col, edgecolors='none', linewidths=0, antialiased=False))
        for e in ((0, 0, 0, L, 0, 0), (0, 0, 0, 0, L, 0), (0, 0, 0, 0, 0, L), (L, L, L, 0, L, L), (L, L, L, L, 0, L), (L, L, L, L, L, 0),
                  (L, 0, 0, L, L, 0), (L, 0, 0, L, 0, L), (0, L, 0, L, L, 0), (0, L, 0, 0, L, L), (0, 0, L, L, 0, L), (0, 0, L, 0, L, L)):
            ax.plot([e[0], e[3]], [e[1], e[4]], [e[2], e[5]], color='.45', lw=.4)
        ax.set_xlim(0, L); ax.set_ylim(0, L); ax.set_zlim(0, L); ax.set_box_aspect((1, 1, 1)); ax.view_init(22, -58)
        ax.text2D(.5, .96, '%s   $t=%g$' % (lab, t), transform=ax.transAxes, ha='center', va='top', color='w', fontsize=9)
        print(lab, t, 'level %.3f' % lev, 'triangles', len(F), flush=True)
    if vm is not None:
        cax = fig.add_axes([(c*pw+.2*pw)/W, .3/H, .6*pw/W, .06/H])
        cb = fig.colorbar(cm.ScalarMappable(colors.Normalize(1-vm, 1+vm), 'RdBu_r'), cax=cax, orientation='horizontal', ticks=[1-vm, 1, 1+vm])
        cb.ax.set_xticklabels(['%.3f' % (1-vm), r'$\rho=1$', '%.3f' % (1+vm)], fontsize=6.5, color='w'); cb.ax.tick_params(color='w')
        fig.text((c*pw+.5*pw)/W, .44/H, r'iso-surface $|\omega|=%.2f$' % lev, ha='center', va='bottom', color='w', fontsize=7)
fig.savefig(out, dpi=170, facecolor='k'); print('wrote', out)
