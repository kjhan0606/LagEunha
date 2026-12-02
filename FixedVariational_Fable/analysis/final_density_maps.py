#!/usr/bin/env python3
"""Density maps of the candidate runs of 2026-11-28 next to the Riemann runs (read-only; figs/final_20261128)."""
import sys, glob, os, json, struct
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
ROOT = Path('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1'); RUN = ROOT/'runs'; OUT = Path(os.environ.get('FIG_OUT', str(ROOT/'figs/final_20261128')))
EXT = os.environ.get('FIG_EXT', 'png'); PRE = os.environ.get('FIG_PREFIX', '')
def save(fig, name):
    f = OUT/(PRE+name+'.'+EXT); fig.savefig(f, dpi=200 if EXT == 'pdf' else 130, bbox_inches='tight'); plt.close(fig); print('wrote', f)
C = '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'
MV = C+'/Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1'
sys.path.insert(0, str(ROOT/'analysis')); import kepler_score as ks
plt.rcParams.update({'font.size': 11})

# FIG_SET=adopted: the runs of the ADOPTED CONFIGURATION (2026-11-30: metric split + local ticks) replace the candidate runs
# FIG_SET=final: the same configuration with build2d/v141 (2D patch energy fix) and without hand-set caps of the macro step
# FIG_SET=kg: the default since 2026-12-01 (geometric kinematic metric), runs/kg_*
ADOPTED = os.environ.get('FIG_SET', '') in ('adopted', 'final', 'kg')
FINAL = os.environ.get('FIG_SET', '') == 'final'
KG = os.environ.get('FIG_SET', '') == 'kg'
def A(d):
    """run directory (or pattern, or path below runs/) of the adopted configuration for a candidate name"""
    if not ADOPTED: return d
    p = 'kg' if KG else 'final' if FINAL else 'adopted'
    for old, new in (('khi2d_v110_paper_inviscid_u_t', ('kg_khi_t' if KG else 'rej_khi_t' if FINAL else p+'_khi_t')), ('bk_rt_u_t', 'kg_rt_t' if KG else 'rej_rt_t' if FINAL else p+'_rt_t'), ('bk_sedov_u', p+'_sedov2d_t0.1'),
                     ('noh2d_v110_u_rp09_t0.6', 'kg_noh_t0.6' if KG else p+'_noh2d_t0.6'), ('gresho2d_v110_final_u_long_t', p+'_gresho_t'),
                     ('kep2d_v110_final_v5_f_t', 'kg_kepler_t' if KG else 'final_kepler_t' if FINAL else 'kep2d_v120_final_v5_ms2_t'), ('sedov3d_cd48_close', 'kg_sedov3d' if KG else 'sedov3d_final' if FINAL else 'sedov3d_adopted'),
                     ('noh3d64_cd47_bound', 'kg_noh3d' if KG else 'noh3d64_adopted')):
        if d.startswith(old):
            d = new+d[len(old):]
            if new == p+'_gresho_t' and d[len(new):].startswith('0.'): d = new+d[len(new)+1:]      # targets were given as .6, 1.2, ...
            return d
    return d
def last(d, ext='khout'):
    return sorted(glob.glob(str(RUN/A(d)/(ext+'.*.dat'))), key=ks.stamp)[-1]

def owner(z, pts, L=None):
    """Laguerre owner of each point (weights in column 9); periodic images if L is given."""
    w = z[:, 9]-z[:, 9].max(); n = len(z)
    xy = z[:, :2] if L is None else np.vstack([z[:, :2]+(i*L[0], j*L[1]) for i in (-1, 0, 1) for j in (-1, 0, 1)])
    tree = cKDTree(xy); res = np.empty(len(pts), np.int64); todo = np.arange(len(pts)); k = 12
    while len(todo):
        d, idx = tree.query(pts[todo], k=k); ii = idx[:, :-1] % n; v = d[:, :-1]**2-w[ii]
        best = v.argmin(axis=1); row = np.arange(len(todo)); ok = d[:, -1]**2 > v[row, best]
        res[todo[ok]] = ii[row[ok], best[ok]]; todo = todo[~ok]; k *= 2
        if k > 400: res[todo] = ii[row[~ok], best[~ok]]; break
    return res

def rho_map(z, x0, x1, y0, y1, nx, L=None):
    ny = int(round(nx*(y1-y0)/(x1-x0)))
    X, Y = np.meshgrid(x0+(np.arange(nx)+.5)*(x1-x0)/nx, y0+(np.arange(ny)+.5)*(y1-y0)/ny)
    o = owner(z, np.c_[X.ravel(), Y.ravel()], L)
    return (z[o, 6]/z[o, 8]).reshape(ny, nx)

def panels(maps, titles, ext, vmin, vmax, name, suptitle, cmap='viridis', size=None, label='density'):
    n = len(maps); fig, ax = plt.subplots(1, n, figsize=size or (5.2*n, 5), squeeze=False)
    for a, m, t in zip(ax[0], maps, titles):
        im = a.imshow(m, origin='lower', extent=ext, vmin=vmin, vmax=vmax, cmap=cmap, interpolation='nearest')
        a.set_title(t); a.set_xlabel('x'); a.set_ylabel('y')
    fig.colorbar(im, ax=ax[0].tolist(), shrink=.85, label=label)
    if EXT != 'pdf': fig.suptitle(suptitle)
    save(fig, name)

def kh():
    sys.path.insert(0, C+'/Research/OriginalPVVariationalKH_20261119_v1/comparisons'); import kh_density as K
    vi, ri = K.index(); rt = np.array(sorted(ri))
    for t, d in ((1.725, 'khi2d_v110_paper_inviscid_u_t1.725'), (2.5, 'khi2d_v110_paper_inviscid_u_t2.5')):
        k = rt[np.argmin(abs(rt-t))]; a = K.raster(K.state(last(d)), 512)[0][:, :, 0]; b = K.raster(K.state(ri[k]), 512)[0][:, :, 0]
        l1 = np.sum(abs(a-b))/np.sum(b)
        panels([a, b], ['Dynamic variational', 'Dynamic Riemann'], (0, 1, 0, a.shape[0]/a.shape[1]), .9, 2.1,
               'kh_t%.3f' % t, 'Kelvin-Helmholtz (inviscid, 128x256), t = %.3f: density (L1 difference %.2f %%)' % (t, 100*l1), size=(9.5, 8))

def rt():
    R = C+'/Research/OriginalPVVariationalRT_20261118_v1'; sys.path.insert(0, R); import riemann_density_comparison as K
    ri = K.paper_riemann_outputs(); rtm = np.array(sorted(ri)); nx = 256
    xs = (np.arange(nx)+.5)*K.box_width/nx; ys = (np.arange(2*nx)+.5)/(2*nx); grid = np.stack(np.meshgrid(xs, ys), axis=-1).reshape(-1, 2)
    maps, tt = [], []
    for t in (2.0, 3.0, 4.0):
        mine = K.outputs(sorted(Path(p) for p in glob.glob(str(RUN/A('bk_rt_u_t%.1f' % t)/'rtout.*.dat'))))
        tm = min(mine, key=lambda x: abs(x-t)); k = rtm[np.argmin(abs(rtm-t))]
        a = K.density(K.state(mine[tm]), grid).reshape(2*nx, nx); b = K.density(K.state(ri[k]), grid).reshape(2*nx, nx)
        maps += [a, b]; tt += ['variational, t=%.0f' % t, 'Riemann, t=%.0f (%.2f %%)' % (t, 100*abs(a-b).sum()/b.sum())]
    fig, ax = plt.subplots(1, 6, figsize=(17, 6.6))
    for a, m, t in zip(ax, maps, tt):
        im = a.imshow(m, origin='lower', extent=(0, K.box_width, 0, 1), vmin=.9, vmax=2.1, cmap='viridis', interpolation='nearest'); a.set_title(t, fontsize=9); a.set_xticks([])
    fig.colorbar(im, ax=ax.tolist(), shrink=.8, label='density')
    if EXT != 'pdf': fig.suptitle('Rayleigh-Taylor: density (candidate / Riemann pairs)')
    save(fig, 'rt')

def sedov():
    ref = json.load(open(MV+'/common_sedov_glass_refinement_20261109_v1/n128_seed42/run128/result.json'))['checkpoint']
    a = ks.state(last('bk_sedov_u')); b = ks.state(ref); L = (1., 1.)
    lo = min(a[:, 0].min(), a[:, 1].min()); hi = max(a[:, 0].max(), a[:, 1].max()); L = (round(hi-lo+1e-9, 2),)*2 if hi-lo > 1.5 else (1., 1.)
    c = .5*L[0]; h = .46*L[0]
    panels([rho_map(a, c-h, c+h, c-h, c+h, 520, L), rho_map(b, c-h, c+h, c-h, c+h, 520, L)], ['Dynamic variational', 'Dynamic Riemann'],
           (c-h, c+h, c-h, c+h), 0, 4.2, 'sedov2d', '2D Sedov, t = 0.1: cell density (candidate L1 2.19 %, Riemann 3.27 % against the exact profile)', cmap='magma')

def noh():
    a = ks.state(last('noh2d_v110_u_rp09_t0.6')); b = np.fromfile(MV+'/noh_glass_approved_20261109_v1/regular/native_t06/state_ids.bin').reshape(-1, 13)
    h = .3
    def m(z):
        z = z.copy(); return rho_map(z, 1-h, 1+h, 1-h, 1+h, 520)
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    for q, z, t in ((ax[0], a, 'Dynamic variational'), (ax[1], b, 'Dynamic Riemann')):
        im = q.imshow(m(z), origin='lower', extent=(1-h, 1+h, 1-h, 1+h), vmin=1, vmax=22, cmap='viridis', interpolation='nearest'); q.set_title(t)
        q.add_patch(plt.Circle((1, 1), .2, fill=False, color='r', ls='--', lw=1))
    fig.colorbar(im, ax=ax[:2].tolist(), shrink=.85, label='density')
    for z, t, col in ((a, 'variational', 'tab:blue'), (b, 'Riemann', 'tab:orange')):
        r = np.hypot(z[:, 0]-1, z[:, 1]-1); u = r < .36; ax[2].plot(r[u], z[u, 6]/z[u, 8], '.', ms=2.5, alpha=.5, color=col, label=t)
    rr = np.linspace(1e-3, .36, 400); ax[2].plot(rr, np.where(rr < .2, 16, 1+.6/rr), 'k--', lw=1, label='cold limit'); ax[2].set_xlabel('r'); ax[2].set_ylabel('cell density'); ax[2].legend()
    if EXT != 'pdf': fig.suptitle('2D Noh, t = 0.6 (64^2): cell density')
    save(fig, 'noh2d')

def gresho():
    maps, tt = [], []
    for t in (1.8, 3.0):
        a = ks.state(last('gresho2d_v110_final_u_long_t%.1f' % t)); b = ks.state(last('gresho2d_riemann_long_t%.1f' % t))
        L = (1., 1.)
        maps += [rho_map(a, 0, 1, 0, 1, 400, L), rho_map(b, 0, 1, 0, 1, 400, L)]; tt += ['candidate t=%.1f' % t, 'Riemann t=%.1f' % t]
    fig, ax = plt.subplots(1, 4, figsize=(18, 4.6))
    for q, m, t in zip(ax, maps, tt):
        im = q.imshow(m, origin='lower', extent=(0, 1, 0, 1), vmin=.97, vmax=1.03, cmap='RdBu_r', interpolation='nearest'); q.set_title(t)
    fig.colorbar(im, ax=ax.tolist(), shrink=.85, label='density (exact: 1)')
    if EXT != 'pdf': fig.suptitle('Gresho vortex (128^2): density')
    save(fig, 'gresho')

def gresho_profile():
    def at(pattern, t):
        for d in sorted(glob.glob(str(RUN/A(pattern)))):
            for f in glob.glob(d+'/khout.*.dat'):
                if abs(ks.stamp(f)-t) < 2e-4: return f
        raise RuntimeError('no snapshot at %g for %s' % (t, pattern))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    rr = np.linspace(0, .5, 300); ex = np.where(rr < .2, 5*rr, np.where(rr < .4, 2-5*rr, 0))
    for q, pat, tt in ((ax[0], 'gresho2d_v110_final_u_long_t*', 'dynamic variational'), (ax[1], 'gresho2d_riemann_long_t*', 'dynamic Riemann')):
        z = ks.state(at(pat, 1.2)); x, y = z[:, 0]-.5, z[:, 1]-.5; r = np.hypot(x, y); vphi = (-y*z[:, 2]+x*z[:, 3])/np.maximum(r, 1e-12)
        q.plot(r, vphi, '.', ms=1.5, color='tab:blue', alpha=.5, rasterized=True); q.plot(rr, ex, 'k--', lw=1); q.set_xlim(0, .5); q.set_xlabel('$r$'); q.set_title(tt+', $t=1.2$')
        u = np.where(r < .2, 5*r, np.where(r < .4, 2-5*r, 0)); print(tt, 'L1 %.4f' % (np.sum(z[:, 6]*np.hypot(z[:, 2]+u*y/np.maximum(r, 1e-12), z[:, 3]-u*x/np.maximum(r, 1e-12)))/np.sum(z[:, 6]*u)))
    ax[0].set_ylabel(r'$v_\phi$'); save(fig, 'gresho_profile')

def kepler():
    import math
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    for q, d, t in ((ax[0], 'kep2d_v110_final_v5_f_t0.701', r'$t=0.701$'), (ax[1], 'kep2d_v110_final_v5_f_t'+repr(20*math.pi/2), r'$t=10\pi$'), (ax[2], 'kep2d_v110_final_v5_f_t'+repr(40*math.pi/2), r'$t=20\pi$')):
        z = ks.state(last(d)); m = rho_map(z, .7, 5.3, .7, 5.3, 600, (6., 6.))
        im = q.imshow(m, origin='lower', extent=(.7, 5.3, .7, 5.3), vmin=.9, vmax=1.1, cmap='RdBu_r', interpolation='nearest'); q.set_title(t)
        for R in (.5, 2.): q.add_patch(plt.Circle((3, 3), R, fill=False, color='k', ls=':', lw=.8))
    fig.colorbar(im, ax=ax.tolist(), shrink=.85, label='surface density')
    if EXT != 'pdf': fig.suptitle('Kepler disc, dynamic variational candidate (evolved region between the dotted circles)')
    save(fig, 'kepler')

def three_d():
    sys.path.insert(0, C+'/Exam/Tests3D/common'); import lag3d_io
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 5))
    for q, f, t, half, vmax, cm in ((ax[0], 'sedov3d_cd48_close/snap_000004.l3d', 'Sedov, $t=0.008$', .3, 4.5, 'magma'), (ax[1], 'noh3d64_cd47_bound/snap_000003.l3d', 'Noh, $t=0.75$', .6, 64, 'viridis')):
        d, m = lag3d_io.read_l3d(str(RUN/A(f))); rho = lag3d_io.density(d); b = m['box']; c = .5*(b[0]+b[1])
        x = np.c_[d['x'], d['y'], d['z']]; n = 420; g = c-half+(np.arange(n)+.5)*2*half/n; X, Y = np.meshgrid(g, g)
        _, idx = cKDTree(x).query(np.c_[X.ravel(), Y.ravel(), np.full(n*n, c+1e-6)])
        im = q.imshow(rho[idx].reshape(n, n), origin='lower', extent=(c-half, c+half, c-half, c+half), vmin=0, vmax=vmax, cmap=cm, interpolation='nearest'); q.set_title(t); fig.colorbar(im, ax=q, shrink=.85, label='density')
    if EXT != 'pdf': fig.suptitle('3D candidate runs: density of the cell that owns each point of the mid-plane')
    save(fig, 'three_d')

if __name__ == "__main__":
  for f in (sys.argv[1:] or ['kh', 'rt', 'sedov', 'noh', 'gresho', 'kepler', 'three_d']):
      try: globals()[f]()
      except Exception as e:
          import traceback; print('FAILED', f); traceback.print_exc()
