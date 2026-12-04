#!/usr/bin/env python3
"""Manuscript figures after the user's layout request of 2026-12-03: panels touch, titles inside the panels, merged
figures (KH: variational | Riemann | GIZMO; cylinder: variational / Riemann / SU2; Sedov: maps + radial profiles of
both operators; Kepler: t = 0 added, colour table of the Riemann disk figure). Read-only on all runs.

  ms_figs_2d.py <out_dir> [gresho kh khre rt cyl sedov noh kepler three_d]

Variational runs: the default-configuration runs (runs/kg_*; KH Re=1e5 128x256: runs/khre128_v174_t10.0)."""
import sys, os, glob, json, math
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from scipy.spatial import cKDTree

ROOT = Path('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1'); RUN = ROOT/'runs'
C = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'); RES = C/'Research'
MV = RES/'MaterialVolume_20261105/material_pressure_acceleration_20261107_v1'
DATA = C/'Manuscript/Overleaf_20261104/data'
sys.path.insert(0, str(ROOT/'analysis')); import kepler_score as ks
from final_density_maps import rho_map
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT/'figs/ms_20261203'
plt.rcParams.update({'font.size': 10, 'font.family': 'serif', 'mathtext.fontset': 'stix', 'pdf.fonttype': 42,
                     'axes.labelsize': 10, 'xtick.labelsize': 8, 'ytick.labelsize': 8})
COL, TEXT = 3.4, 7.1      # AASTeX column and text widths (in)
BOX = dict(facecolor='white', alpha=.9, edgecolor='none', pad=1.2)


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT/(name+'.pdf'), dpi=300); fig.savefig(OUT/(name+'.png'), dpi=160); plt.close(fig); print('wrote', OUT/(name+'.pdf'))


def label(ax, text, loc='ul', fs=9):
    x, ha = (.04, 'left') if loc[1] == 'l' else (.96, 'right')
    y, va = (.97, 'top') if loc[0] == 'u' else (.03, 'bottom')
    # 2026-12-05 (user): on an image panel no white box; only the font colour is chosen (white on dark, black on light)
    if ax.images:
        im = ax.images[-1]; a = np.ma.filled(np.ma.masked_invalid(np.asarray(im.get_array(), float)), np.nan); ny, nx = a.shape[:2]
        if im.origin == 'upper': a = a[::-1]
        sx = slice(0, int(.45*nx)) if loc[1] == 'l' else slice(int(.55*nx), nx); sy = slice(int(.82*ny), ny) if loc[0] == 'u' else slice(0, int(.18*ny))
        rgb = im.cmap(im.norm(a[sy, sx]))[..., :3]; lum = np.nanmean(rgb@np.array([.299, .587, .114]))
        ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=fs, color='w' if lum < .55 else 'k', zorder=20)
    else: ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=fs, bbox=BOX, zorder=20)


def ticks_in(ax):
    ax.tick_params(direction='in', top=True, right=True, pad=2, length=2.5)


def last(d, ext='khout'):
    return sorted(glob.glob(str(RUN/d/(ext+'.*.dat'))), key=ks.stamp)[-1]


def at(pattern, t, ext='khout'):
    for d in sorted(glob.glob(str(RUN/pattern))):
        for f in glob.glob(d+'/'+ext+'.*.dat'):
            if abs(ks.stamp(f)-t) < 2e-4: return f
    raise RuntimeError('no snapshot at %g for %s' % (t, pattern))


def row_axes(fig, n, x0, y0, w, h, dx=0.):
    return [fig.add_axes([(x0+i*(w+dx))/fig.get_figwidth(), y0/fig.get_figheight(), w/fig.get_figwidth(), h/fig.get_figheight()]) for i in range(n)]


# ---------------------------------------------------------------- Gresho (old Fig. 6; Fig. 5 removed)
def gresho():
    # 2026-12-05 (user): two panels one above the other, one column
    w, h = COL-.6, 1.75; H = 2*h+.5; fig = plt.figure(figsize=(COL, H)); ax = [fig.add_axes([.5/COL, (.42+(1-k)*h)/H, w/COL, h/H]) for k in range(2)]
    rr = np.linspace(0, .5, 300); ex = np.where(rr < .2, 5*rr, np.where(rr < .4, 2-5*rr, 0))
    for q, (pat, name) in zip(ax, (('kg_gresho_t*', 'DV'), ('gresho2d_riemann_long_t*', 'DR'))):
        z = ks.state(at(pat, 1.2)); x, y = z[:, 0]-.5, z[:, 1]-.5; r = np.hypot(x, y); vphi = (-y*z[:, 2]+x*z[:, 3])/np.maximum(r, 1e-12)
        q.plot(r, vphi, '.', ms=1.3, color='tab:blue', alpha=.5, rasterized=True); q.plot(rr, ex, 'k--', lw=.9)
        q.set(xlim=(0, .5), ylim=(-.05, 1.08)); q.set_ylabel(r'$v_\phi$'); q.set_xticks([0, .1, .2, .3, .4, .5]); ticks_in(q); label(q, name+', $t=1.2$', 'ur')
    ax[0].tick_params(labelbottom=False); ax[0].set_yticks([.2, .4, .6, .8, 1]); ax[1].set_xlabel('$r$')
    save(fig, 'fig_var_gresho_profile')


# ---------------------------------------------------------------- KH t=2.5 (old Figs. 7 and 8 merged)
def kh_raster(f, n=512):
    sys.path.insert(0, str(RES/'OriginalPVVariationalKH_20261119_v1/comparisons')); import kh_density as K
    return K.raster(K.state(f), n)[0][:, :, 0]


def kh():
    z = np.load(MV/'kh_gizmo_t25_paper_20261109_v1/figures/fields512.npz')
    maps = [(kh_raster(at('kg_khi_t2.5', 2.5)), 'DV'), (z['native'][:, :, 0], 'DR'), (z['gizmo'][:, :, 0], 'GIZMO')]
    w = .82; h = 2*w; fig = plt.figure(figsize=(COL, h+.62)); ax = row_axes(fig, 3, .42, .42, w, h)
    for j, (q, (m, name)) in enumerate(zip(ax, maps)):
        im = q.imshow(m, origin='lower', extent=(0, 1, 0, 2), cmap='viridis', vmin=.9, vmax=2.1, interpolation='nearest', aspect='equal')
        q.set(xlabel='$x$', xticks=[.25, .75], yticks=[0, .5, 1, 1.5, 2]); ticks_in(q); label(q, name, fs=8)
        if j: q.tick_params(labelleft=False)
    ax[0].set_ylabel('$y$', labelpad=1); label(ax[2], '$t=2.5$', 'lr', fs=8)
    cax = fig.add_axes([(.42+3*w+.07)/COL, .42/fig.get_figheight(), .08/COL, h/fig.get_figheight()])
    cb = fig.colorbar(im, cax=cax, ticks=[1, 1.5, 2]); cb.ax.set_title(r'$\rho$', fontsize=10, pad=3)
    save(fig, 'fig_kh_t25_three')


# ---------------------------------------------------------------- KH Re=1e5 t=10 (old Fig. 9: tracer panel -> variational density)
def khre():
    ref = np.load(DATA/'kh_re1e5_t10_20261115/fields_512.npz')['field'][:, :, 0]
    var = kh_raster(at(os.environ.get('KHRE_RUN', 'khre128_v174_t10.0'), 10.0))      # KHRE_RUN: layout previews with another run
    w = 1.3; h = 2*w; fig = plt.figure(figsize=(COL, h+1.08)); ax = row_axes(fig, 2, .45, .9, w, h)
    for j, (q, m, name) in enumerate(zip(ax, (ref, var), ('DR', 'DV'))):
        im = q.imshow(m, origin='lower', extent=(0, 1, 0, 2), cmap='viridis', vmin=1, vmax=2, interpolation='nearest', aspect='equal')
        q.set(xlabel='$x$', xticks=[.25, .75], yticks=[0, .5, 1, 1.5, 2]); ticks_in(q); label(q, name+'\n$t=10$', fs=9)
        if j: q.tick_params(labelleft=False)
    ax[0].set_ylabel('$y$', labelpad=1)
    cax = fig.add_axes([(.45+.35*w)/COL, .42/fig.get_figheight(), 1.3*w/COL, .06/fig.get_figheight()])
    cb = fig.colorbar(im, cax=cax, orientation='horizontal', ticks=[1, 1.25, 1.5, 1.75, 2], extend='both'); cb.set_label(r'$\rho$', labelpad=0)
    print('khre: variational density range', var.min(), var.max(), 'Riemann', ref.min(), ref.max())
    save(fig, 'fig_kh_re1e5_t10')


# ---------------------------------------------------------------- RT (Fig. 11): panels touch, titles inside
def rt():
    R = RES/'OriginalPVVariationalRT_20261118_v1'; sys.path.insert(0, str(R)); import riemann_density_comparison as K
    ri = K.paper_riemann_outputs(); rtm = np.array(sorted(ri)); nx = 256
    xs = (np.arange(nx)+.5)*K.box_width/nx; ys = (np.arange(2*nx)+.5)/(2*nx); grid = np.stack(np.meshgrid(xs, ys), axis=-1).reshape(-1, 2)
    maps = []
    for t in (2.0, 3.0, 4.0):
        mine = K.outputs(sorted(Path(p) for p in glob.glob(str(RUN/('kg_rt_t%.1f' % t)/'rtout.*.dat'))))
        tm = min(mine, key=lambda x: abs(x-t)); k = rtm[np.argmin(abs(rtm-t))]
        a = K.density(K.state(mine[tm]), grid).reshape(2*nx, nx); b = K.density(K.state(ri[k]), grid).reshape(2*nx, nx)
        maps += [(a, 'DV\n$t=%.0f$' % t), (b, 'DR\n$t=%.0f$\n%.2f%%' % (t, 100*abs(a-b).sum()/b.sum()))]
    w = 1.02; h = 2*w; fig = plt.figure(figsize=(TEXT, h+.45)); ax = row_axes(fig, 6, .5, .33, w, h)
    for j, (q, (m, name)) in enumerate(zip(ax, maps)):
        im = q.imshow(m, origin='lower', extent=(0, K.box_width, 0, 1), vmin=.9, vmax=2.1, cmap='viridis', interpolation='nearest', aspect='equal')
        q.set(xticks=[.1, .25, .4], yticks=[0, .25, .5, .75, 1]); q.set_xticklabels(['0.1', '', '0.4']); q.set_xlabel('$x$', labelpad=-6); ticks_in(q); label(q, name, fs=8)
        if j: q.tick_params(labelleft=False)
    ax[0].set_ylabel('$y$', labelpad=1)
    cax = fig.add_axes([(.5+6*w+.06)/TEXT, .33/fig.get_figheight(), .07/TEXT, h/fig.get_figheight()])
    cb = fig.colorbar(im, cax=cax, ticks=[1, 1.5, 2]); cb.ax.set_title(r'$\rho$', fontsize=10, pad=3)
    save(fig, 'fig_var_rt')


# ---------------------------------------------------------------- cylinder (old Figs. 12 lower panel + 13)
def cyl():
    import cyl_compare as CC
    from pathlib import Path as P_
    su = np.load(MV/'paper_cylinder_layout_20261109_v1/cylinder/fields.npz'); box = tuple(su['extent']); ny, nx = su['su2'].shape
    pts, use, shape = CC.grid(box, nx); assert shape == (ny, nx), shape
    out = []
    for name, cp in (('DV', CC.find(str(RUN/'kg_cyl_t3.50025'), 3.50025)), ('DR', CC.find(','.join(CC.RIEMANN), 3.50025))):
        zz = CC.W.material_field(P_(cp))(pts[use]); img = np.full(len(pts), np.nan); img[use] = zz['rho']; out.append((img.reshape(shape), name, CC.stamp(cp)))
    out.append((su['su2'].reshape(ny, nx), 'SU2', 3.50025))
    w = 3.0; h = w*(box[3]-box[2])/(box[1]-box[0]); fig = plt.figure(figsize=(COL, 3*h+1.05))
    ax = [fig.add_axes([.32/COL, (.9+(2-i)*h)/fig.get_figheight(), w/COL, h/fig.get_figheight()]) for i in range(3)]
    from matplotlib.patches import Polygon
    for i, (q, (m, name, t)) in enumerate(zip(ax, out)):
        im = q.imshow(m, origin='lower', extent=box, cmap='viridis', vmin=0, vmax=4.2, aspect='equal', interpolation='nearest', rasterized=True)
        q.add_patch(Polygon(su['solid'], fc='.75', ec='k', lw=.4))
        q.text(.98, .95, '%s, $t=%.3f$' % (name, t), transform=q.transAxes, ha='right', va='top', color='w', fontsize=8,
               path_effects=[pe.withStroke(linewidth=1.5, foreground='k')])
        q.set_yticks([1, 2, 3]); q.set_ylabel('$y$', labelpad=1); ticks_in(q)
        if i < 2: q.tick_params(labelbottom=False)
    ax[2].set_xlabel('$x$', labelpad=1); ax[2].set_xticks([2, 3, 4, 5, 6])
    cax = fig.add_axes([.9/COL, .42/fig.get_figheight(), 2.0/COL, .06/fig.get_figheight()])
    cb = fig.colorbar(im, cax=cax, orientation='horizontal'); cb.set_label(r'$\rho$', labelpad=1)
    save(fig, 'fig_var_cylinder_t350025')


# ---------------------------------------------------------------- 2D Sedov (old Fig. 14 removed; Fig. 15 two-column)
def sedov():
    sys.path.insert(0, str(C/'Exam/Tests3D/common')); from sedov_exact import sedov_profile
    ref = json.load(open(MV/'common_sedov_glass_refinement_20261109_v1/n128_seed42/run128/result.json'))['checkpoint']
    runs = [('DV', ks.state(last('kg_sedov2d_t0.1')), 'tab:blue'), ('DR', ks.state(ref), 'tab:orange')]
    gamma = 5/3; rr = np.linspace(0, .48, 2000); den_ref, _, p_ref, rs = sedov_profile(rr, .1, gamma=gamma, E=1, rho0=1, p0=1e-6, j=2)
    fig = plt.figure(figsize=(TEXT, 6.3)); w = 2.75
    ax = row_axes(fig, 2, .55, 3.25, w, w)
    for j, (q, (name, z, col)) in enumerate(zip(ax, runs)):
        x = z[:, :2]; lo, hi = x.min(), x.max(); L = (round(hi-lo+1e-9, 2),)*2 if hi-lo > 1.5 else (1., 1.); c = .5*L[0]; s = .5*L[0]-.5
        m = rho_map(z, c-.45, c+.45, c-.45, c+.45, 600, L)
        im = q.imshow(m, origin='lower', extent=(.05, .95, .05, .95), cmap='viridis', vmin=0, vmax=5, interpolation='nearest')
        q.add_patch(plt.Circle((.5, .5), rs, fill=False, color='white', ls='--', lw=.8))
        q.set(xticks=[.2, .5, .8], yticks=[.2, .5, .8], xlabel='$x$'); ticks_in(q); label(q, name+', $t=0.1$')
        if j: q.tick_params(labelleft=False)
        z = z.copy(); z[:, :2] -= s; runs[j] = (name, z, col)
    ax[0].set_ylabel('$y$', labelpad=1)
    cax = fig.add_axes([(.55+2*w+.08)/TEXT, 3.25/6.3, .1/TEXT, w/6.3]); cb = fig.colorbar(im, cax=cax, ticks=[0, 1, 2, 3, 4, 5]); cb.ax.set_title(r'$\rho$', fontsize=10, pad=3)
    for k, (key, refc, title, ylab, ymax) in enumerate((('rho', den_ref, 'Density', r'$\rho$', 5.2), ('P', p_ref, 'Pressure', '$P$', 3.6))):
        q = fig.add_axes([(.55+k*3.35)/TEXT, .5/6.3, 2.75/TEXT, 2.15/6.3])
        for name, z, col in runs[::-1]:
            r = np.hypot(z[:, 0]-.5, z[:, 1]-.5); v = z[:, 6]/z[:, 8] if key == 'rho' else (gamma-1)*z[:, 7]/z[:, 8]; u = r <= .48
            q.plot(r[u], v[u], '.', ms=1.5, alpha=.35, color=col, label=name, rasterized=True)
        q.plot(rr, refc, 'k--', lw=1.1, label='Point source'); q.axvline(rs, color='.4', ls=':', lw=.8)
        q.set(xlim=(0, .48), ylim=(0, ymax), xlabel='$r$', xticks=[0, .1, .2, .3, .4]); q.set_ylabel(ylab, labelpad=1); ticks_in(q)
        q.text(.04, .96, title, transform=q.transAxes, va='top')
        q.legend(loc='upper left', bbox_to_anchor=(.005, .87), fontsize=9, frameon=False, markerscale=4, labelspacing=.15, handlelength=1.3, handletextpad=.35)
    save(fig, 'fig_var_sedov2d')


# ---------------------------------------------------------------- 2D Noh (old Fig. 16 removed; Fig. 17 maps touch)
def noh():
    a = ks.state(last('kg_noh_t0.6')); b = np.fromfile(MV/'noh_glass_approved_20261109_v1/regular/native_t06/state_ids.bin').reshape(-1, 13)
    h = .3; w = 2.0; fig = plt.figure(figsize=(TEXT, w+.6)); ax = row_axes(fig, 2, .45, .42, w, w)
    for j, (q, z, name) in enumerate(zip(ax, (a, b), ('DV', 'DR'))):
        im = q.imshow(rho_map(z, 1-h, 1+h, 1-h, 1+h, 520), origin='lower', extent=(1-h, 1+h, 1-h, 1+h), vmin=1, vmax=22, cmap='viridis', interpolation='nearest')
        q.add_patch(plt.Circle((1, 1), .2, fill=False, color='r', ls='--', lw=.8)); q.set(xticks=[.8, 1, 1.2], yticks=[.8, 1, 1.2], xlabel='$x$'); ticks_in(q)
        label(q, name+', $t=0.6$', fs=8.5)
        if j: q.tick_params(labelleft=False)
    ax[0].set_ylabel('$y$', labelpad=1)
    cax = fig.add_axes([(.45+2*w+.06)/TEXT, .42/fig.get_figheight(), .08/TEXT, w/fig.get_figheight()]); cb = fig.colorbar(im, cax=cax, ticks=[1, 8, 16, 22]); cb.ax.set_title(r'$\rho$', fontsize=10, pad=3)
    q = fig.add_axes([(.45+2*w+.85)/TEXT, .42/fig.get_figheight(), 1.7/TEXT, w/fig.get_figheight()])
    for z, name, col in ((a, 'DV', 'tab:blue'), (b, 'DR', 'tab:orange')):
        r = np.hypot(z[:, 0]-1, z[:, 1]-1); u = r < .36; q.plot(r[u], z[u, 6]/z[u, 8], '.', ms=2, alpha=.5, color=col, label=name, rasterized=True)
    rr = np.linspace(1e-3, .36, 400); q.plot(rr, np.where(rr < .2, 16, 1+.6/rr), 'k--', lw=.9, label='cold limit')
    q.set(xlim=(0, .36), ylim=(0, 24), xlabel='$r$', xticks=[0, .1, .2, .3], yticks=[0, 8, 16, 24]); q.set_ylabel(r'$\rho$', labelpad=1); ticks_in(q)
    q.legend(loc='lower left', fontsize=8, frameon=False, markerscale=3, handlelength=1.2, labelspacing=.15)
    save(fig, 'fig_var_noh2d')


# ---------------------------------------------------------------- Kepler (old Fig. 19 removed; t=0 added to Fig. 20)
def kepler():
    tt = ((0., 'kg_kepler_t0.701', '$t=0$'), (.701, 'kg_kepler_t0.701', '$t=0.701$'), (10*math.pi, 'kg_kepler_t'+repr(10*math.pi), r'$t=10\pi$'),
          (20*math.pi, 'kg_kepler_t'+repr(20*math.pi), r'$t=20\pi$'))
    w = 1.52; hw = 2.25; fig = plt.figure(figsize=(TEXT, w+.55)); ax = row_axes(fig, 4, .42, .4, w, w)
    for j, (q, (t, d, name)) in enumerate(zip(ax, tt)):
        z = ks.state(at(d, t)); m = rho_map(z, 3-hw, 3+hw, 3-hw, 3+hw, 560, (6., 6.))
        im = q.imshow(m, origin='lower', extent=(-hw, hw, -hw, hw), vmin=.5, vmax=2, cmap='jet', interpolation='nearest')
        for R in (.5, 2.): q.add_patch(plt.Circle((0, 0), R, fill=False, color='k', ls=':', lw=.6))
        q.set(xticks=[-1, 0, 1], yticks=[-2, -1, 0, 1, 2]); q.set_xlabel(r'$x-x_0$', labelpad=1); ticks_in(q); label(q, name, fs=9)
        if j: q.tick_params(labelleft=False)
    ax[0].set_ylabel(r'$y-y_0$', labelpad=0)
    cax = fig.add_axes([(.42+4*w+.06)/TEXT, .55/fig.get_figheight(), .08/TEXT, (w-.3)/fig.get_figheight()])
    cb = fig.colorbar(im, cax=cax, ticks=[.5, 1, 1.5, 2], extend='both'); cb.ax.set_title(r'$\Sigma$', fontsize=10, pad=4)
    save(fig, 'fig_var_kepler')


# ---------------------------------------------------------------- 3D (Fig. 21): titles inside
def three_d():
    sys.path.insert(0, str(C/'Exam/Tests3D/common')); import lag3d_io
    # 2026-12-05 (user): the two panels one above the other
    w = 2.32; H = 2*w+.52; fig = plt.figure(figsize=(COL, H))
    ax = [fig.add_axes([.56/COL, (.36+(1-k)*(w+.08))/H, w/COL, w/H]) for k in range(2)]
    for q, (f, name, half, vmax, cm, tk) in zip(ax, (('kg_sedov3d/snap_000004.l3d', 'Sedov, $t=0.008$', .3, 4.5, 'magma', [0, 1, 2, 3, 4]),
                                                    ('kg_noh3d/snap_000003.l3d', 'Noh, $t=0.75$', .6, 64, 'viridis', [0, 20, 40, 60]))):
        d, m = lag3d_io.read_l3d(str(RUN/f)); rho = lag3d_io.density(d); b = m['box']; c = .5*(b[0]+b[1])
        x = np.c_[d['x'], d['y'], d['z']]; n = 420; g = c-half+(np.arange(n)+.5)*2*half/n; X, Y = np.meshgrid(g, g)
        _, idx = cKDTree(x).query(np.c_[X.ravel(), Y.ravel(), np.full(n*n, c+1e-6)])
        im = q.imshow(rho[idx].reshape(n, n), origin='lower', extent=(-half, half, -half, half), vmin=0, vmax=vmax, cmap=cm, interpolation='nearest')
        ticks_in(q); q.set_ylabel('$y-y_c$', labelpad=0); label(q, name, fs=9)
        b0 = q.get_position(); cb = fig.colorbar(im, cax=fig.add_axes([b0.x1+.05/COL, b0.y0, .09/COL, b0.height]), ticks=tk); cb.ax.tick_params(labelsize=8, pad=1, length=2)
        cb.ax.set_title(r'$\rho$', fontsize=9, pad=3); q.tick_params(labelsize=8); q.locator_params(nbins=5)
    ax[0].tick_params(labelbottom=False); ax[1].set_xlabel('$x-x_c$', labelpad=1)
    save(fig, 'fig_var_three_d')


if __name__ == '__main__':
    for f in (sys.argv[2:] or ['gresho', 'kh', 'khre', 'rt', 'cyl', 'sedov', 'noh', 'kepler', 'three_d']):
        try: globals()[f]()
        except Exception:
            import traceback; print('FAILED', f); traceback.print_exc()
