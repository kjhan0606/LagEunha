#!/usr/bin/env python3
"""2D Riemann problem: Lagrangian runs and Eulerian solutions of the SAME resolution against the fine Eulerian reference.

  rp2d_same_res.py <fine reference.npz> <out.png> euler:<label>=<coarse.npz> ... lag:<label>=<checkpoint> ...
                   [--box 3] [--n 400] [--paper]

Every solution is sampled as it is (piecewise constant: the Eulerian cell, the Laguerre owner) on the n x n points of
the unit square; the fine reference (index order [iy, ix]) is block-averaged to the same points. Prints the mean absolute
density difference from the reference relative to its mean, for the whole square and for the interaction zone
0.15 < x, y < 0.6, and draws the density maps (30 contours), the differences from the reference and the cut along the
diagonal x = y. A Lagrangian run made in a scaled box (ic2d.py riemann --unit) is scaled back (lengths and time)."""
import struct, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent)); import kepler_score as ks
from final_density_maps import rho_map
a = sys.argv[1:]; box = float(a[a.index('--box')+1]) if '--box' in a else 3.; n = int(a[a.index('--n')+1]) if '--n' in a else 400
fs = 13 if '--paper' in a else 9
if '--paper' in a: plt.rcParams.update({'font.size': 13, 'axes.labelsize': 14, 'xtick.labelsize': 12, 'ytick.labelsize': 12})
ref = np.load(a[0]); out = a[1]; R = ref['rho']; k = R.shape[0]//n; assert R.shape[0] == k*n
R = R.reshape(n, k, n, k).mean(axis=(1, 3)); c = box/2; g = (np.arange(n)+.5)/n
zone = (g[:, None] > .15) & (g[:, None] < .6) & (g[None, :] > .15) & (g[None, :] < .6)
maps = [('Eulerian %d$^2$ (reference)' % ref['rho'].shape[0], R, None, None)]
print('reference %d^2, t = %.4f, rho [%.4f, %.4f]' % (ref['rho'].shape[0], float(ref['time']), ref['rho'].min(), ref['rho'].max()))
print('%-34s %8s %12s %14s %18s' % ('solution', 'cells', 'L1 whole', 'L1 zone', 'density range'))
for spec in a[2:]:
    if spec.startswith('--') or '=' not in spec: continue
    kind, _, rest = spec.partition(':'); label, _, path = rest.partition('=')
    if kind == 'euler':
        e = np.load(path); m = e['rho'].shape[0]; ix = np.minimum((g*m).astype(int), m-1); M = e['rho'][np.ix_(ix, ix)]
        cells = m*m; lo, hi = e['rho'].min(), e['rho'].max(); assert abs(float(e['time'])-float(ref['time'])) < 1e-9
    else:
        z = ks.state(path); t = ks.stamp(path)
        with open(path, 'rb') as fh:
            fh.seek(-52, 2); s = struct.unpack('<d12xiiddd', fh.read(52))[3]/box
        z[:, :2] /= s; z[:, [6, 8, 9]] /= s*s; t /= s; assert abs(t-float(ref['time'])) < 2e-4, t
        M = rho_map(z, c-.5, c+.5, c-.5, c+.5, n, (box, box))
        ins = (abs(z[:, 0]-c) < .5) & (abs(z[:, 1]-c) < .5); d = z[ins, 6]/z[ins, 8]; cells = int(ins.sum()); lo, hi = d.min(), d.max()
    print('%-34s %8d %11.2f%% %13.2f%%     [%.4f, %.4f]' % (label, cells, 100*abs(M-R).mean()/R.mean(), 100*abs(M-R)[zone].mean()/R[zone].mean(), lo, hi))
    maps.append((label, M, 100*abs(M-R).mean()/R.mean(), 100*abs(M-R)[zone].mean()/R[zone].mean()))
if '--attached' in a:      # manuscript layout of 2026-12-03: the two map rows touch, titles inside the panels (text width 7.1 in)
    plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'mathtext.fontset': 'stix', 'pdf.fonttype': 42, 'axes.labelsize': 9, 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5})
    m = len(maps); W = 7.1; w = 1.19; x0 = .42; yb = .45; hd = 1.45; gap = .42; H = yb+hd+gap+2*w+.22; lev = np.linspace(R.min(), R.max(), 32)[1:-1]
    f = plt.figure(figsize=(W, H)); sl = slice(int(.15*n), int(.6*n)); 
    def tc(im):      # 2026-12-05 (user): no white box on a map; font colour from the image under the text
        z = np.asarray(im.get_array(), float); ny, nx = z.shape; rgb = im.cmap(im.norm(z[:int(.14*ny), int(.5*nx):]))[..., :3]      # lower right corner (user 2026-12-05)
        return 'w' if np.nanmean(rgb@np.array([.299, .587, .114])) < .55 else 'k'
    for q, (label, M, err, errz) in enumerate(maps):
        ax = f.add_axes([(x0+q*w)/W, (yb+hd+gap+w)/H, w/W, w/H])
        im = ax.imshow(M, origin='lower', extent=(0, 1, 0, 1), cmap='viridis', vmin=R.min(), vmax=R.max(), interpolation='nearest')
        ax.contour(g, g, M, levels=lev, colors='k', linewidths=.2); ax.set_xticks([.25, .5, .75]); ax.set_yticks([.25, .5, .75])
        ax.tick_params(direction='in', top=True, right=True, labelbottom=False, labeltop=True, labelleft=q == 0, length=2.5, pad=2)
        ax.text(.96, .04, label.replace(' (reference)', ''), transform=ax.transAxes, ha='right', va='bottom', fontsize=8, color=tc(im))
        if q == 0: ax.set_ylabel('$y$', labelpad=1)
        ax = f.add_axes([(x0+q*w)/W, (yb+hd+gap)/H, w/W, w/H])
        if q:
            im2 = ax.imshow((M-R)[sl, sl], origin='lower', extent=(.15, .6, .15, .6), cmap='RdBu_r', vmin=-.3, vmax=.3, interpolation='nearest')
            ax.text(.96, .04, 'difference', transform=ax.transAxes, ha='right', va='bottom', fontsize=8, color=tc(im2))
        else:
            im0 = ax.imshow(R[sl, sl], origin='lower', extent=(.15, .6, .15, .6), cmap='viridis', vmin=R.min(), vmax=R.max(), interpolation='nearest')
            ax.contour(g[sl], g[sl], R[sl, sl], levels=lev, colors='k', linewidths=.2)
            ax.text(.96, .04, 'reference', transform=ax.transAxes, ha='right', va='bottom', fontsize=8, color=tc(im0)); ax.set_ylabel('$y$', labelpad=1)
        ax.set_xticks([.2, .3, .4, .5]); ax.set_yticks([.2, .3, .4, .5]); ax.set_xlabel('$x$', labelpad=1)
        ax.tick_params(direction='in', top=True, right=True, labelleft=q == 0, length=2.5, pad=2)
    cb = f.colorbar(im, cax=f.add_axes([(x0+m*w+.06)/W, (yb+hd+gap+w+.05)/H, .08/W, (w-.1)/H])); cb.set_label(r'$\rho$', labelpad=1)
    cb = f.colorbar(im2, cax=f.add_axes([(x0+m*w+.06)/W, (yb+hd+gap+.05)/H, .08/W, (w-.1)/H]), ticks=[-.3, -.15, 0, .15, .3]); cb.set_label(r'$\rho-\rho_{\rm ref}$', labelpad=0)
    ax = f.add_axes([x0/W, yb/H, m*w/W, hd/H])
    for q, (label, M, err, errz) in enumerate(maps):
        ax.plot(g*np.sqrt(2), np.diagonal(M), '-' if q else 'k-', lw=1.5 if not q else .9, label=label, zorder=10 if not q else 5)
    ax.set_xlim(.15*np.sqrt(2), .62*np.sqrt(2)); ax.set_xlabel('distance along the diagonal $x=y$', labelpad=1); ax.set_ylabel(r'$\rho$', labelpad=1)
    ax.tick_params(direction='in', top=True, right=True); ax.legend(fontsize=8, ncol=1, frameon=False, loc='upper left', labelspacing=.2)
    f.savefig(out, dpi=300); print('saved', out); sys.exit(0)
m = len(maps); f = plt.figure(figsize=(3.3*m+1.2, 10.8), constrained_layout=True); lev = np.linspace(R.min(), R.max(), 32)[1:-1]
gs = f.add_gridspec(3, m, height_ratios=[1, 1, .85]); top, mid = [], []
paper = '--paper' in a; sl = slice(int(.15*n), int(.6*n))   # paper: the second row shows the interaction zone only
for q, (label, M, err, errz) in enumerate(maps):
    ax = f.add_subplot(gs[0, q]); top.append(ax)
    im = ax.imshow(M, origin='lower', extent=(0, 1, 0, 1), cmap='viridis', vmin=R.min(), vmax=R.max(), interpolation='nearest')
    ax.contour(g, g, M, levels=lev, colors='k', linewidths=.25); ax.set_title(label, fontsize=fs); ax.set_xticks([0, .5, 1]); ax.set_yticks([0, .5, 1])
    if q:
        ax = f.add_subplot(gs[1, q]); mid.append(ax)
        if paper:
            im2 = ax.imshow((M-R)[sl, sl], origin='lower', extent=(.15, .6, .15, .6), cmap='RdBu_r', vmin=-.3, vmax=.3, interpolation='nearest')
            ax.set_title('minus reference (%.2f %%)' % errz, fontsize=fs); ax.set_xticks([.2, .4, .6]); ax.set_yticks([.2, .4, .6])
        else:
            im2 = ax.imshow(M-R, origin='lower', extent=(0, 1, 0, 1), cmap='RdBu_r', vmin=-.3, vmax=.3, interpolation='nearest')
            ax.set_title('minus reference (%.2f %%)' % err, fontsize=fs); ax.set_xticks([0, .5, 1]); ax.set_yticks([0, .5, 1])
ax = f.add_subplot(gs[1, 0])
if paper:   # enlargement of the reference in the interaction zone
    ax.imshow(R[sl, sl], origin='lower', extent=(.15, .6, .15, .6), cmap='viridis', vmin=R.min(), vmax=R.max(), interpolation='nearest')
    ax.contour(g[sl], g[sl], R[sl, sl], levels=lev, colors='k', linewidths=.25); ax.set_title('reference, interaction zone', fontsize=fs)
    ax.set_xticks([.2, .4, .6]); ax.set_yticks([.2, .4, .6])
else:
    ax.axis('off')
    ax.text(0, .95, 'density difference from the\nreference, relative to its mean\n(whole unit square)\n\n'+'\n'.join('%.2f %%   %s' % (e, l.replace('$^2$', '^2')) for l, M, e, ez in maps[1:]),
            va='top', fontsize=8.5, transform=ax.transAxes)
f.colorbar(im, ax=top, shrink=.85, label='density'); f.colorbar(im2, ax=mid, shrink=.85, label='density minus reference')
ax = f.add_subplot(gs[2, :])
for q, (label, M, err, errz) in enumerate(maps):
    ax.plot(g*np.sqrt(2), np.diagonal(M), '-' if q else 'k-', lw=1.8 if not q else 1, label=label, zorder=10 if not q else 5)
ax.set_xlim(.15*np.sqrt(2), .62*np.sqrt(2)); ax.set_xlabel('distance along the diagonal x = y'); ax.set_ylabel('density'); ax.legend(fontsize=fs-1, ncol=2)
f.savefig(out, dpi=140, bbox_inches='tight'); print('saved', out)
