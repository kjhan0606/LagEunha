#!/usr/bin/env python3
"""Wake of the subsonic cylinder run (2026-12-04, user: wants to see the eddy flow): vorticity and density near the
cylinder (centre (2.5, 2), R = 0.5, box 20 x 4, periodic in y) at the given times.

  subcyl_fig.py <out.png> <run_dir> <t1> [t2 ...]     the snapshot nearest to each time is used"""
import sys, glob
from pathlib import Path
import numpy as np
from scipy.interpolate import griddata
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler_score as ks

plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'stix'})
X0, X1, NX, NY = 1., 11., 1000, 400


def main():
    out, run = sys.argv[1], sys.argv[2]; times = [float(t) for t in sys.argv[3:]]
    files = sorted(glob.glob(run+'/to_t*/cylmat.*.dat')); st = np.array([ks.stamp(f) for f in files])
    xg = X0+(np.arange(NX)+.5)*(X1-X0)/NX; yg = (np.arange(NY)+.5)*4./NY; GX, GY = np.meshgrid(xg, yg)
    solid = np.hypot(GX-2.5, GY-2.) < .5
    fig, ax = plt.subplots(len(times), 2, figsize=(11, 2.35*len(times)), squeeze=False)
    fig.subplots_adjust(left=.04, right=.995, top=.96, bottom=.07, wspace=.07, hspace=.12)
    for k, t in enumerate(times):
        f = files[int(np.argmin(abs(st-t)))]; a = ks.state(f); tt = ks.stamp(f)
        a = a[(a[:, 0] > X0-.3) & (a[:, 0] < X1+.3)]
        p = a[:, :2]; rho = a[:, 6]/a[:, 8]
        pp = np.r_[p, p+[0, 4.], p-[0, 4.]]; rep = lambda q: np.r_[q, q, q]
        g = lambda q: griddata(pp, rep(q), (GX, GY), method='linear')
        vx, vy, r = g(a[:, 2]), g(a[:, 3]), g(rho)
        w = np.gradient(vy, xg, axis=1)-np.gradient(vx, yg, axis=0)
        for q in (w, r): q[solid] = np.nan
        print('t=%.3f cells %d rho %.4f..%.4f |v|max %.3f |w|99 %.2f' % (tt, len(a), rho.min(), rho.max(),
              np.hypot(a[:, 2], a[:, 3]).max(), np.nanpercentile(abs(w), 99)), flush=True)
        for j, (q, cm, lab, lim) in enumerate(((w, 'RdBu_r', r'vorticity $\omega_z$', (-6, 6)),
                                               (r, 'viridis', r'density $\rho$', (np.nanpercentile(r, .5), np.nanpercentile(r, 99.5))))):
            im = ax[k, j].imshow(q, origin='lower', extent=[X0, X1, 0, 4], cmap=cm, vmin=lim[0], vmax=lim[1], aspect='equal')
            ax[k, j].add_patch(plt.Circle((2.5, 2.), .5, fc='.3', ec='k', lw=.5))
            ax[k, j].text(.01, .95, '$t=%.1f$   %s' % (tt, lab), transform=ax[k, j].transAxes, va='top', bbox=dict(fc='w', ec='none', alpha=.85, pad=1.5))
            cb = fig.colorbar(im, ax=ax[k, j], pad=.01, fraction=.02); cb.ax.tick_params(labelsize=6)
            if k < len(times)-1: ax[k, j].set_xticklabels([])
            else: ax[k, j].set_xlabel('$x$')
            if j: ax[k, j].set_yticklabels([])
    fig.savefig(out, dpi=170); print('wrote', out)


if __name__ == '__main__':
    main()
