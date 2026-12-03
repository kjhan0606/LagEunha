#!/usr/bin/env python3
"""Dye entropy S(t) of 2D KH runs over the whole evolution, against the Lecoanet et al. (2016) reference
(their Figs. 2, 3, 9, 11): S(t) and S - S_ref, L2(c - c_ref) at t = 2, 4, 6, 8 against the published
curves of Athena and Dedalus read from the paper (reference/lecoanet2016/paper_curves.json, lecoanet_digitize.py).

  lecoanet_series.py --replot <out.json> <out.png>      (redraw from a saved table)
  lecoanet_series.py <out.png> <label>:<drho>:<dir>[,<dir>...] [<label>:<drho>:<dirs> ...]

Each run is a chain of segment directories (glob patterns allowed); every khout.*.dat with a .dye file is used,
duplicate times are kept once. drho is 0 (reference D2048, files 5_2048_1_t) or 1 (D4096, 5_4096_2_t).
L2 compares Laguerre-cell averages (l2_cell); the raster L2 is kept as a second number.
Reference S and the reference raster for the raster L2 are cached in reference/lecoanet2016/cache_*.npz."""
import sys, os, glob, json
from pathlib import Path
import numpy as np, h5py
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler_score as ks
from lecoanet_compare import ours, sdye
from final_density_maps import owner

ROOT = Path(__file__).resolve().parent.parent
REF = ROOT/'reference'/'lecoanet2016'
NRAS = 1024


def ref_data(drho, t):
    name = ('5_2048_1_%d' if drho == 0 else '5_4096_2_%d') % t
    cache = REF/('cache_%s_N%d.npz' % (name, NRAS))
    if cache.exists():
        z = np.load(cache); return float(z['S']), z['cr']
    with h5py.File(REF/(name+'.h5'), 'r') as h:
        c = h['tasks/c'][0]; rho = h['tasks/rho'][0]
    nx, nz = c.shape; S = float(np.sum(rho*sdye(c))*(1.0/nx)*(2.0/nz)); del rho
    bx, bz = nx//NRAS, nz//(2*NRAS)
    cr = c.reshape(NRAS, bx, 2*NRAS, bz).mean(axis=(1, 3)).T
    np.savez(cache, S=S, cr=cr); return S, cr


def l2_cell(z, c, drho, t):
    """L2(c - c_ref) with both fields as Laguerre-cell averages: every reference grid node (the Dedalus output grid,
    x in [0,1), z in [0,2), nodes at i*dx; every second node for D4096) is given to its Laguerre owner; c_ref of a
    cell is the rho-weighted mean of its nodes (our cell dye is a mass average), the cell volume its node count."""
    name = ('5_2048_1_%d' if drho == 0 else '5_4096_2_%d') % t; s = 1 if drho == 0 else 2
    with h5py.File(REF/(name+'.h5'), 'r') as h:
        x = h['scales/x'][::s]; y = h['scales/z'][::s]
        cr = h['tasks/c'][0][::s, ::s]; rr = h['tasks/rho'][0][::s, ::s]
    n = len(z); num = np.zeros(n); den = np.zeros(n); cnt = np.zeros(n)
    for i0 in range(0, len(x), 256):
        X, Y = np.meshgrid(x[i0:i0+256], y, indexing='ij')
        o = owner(z, np.c_[X.ravel(), Y.ravel()], (1., 2.))
        a = cr[i0:i0+256].ravel(); b = rr[i0:i0+256].ravel()
        num += np.bincount(o, b*a, n); den += np.bincount(o, b, n); cnt += np.bincount(o, None, n)
    ok = cnt > 0; dA = (x[1]-x[0])*(y[1]-y[0])
    return float(np.sqrt(np.sum(cnt[ok]*dA*(c[ok]-num[ok]/den[ok])**2))), int((~ok).sum())


def series(dirs):
    seen = {}
    for d in dirs:
        for f in sorted(glob.glob(os.path.join(d, 'khout.*.dat'))):
            if not os.path.exists(f+'.dye'):
                continue
            t = round(ks.stamp(f), 6)
            seen[t] = f
    return sorted(seen.items())


def main():
    out = sys.argv[1]; runs = []
    for a in sys.argv[2:]:
        lab, dr, ds = a.split(':', 2)
        dirs = [g for p in ds.split(',') for g in sorted(glob.glob(str(ROOT/p) if not p.startswith('/') else p),
                key=lambda s: float(s.rsplit('_t', 1)[1]) if '_t' in s and s.rsplit('_t', 1)[1].replace('.', '').isdigit() else -1)]
        runs.append((lab, int(dr), dirs))
    res = {}
    for lab, dr, dirs in runs:
        rows = []
        if len(dirs) == 1 and os.path.exists(os.path.join(dirs[0], 'lec.hst')):      # Athena++ run (athena_lec.py)
            import athena_lec as al
            th, Sh = al.history(dirs[0]); done = {}
            for T in (2, 4, 6, 8):
                if th[-1] >= T-1e-9 and glob.glob(os.path.join(dirs[0], 'lec.block0.out2.%05d.vtk' % (4*T))):
                    tt, L2, Sv = al.l2(dirs[0], dr, T); Sr = ref_data(dr, T)[0]; done[T] = (L2, Sv)
                    print('%-10s t=%.0f  S %.6f  S_ref %.6f  (%+.2f%%)  L2 cell-average %.3e' % (lab, tt, Sv, Sr, 100*(Sv-Sr)/Sr, L2), flush=True)
            rows = [(float(a), float(b), None, None) for a, b in zip(th, Sh) if all(abs(a-T) > 1e-3 for T in done)]
            rows += [(float(T), done[T][1], done[T][0], None) for T in done]; rows.sort()
            res[lab] = dict(drho=dr, rows=rows, dirs=dirs, code='athena'); continue
        for t, f in series(dirs):
            z, c = ours(f); S = float(np.sum(z[:, 6]*sdye(c))); L2 = None
            if abs(t-round(t)) < 1e-6 and int(round(t)) in (2, 4, 6, 8):
                Sr, cr = ref_data(dr, int(round(t)))
                X, Y = np.meshgrid((np.arange(NRAS)+.5)/NRAS, (np.arange(2*NRAS)+.5)/NRAS)
                cm = c[owner(z, np.c_[X.ravel(), Y.ravel()], (1., 2.))].reshape(2*NRAS, NRAS)
                L2r = float(np.sqrt(np.sum((cm-cr)**2))/NRAS)
                L2, empty = l2_cell(z, c, dr, int(round(t)))
                print('%-10s t=%.0f  S %.6f  S_ref %.6f  (%+.2f%%)  L2 cell-average %.3e  (raster %.3e, cells without nodes %d)'
                      % (lab, t, S, Sr, 100*(S-Sr)/Sr, L2, L2r, empty), flush=True)
                rows.append((t, S, L2, L2r)); continue
            rows.append((t, S, None, None))
        res[lab] = dict(drho=dr, rows=rows, dirs=dirs)
    json.dump(res, open(os.path.splitext(out)[0]+'.json', 'w'), indent=1)
    plot(res, out)


# colours of Lecoanet+2016 (their matplotlib line colours), keyed by the run names in their figures
PCOL = {'A1024': '#b22222', 'A2048': '#ff7f50', 'A4096': '#b8860b', 'A8192': '#228b22', 'A16384': '#0066ff',
        'D512': '#228b22', 'D512dt': 'k', 'D1024': '#228b22', 'D2048': '#191970', 'D3072': 'k', 'D4096': '#191970'}


def plot(res, out):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    paper = json.load(open(REF/'paper_curves.json'))
    drs = sorted({v['drho'] for v in res.values()})
    fig, ax = plt.subplots(3, len(drs), figsize=(5.2*len(drs), 9), squeeze=False,
                           gridspec_kw=dict(height_ratios=[2.2, 1, 2]))
    ours_ls = ['-', '--', ':', '-.']
    for j, dr in enumerate(drs):
        refname = 'D2048' if dr == 0 else 'D4096'
        refc = [o for o in paper if o['quantity'] == 'S' and o['drho'] == dr and o['run'] == refname][0]
        rp = np.array(refc['points']); rp = rp[np.argsort(rp[:, 0])]
        for o in paper:
            if o['drho'] != dr:
                continue
            p = np.array(o['points']); p = p[np.argsort(p[:, 0])]
            kw = dict(color=PCOL[o['run']], lw=0.9, alpha=0.75, label='%s (paper)' % o['run'])
            if o['quantity'] == 'S':
                ax[0, j].plot(p[:, 0], p[:, 1], **kw)
            elif o['quantity'] == 'dS':
                ax[1, j].plot(p[:, 0], p[:, 1], **kw)
            else:
                ax[2, j].semilogy(p[:, 0], p[:, 1], **kw)
        tr = [2, 4, 6, 8]; Sr = [ref_data(dr, t)[0] for t in tr]
        ax[0, j].plot(tr, Sr, 'k*', ms=10, label='%s snapshot (Zenodo)' % refname)
        k = 0
        for lab, v in res.items():
            if v['drho'] != dr:
                continue
            r = np.array([(q[0], q[1]) for q in v['rows']]); ls = ours_ls[k % 4]; k += 1
            ath = v.get('code') == 'athena'; col = 'c' if ath else ('#0072B2' if lab.startswith('DR') else 'm'); tag = ' (Athena++, run here)' if ath else ' (this work)'
            ax[0, j].plot(r[:, 0], r[:, 1], ls, color=col, lw=2.2, label=lab+tag)
            if dr == 1:                                   # their Fig. 11 lower panel: S - S_D4096 along the curve
                m = r[:, 0] <= rp[-1, 0]
                ax[1, j].plot(r[m, 0], r[m, 1]-np.interp(r[m, 0], rp[:, 0], rp[:, 1]), ls, color=col, lw=2.2)
            sn = [(q[0], q[1]-ref_data(dr, int(round(q[0])))[0]) for q in v['rows'] if q[2] is not None]
            if sn:
                sn = np.array(sn); ax[1, j].plot(sn[:, 0], sn[:, 1], 'o', color=col, ms=7, mfc='none', mew=1.5)
            l = [(q[0], q[2]) for q in v['rows'] if q[2] is not None]
            if l:
                l = np.array(l); ax[2, j].semilogy(l[:, 0], l[:, 1], 'o'+ls, color=col, lw=2.2, ms=7, label=lab+tag)
        ax[0, j].set_title(r'Re$=10^5$, $\Delta\rho/\rho_0=%d$' % dr)
        ax[0, j].set_ylabel(r'$S$'); ax[1, j].set_ylabel(r'$S-S_{\rm %s}$' % refname)
        ax[2, j].set_ylabel(r'$L_2$ of error (vs %s)' % refname); ax[2, j].set_xlabel(r'$t$')
        ax[1, j].axhline(0, color='k', lw=0.5)
        ax[1, j].set_title('open circles: against the %s snapshots (exact)%s' % (refname, '' if dr == 0 else
                           '; lines: against the published D4096 curve'), fontsize=7)
        for a in ax[:, j]:
            a.set_xlim(0, 10); a.grid(alpha=.25)
        ax[0, j].legend(fontsize=6.5, ncol=2); ax[2, j].legend(fontsize=6.5, ncol=2)
    fig.tight_layout(); fig.savefig(out, dpi=150)


def replot(js, out):
    res = json.load(open(js)); plot(res, out)

if __name__ == '__main__':
    if sys.argv[1] == '--replot':
        replot(sys.argv[2], sys.argv[3])
    else:
        main()
