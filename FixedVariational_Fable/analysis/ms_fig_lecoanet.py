#!/usr/bin/env python3
"""Manuscript figures of the Lecoanet et al. (2016) KH comparison, one column each (2026-12-03, user request):

  ms_fig_lecoanet.py <out_dir> [density] [series]
fig_lecoanet_density  density at t = 2, 4, 6, 8 (rows) of Dedalus 4096, Athena++ 512/256, DV 256, DR 256, DV 128, DR 128
                      (columns), drho/rho0 = 1; rasters cached in figs/lecoanet/density_cache.npz
fig_lecoanet_series   dye entropy S(t), S - S_ref and L2 of the dye error for drho/rho0 = 0 and 1, from
                      figs/lecoanet/series_all.json (lecoanet_series.py) and the curves read from the paper."""
import sys, os, glob, json
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0, str(Path(__file__).resolve().parent))

ROOT = Path(__file__).resolve().parent.parent
FL = ROOT/'figs'/'lecoanet'
plt.rcParams.update({'font.size': 7, 'font.family': 'serif', 'mathtext.fontset': 'stix', 'pdf.fonttype': 42,
                     'axes.linewidth': .6, 'xtick.major.width': .5, 'ytick.major.width': .5, 'xtick.major.size': 2, 'ytick.major.size': 2})
CDR, CDV, CA = '#0072B2', '#D55E00', '#009E73'
TIMES = (2, 4, 6, 8)


def density_maps():
    cache = FL/'density_cache.npz'
    if cache.exists(): return dict(np.load(cache))
    import lecoanet_density as ld, athena_lec as al
    rd = lambda p: (FL/p).read_text().strip()
    exp = lambda path: [g for p in path.split(',') for g in sorted(glob.glob(str(ROOT/p) if not p.startswith('/') else p))]
    cols = {'D4096': ('ref', None), 'A512': ('athena', 'external/athena_runs/A512_d1'), 'A256': ('athena', 'external/athena_runs/A256_d1'),
            'DV256': ('ours', 'runs/kg_kh256_re1e5_t*,runs/he_kh256_re1e5_t*'), 'DR256': ('ours', rd('dr256_dirs.txt')),
            'DV128': ('ours', 'runs/khre128_v174_t*'), 'DR128': ('ours', rd('dr128_dirs.txt'))}
    out = {}
    for lab, (kind, path) in cols.items():
        for t in TIMES:
            if kind == 'ref': m = ld.ref_rho(t, 256)
            elif kind == 'athena':
                m = al.snapshot(str(ROOT/path), t)[1]
                if m.shape[1] > 256: b = m.shape[1]//256; m = m.reshape(512, b, 256, b).mean(axis=(1, 3))
            else: m = ld.ours_rho(exp(path), t, 256)
            if m is not None: out['%s_%d' % (lab, t)] = m.astype(np.float32)
            print(lab, t, None if m is None else m.shape, flush=True)
    np.savez_compressed(cache, **out); return out


def density(out):
    M = density_maps()
    cols = (('D4096', 'D4096'), ('A512', 'A512'), ('A256', 'A256'), ('DV256', 'DV256'), ('DR256', 'DR256'), ('DV128', 'DV128'), ('DR128', 'DR128'))
    w = 3.4; left, right, top, bot = .27, .03, .16, .47
    pw = (w-left-right)/len(cols); H = top+bot+2*pw*len(TIMES)
    fig = plt.figure(figsize=(w, H))
    for i, t in enumerate(TIMES):
        for j, (key, lab) in enumerate(cols):
            ax = fig.add_axes([(left+j*pw)/w, (bot+(len(TIMES)-1-i)*2*pw)/H, pw/w, 2*pw/H])
            m = M.get('%s_%d' % (key, t))
            if m is None: ax.set_facecolor('.92')
            else: im = ax.imshow(m, origin='lower', extent=[0, 1, 0, 2], cmap='viridis', vmin=1, vmax=2, interpolation='nearest', aspect='auto')
            ax.set_xlim(0, 1); ax.set_ylim(0, 2); ax.set_xticks([.5]); ax.set_yticks([.5, 1, 1.5])
            ax.tick_params(direction='in', top=True, right=True, labelsize=5.5, color='w', pad=1.5)
            ax.set_xticklabels(['0.5'] if i == len(TIMES)-1 else []); ax.set_yticklabels(['0.5', '1', '1.5'] if j == 0 else [])
            if i == 0: ax.set_title(lab, fontsize=6.3, pad=2)
            if j == 0: ax.set_ylabel('$y$', labelpad=0, fontsize=7)
            if i == len(TIMES)-1: ax.set_xlabel('$x$', labelpad=0, fontsize=7)
            if j == 0: ax.text(.07, .97, '$t=%d$' % t, transform=ax.transAxes, ha='left', va='top', fontsize=6, color='w')
            for sp in ax.spines.values(): sp.set_linewidth(.4)
    cax = fig.add_axes([.25, .1/H, .5, .07/H]); cb = fig.colorbar(im, cax=cax, orientation='horizontal', extend='both')
    cb.set_label(r'$\rho$', labelpad=0, fontsize=7); cb.ax.tick_params(labelsize=6, pad=1)
    for ext in ('pdf', 'png'): fig.savefig(out/('fig_lecoanet_density.'+ext), dpi=400)
    print('wrote', out/'fig_lecoanet_density.pdf')


def series(out):
    import lecoanet_series as ls
    res = json.load(open(FL/'series_all.json')); paper = json.load(open(ls.REF/'paper_curves.json'))
    def style(lab, v):
        col = CA if v.get('code') == 'athena' else (CDR if lab.startswith('DR') else CDV)
        n = ''.join(ch for ch in lab.split(' d')[0] if ch.isdigit())
        return col, {'128': ':', '256': '-', '512': '--'}.get(n, '-.')
    fig, ax = plt.subplots(3, 2, figsize=(3.4, 4.3), sharex=True, gridspec_kw=dict(height_ratios=[1.5, 1, 1.5]))
    fig.subplots_adjust(left=.155, right=.985, top=.96, bottom=.17, wspace=.42, hspace=.09)
    for j, dr in enumerate((0, 1)):
        refname = 'D2048' if dr == 0 else 'D4096'
        refc = [o for o in paper if o['quantity'] == 'S' and o['drho'] == dr and o['run'] == refname][0]
        rp = np.array(refc['points']); rp = rp[np.argsort(rp[:, 0])]
        for o in paper:
            if o['drho'] != dr: continue
            p = np.array(o['points']); p = p[np.argsort(p[:, 0])]
            kw = dict(color='k' if o['run'].startswith('D') else '.55', lw=.5, zorder=1)
            if o['quantity'] == 'S': ax[0, j].plot(p[:, 0], p[:, 1], **kw)
            elif o['quantity'] == 'dS': ax[1, j].plot(p[:, 0], p[:, 1], **kw)
            else: ax[2, j].semilogy(p[:, 0], p[:, 1], **kw)
        tr = [2, 4, 6, 8]; Sr = [ls.ref_data(dr, t)[0] for t in tr]
        ax[0, j].plot(tr, Sr, 'k*', ms=4.5, zorder=5)
        for lab, v in res.items():
            if v['drho'] != dr: continue
            col, lsty = style(lab, v)
            r = np.array([(q[0], q[1]) for q in v['rows']])
            ax[0, j].plot(r[:, 0], r[:, 1], lsty, color=col, lw=1.0, zorder=3)
            if dr == 1:
                m = r[:, 0] <= rp[-1, 0]
                ax[1, j].plot(r[m, 0], r[m, 1]-np.interp(r[m, 0], rp[:, 0], rp[:, 1]), lsty, color=col, lw=1.0, zorder=3)
            sn = np.array([(q[0], q[1]-ls.ref_data(dr, int(round(q[0])))[0]) for q in v['rows'] if q[2] is not None])
            if len(sn): ax[1, j].plot(sn[:, 0], sn[:, 1], 'o', color=col, ms=2.6, mfc='none', mew=.6, zorder=4)
            l = np.array([(q[0], q[2]) for q in v['rows'] if q[2] is not None])
            if len(l): ax[2, j].semilogy(l[:, 0], l[:, 1], lsty, color=col, lw=1.0, marker='o', ms=2.4, zorder=3)
        ax[0, j].set_title(r'$\Delta\rho/\rho_0=%d$' % dr, fontsize=7, pad=2)
        ax[1, j].axhline(0, color='k', lw=.3)
        ax[2, j].set_xlabel('$t$', labelpad=1, fontsize=7); ax[2, j].set_xlim(0, 10); ax[2, j].set_xticks([0, 2, 4, 6, 8, 10])
        for a in ax[:, j]: a.tick_params(direction='in', top=True, right=True, labelsize=6, pad=1.5, which='both')
    ax[0, 0].set_ylabel('$S$', labelpad=2, fontsize=7); ax[1, 0].set_ylabel(r'$S-S_{\rm ref}$', labelpad=2, fontsize=7); ax[2, 0].set_ylabel(r'$L_2$ of the dye error', labelpad=2, fontsize=7)
    ax[2, 0].set_ylim(5e-9, .6); ax[2, 1].set_ylim(5e-5, .8)
    H = [Line2D([], [], color=CDR, lw=1, label='DR'), Line2D([], [], color=CDV, lw=1, label='DV'), Line2D([], [], color=CA, lw=1, label='Athena++ (run here)'),
         Line2D([], [], color='k', lw=1, ls=':', label='128'), Line2D([], [], color='k', lw=1, ls='-', label='256'), Line2D([], [], color='k', lw=1, ls='--', label='512'),
         Line2D([], [], color='k', lw=.5, label='Dedalus (paper)'), Line2D([], [], color='.55', lw=.5, label='Athena (paper)'),
         Line2D([], [], color='k', marker='*', ls='none', ms=4.5, label='Dedalus snapshots')]
    fig.legend(handles=H, loc='lower center', ncol=3, fontsize=6, frameon=False, handlelength=2.2, columnspacing=1.2, labelspacing=.3, bbox_to_anchor=(.55, -.005))
    for ext in ('pdf', 'png'): fig.savefig(out/('fig_lecoanet_series.'+ext), dpi=400)
    print('wrote', out/'fig_lecoanet_series.pdf')


if __name__ == '__main__':
    out = Path(sys.argv[1]); what = sys.argv[2:] or ['density', 'series']
    if 'density' in what: density(out)
    if 'series' in what: series(out)
