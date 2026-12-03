#!/usr/bin/env python3
"""Density maps of the Lecoanet et al. (2016) KH test (Re = 1e5, drho/rho0 = 1) at t = 2, 4, 6, 8, side by side:
Dedalus D4096 (their reference snapshots), Athena++ (run here), and our runs (DV, DR). Panels touch, labels inside.

  lecoanet_density.py <out.png> <label>=<kind>:<path> [...]
kind 'ref' (path ignored), 'athena' (Athena++ run directory), 'ours' (chain of segment directories, comma separated,
glob patterns allowed; the snapshot nearest to each time within 2e-3 is used). The cell averages are drawn without
smoothing (the reference is block-averaged to 512 x 1024)."""
import sys, glob, os
from pathlib import Path
import numpy as np, h5py
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler_score as ks, athena_lec as al
from final_density_maps import rho_map

ROOT = Path(__file__).resolve().parent.parent
REF = ROOT/'reference'/'lecoanet2016'
TIMES = (2, 4, 6, 8)
plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'stix', 'pdf.fonttype': 42})


def ref_rho(t, n=512):
    with h5py.File(REF/('5_4096_2_%d.h5' % t), 'r') as h:
        r = h['tasks/rho'][0]
    b = r.shape[0]//n
    return r.reshape(n, b, 2*n, b).mean(axis=(1, 3)).T


def ours_rho(dirs, t, n=512):
    best = None
    for d in dirs:
        for f in glob.glob(os.path.join(d, 'khout.*.dat')):
            if not os.path.exists(f+'.dye'): continue
            dt = abs(ks.stamp(f)-t)
            if dt < 2e-3 and (best is None or dt < best[0]): best = (dt, f)
    if best is None: return None
    return rho_map(ks.state(best[1]), 0., 1., 0., 2., n, (1., 2.))


def main():
    out = Path(sys.argv[1]); cols = []
    for a in sys.argv[2:]:
        lab, rest = a.split('=', 1); kind, path = rest.split(':', 1)
        dirs = [g for p in path.split(',') for g in sorted(glob.glob(str(ROOT/p) if not p.startswith('/') else p))] if kind == 'ours' else [path]
        cols.append((lab, kind, dirs))
    nc, nr = len(cols), len(TIMES); w = 7.1; pw = (w-.55)/nc
    fig = plt.figure(figsize=(w, 2*pw*nr+.75))
    H = 2*pw*nr+.75; x0 = .42/w; y0 = .62/H
    for i, t in enumerate(TIMES):
        for j, (lab, kind, dirs) in enumerate(cols):
            if kind == 'ref': m = ref_rho(t)
            elif kind == 'athena':
                p = dirs[0] if dirs[0].startswith('/') else str(ROOT/dirs[0])
                m = al.snapshot(p, t)[1] if glob.glob(os.path.join(p, 'lec.block*.out2.%05d.vtk' % (4*t))) else None
            else: m = ours_rho(dirs, t)
            ax = fig.add_axes([x0+j*pw/w, y0+(nr-1-i)*2*pw/H, pw/w, 2*pw/H])
            if m is None:
                ax.text(.5, .5, 'no data', transform=ax.transAxes, ha='center', va='center', color='.5')
            else:
                im = ax.imshow(m, origin='lower', extent=[0, 1, 0, 2], cmap='viridis', vmin=1, vmax=2, interpolation='nearest', aspect='auto')
                print('t=%d %-14s rho range %.4f %.4f' % (t, lab, m.min(), m.max()), flush=True)
            ax.set_xlim(0, 1); ax.set_ylim(0, 2)
            ax.set_xticks([.25, .75]); ax.set_yticks([0, .5, 1, 1.5] if i < nr-1 else [0, .5, 1, 1.5])
            ax.tick_params(direction='in', top=True, right=True, labelsize=7, color='w', labelcolor='k')
            if j: ax.set_yticklabels([])
            else: ax.set_ylabel('$y$', labelpad=1)
            if i < nr-1: ax.set_xticklabels([])
            else: ax.set_xlabel('$x$', labelpad=1)
            ax.text(.05, .975, (lab+'\n' if i == 0 else '')+'$t=%d$' % t, transform=ax.transAxes, ha='left', va='top', fontsize=7.5,
                    bbox=dict(fc='w', ec='none', alpha=.85, pad=1.5))
    cax = fig.add_axes([.3, .16/H, .4, .1/H]); cb = fig.colorbar(im, cax=cax, orientation='horizontal', extend='both')
    cb.set_label(r'$\rho$', labelpad=1); cb.ax.tick_params(labelsize=7)
    fig.savefig(out, dpi=220); fig.savefig(out.with_suffix('.pdf'), dpi=300); print('wrote', out)


if __name__ == '__main__':
    main()
