#!/usr/bin/env python3
"""Manuscript Fig. 3 (2026-12-03, user: replace the pressure/velocity figures by the density of the dynamic variational
operator, comparable with Fig. 2). The layout and every plotting setting are copied from the script that drew Fig. 2
(Git_publish.../Manuscript/Overleaf_20261104/data/cylinder_layout_20261109/make_compact_figures.py, density branch):
4x2 panels, eight problems (the stationary contact is omitted), Noh shown for 0.025 <= x <= 1, blue cell segments and
points, black dashed reference of the paper archive.

  ms_fig_1d.py <out_dir> [variant=A_P37] [--riemann]
writes <out_dir>/fig_var_1d_density.pdf from runs1d/<variant>/<case>/final.csv; --riemann also redraws Fig. 2 from the
archive (fig_material_1d_density_check.pdf) to check that the two figures share the layout."""
import sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.ticker import MaxNLocator

ROOT = Path(__file__).resolve().parent.parent
PAPER = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Manuscript/Overleaf_20261104/data/material_1d_20261105')
PANELS = [(0, 'sod', 'Sod'), (1, 'blast', 'Blast'), (2, 'noh', 'Noh'), (3, 'shu', 'Shu–Osher'), (4, 'lax', 'Lax'),
          (5, 'double_fan', 'Rarefaction'), (6, 'collision', 'Collision'), (8, 'moving_contact', 'Moving\ncontact')]
plt.rcParams.update({'font.size': 10, 'font.family': 'serif', 'mathtext.fontset': 'stix', 'pdf.fonttype': 42,
                     'axes.labelsize': 10, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 10})


def run_cells(variant, case):
    r = np.genfromtxt(ROOT/'runs1d'/variant/case/'final.csv', delimiter=',', names=True)
    r = r[np.argsort(r['left'])]
    lo, hi = (-5., 5.) if case == 'shu' else (0., 1.)
    r = r[(r['right'] > lo) & (r['left'] < hi)]
    return np.maximum(r['left'], lo), np.minimum(r['right'], hi), r['rho']


def figure(cells, out):
    a = np.load(PAPER/'profiles.npz')
    fig, axes = plt.subplots(4, 2, figsize=(3.4, 6.35))
    fig.subplots_adjust(left=.15, right=.96, bottom=.055, top=.985, wspace=.42, hspace=.42)
    for ax, (k, case, label) in zip(axes.flat, PANELS):
        left, right, y = cells(a, k, case)
        x, vref = a[f'x{k}'], a[f'ref{k}'][:, 0]
        ax.add_collection(LineCollection(np.stack([np.c_[left, y], np.c_[right, y]], axis=1), colors='#0072B2', linewidths=.65, label='Cells'))
        ax.plot(x, vref, 'k--', lw=.6, label='Reference')
        ax.plot(.5*(left+right), y, '.', color='#0072B2', ms=1.25)
        ax.set_xlim(.025 if k == 2 else left.min(), right.max())
        ax.set_xlabel('$x$', labelpad=0); ax.set_ylabel(r'$\rho$', labelpad=0)
        low, high = min(y.min(), vref.min()), max(y.max(), vref.max()); span = max(high-low, abs(high)*.05, .05)
        ax.set_ylim(low-.08*span, high+(.95 if k == 0 else (.7 if k == 8 else .35))*span)
        ax.text(.04, .97, label, transform=ax.transAxes, ha='left', va='top', fontsize=10)
        ax.tick_params(pad=1, direction='in', top=True, right=True)
        ax.xaxis.set_major_locator(MaxNLocator(2))
        if k == 2: ax.set_xticks([.025, .5, 1.], ['0.025', '0.5', '1.0'])
        ax.yaxis.set_major_locator(MaxNLocator(3))
        if k == 0:
            ax.legend(loc='upper left', bbox_to_anchor=(.01, .85), frameon=False, handlelength=.9, handletextpad=.3, borderpad=0, labelspacing=.0)
    fig.savefig(out, dpi=240); plt.close(fig); print('wrote', out)


if __name__ == '__main__':
    args = [x for x in sys.argv[1:] if not x.startswith('--')]
    out = Path(args[0]); variant = args[1] if len(args) > 1 else 'A_P37'
    figure(lambda a, k, case: run_cells(variant, case), out/'fig_var_1d_density.pdf')
    if '--riemann' in sys.argv:
        figure(lambda a, k, case: (a[f'left{k}'], a[f'right{k}'], a[f'data{k}'][:, 3]), out/'fig_material_1d_density_check.pdf')
