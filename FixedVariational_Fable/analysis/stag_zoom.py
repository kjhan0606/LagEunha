#!/usr/bin/env python3
"""Zoom on the front of the cylinder: generators coloured by density (log scale) for several runs / times.
  stag_zoom.py <out.png> <label=run_dir@t> ..."""
import sys, glob
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler_score as ks
plt.rcParams.update({'font.size': 9})
out = sys.argv[1]; items = sys.argv[2:]
fig, ax = plt.subplots(1, len(items), figsize=(5.2*len(items), 5.2), squeeze=False)
for k, it in enumerate(items):
    lab, rest = it.split('='); run, t = rest.split('@')
    fs = sorted([f for f in glob.glob(run+'/to_t*/cylmat.*.dat') if 'aborted' not in f], key=ks.stamp)
    st = np.array([ks.stamp(f) for f in fs]); f = fs[int(np.argmin(abs(st-float(t))))]; a = ks.state(f)
    m = (a[:, 0] > 1.55) & (a[:, 0] < 2.6) & (abs(a[:, 1]-2) < .62); a = a[m]; rho = a[:, 6]/a[:, 8]
    s = ax[0, k].scatter(a[:, 0], a[:, 1], c=rho, s=9, cmap='turbo', norm=LogNorm(.4, 10), lw=0)
    ax[0, k].add_patch(plt.Circle((2.5, 2.), .5, fc='.8', ec='k', lw=.6)); ax[0, k].set_aspect('equal')
    ax[0, k].set_xlim(1.55, 2.6); ax[0, k].set_ylim(1.38, 2.62)
    ax[0, k].set_title('%s, t=%.2f\ndensity %.2f - %.2f' % (lab, ks.stamp(f), rho.min(), rho.max()))
    fig.colorbar(s, ax=ax[0, k], shrink=.75, label='density')
fig.tight_layout(); fig.savefig(out, dpi=150); print('wrote', out)
