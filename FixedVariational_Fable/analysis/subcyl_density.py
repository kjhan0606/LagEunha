#!/usr/bin/env python3
"""Density field of the cylinder run, wake region, with a labelled colour bar.
  subcyl_density.py <out.png> <run_dir> <t1> [t2 ...]     the snapshot nearest to each time is used"""
import sys, glob
from pathlib import Path
import numpy as np
from scipy.interpolate import griddata
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler_score as ks
out, run, times = sys.argv[1], sys.argv[2], [float(x) for x in sys.argv[3:]]
fs = sorted([f for f in glob.glob(run+'/to_t*/cylmat.*.dat') if 'aborted' not in f], key=ks.stamp)
st = np.array([ks.stamp(f) for f in fs])
X, Y = np.meshgrid(np.linspace(1, 11, 1500), np.linspace(0, 4, 600))
fig, ax = plt.subplots(len(times), 1, figsize=(11, 4.3*len(times)), squeeze=False)
for a, t in zip(ax[:, 0], times):
    k = int(np.argmin(abs(st-t))); s = ks.state(fs[k]); m = (s[:, 0] > .5) & (s[:, 0] < 11.5)
    rho = s[m, 6]/s[m, 8]
    g = griddata((s[m, 0], s[m, 1]), rho, (X, Y), method='nearest')
    g[np.hypot(X-2.5, Y-2) < .5] = np.nan
    w = (s[m, 0] > 3.2) & (s[m, 0] < 10)
    im = a.imshow(g, origin='lower', extent=(1, 11, 0, 4), cmap='turbo', vmin=.85, vmax=1.12, interpolation='nearest')
    a.add_patch(plt.Circle((2.5, 2), .5, color='0.3'))
    a.set_title('Re 20, t = %.2f   density (cell values; wake x>3.2: %.3f - %.3f, all: %.2f - %.2f)' % (st[k], rho[w].min(), rho[w].max(), rho.min(), rho.max()), fontsize=10)
    a.set_xlabel('x'); a.set_ylabel('y'); fig.colorbar(im, ax=a, label='density', shrink=.85, extend='both')
fig.tight_layout(); fig.savefig(out, dpi=150); print('wrote', out)
