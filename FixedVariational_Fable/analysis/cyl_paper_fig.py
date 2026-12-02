#!/usr/bin/env python3
"""One-column figure of the Mach-3 cylinder: density of the dynamic variational run above the dynamic Riemann run.

  cyl_paper_fig.py <time> <variational run dir> <out.pdf>
Panels touch, labels are inside the panels, one colour bar."""
import os, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
sys.path.insert(0, str(Path(__file__).resolve().parent)); import cyl_compare as C
t, run, out = float(sys.argv[1]), sys.argv[2], sys.argv[3]
box = (1., 9., 0., 4.)
pts, use, shape = C.grid(box, 1000)
cps = [('Dynamic variational', C.find(run, t)), ('Dynamic Riemann', C.find(','.join(C.RIEMANN), t))]
plt.rcParams.update({'font.size': 7, 'font.family': 'serif', 'mathtext.fontset': 'stix', 'pdf.fonttype': 42})
w = 3.4; left, right = .085, .985; pw = w*(right-left); ph = pw*(box[3]-box[2])/(box[1]-box[0]); bot, top = .80, .07; H = 2*ph+bot+top
fig, ax = plt.subplots(2, 1, figsize=(w, H), sharex=True, gridspec_kw=dict(hspace=0, left=left, right=right, top=1-top/H, bottom=bot/H))
for a, (name, cp) in zip(ax, cps):
    z = C.W.material_field(Path(cp))(pts[use]); img = np.full(len(pts), np.nan); img[use] = z['rho']
    im = a.imshow(img.reshape(shape), origin='lower', extent=box, cmap='viridis', vmin=0, vmax=4.2, aspect='equal', interpolation='nearest', rasterized=True)
    a.add_patch(plt.Circle((2.5, 2.), .5, color='0.6', lw=0))
    a.text(.985, .93, '%s, $t=%.3f$' % (name, C.stamp(cp)), transform=a.transAxes, ha='right', va='top', color='w', fontsize=7,
           path_effects=[pe.withStroke(linewidth=1.5, foreground='k')])
    a.set_ylabel('$y$', labelpad=1); a.tick_params(direction='in', top=True, right=True, length=2)
ax[1].set_yticks([0, 1, 2, 3]); ax[0].set_yticks([0, 1, 2, 3, 4]); ax[0].set_yticklabels(['', '1', '2', '3', '4']); ax[1].set_xlabel('$x$', labelpad=1); ax[1].set_xticks(range(1, 10))
cax = fig.add_axes([.25, .115, .5, .02]); cb = fig.colorbar(im, cax=cax, orientation='horizontal'); cb.set_label(r'$\rho$', labelpad=1); cb.ax.tick_params(length=2)
fig.savefig(out, dpi=300); print('saved', out)
