#!/usr/bin/env python3
"""2D Riemann problem (analysis/ic2d.py riemann): Lagrangian runs against the Eulerian reference.

  rp2d_compare.py <reference.npz> <out.png> name=<checkpoint> [name=<checkpoint> ...] [--box 3] [--n 400]
The unit square is the centre of the periodic box. Densities m/V of the Laguerre owners are rastered on n x n points
of the unit square; the reference (index order [iy, ix]) is block-averaged to the same grid. Prints the relative L1
density difference, the density range, and the asymmetry about the diagonal; draws density with 30 contours.
A run made in a scaled box (ic2d.py riemann --unit) is scaled back to the box of side --box (lengths and time)."""
import struct, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parent)); import kepler_score as ks
from final_density_maps import rho_map
a = sys.argv[1:]; box = float(a[a.index('--box')+1]) if '--box' in a else 3.; n = int(a[a.index('--n')+1]) if '--n' in a else 400
ref = np.load(a[0]); out = a[1]; runs = [s.partition('=')[::2] for s in a[2:] if '=' in s and not s.startswith('--')]
R = ref['rho']; k = R.shape[0]//n; assert R.shape[0] == k*n; R = R.reshape(n, k, n, k).mean(axis=(1, 3)); c = box/2
maps = [('Eulerian reference %d$^2$' % ref['rho'].shape[0], R)]
print('reference t = %.4f, rho [%.4f, %.4f]' % (float(ref['time']), ref['rho'].min(), ref['rho'].max()))
for name, cp in runs:
    z = ks.state(cp); t = ks.stamp(cp)
    with open(cp, 'rb') as fh:
        fh.seek(-52, 2); s = struct.unpack('<d12xiiddd', fh.read(52))[3]/box
    z[:, :2] /= s; z[:, [6, 8, 9]] /= s*s; t /= s
    m = rho_map(z, c-.5, c+.5, c-.5, c+.5, n, (box, box))
    inside = (abs(z[:, 0]-c) < .5) & (abs(z[:, 1]-c) < .5); d = z[inside, 6]/z[inside, 8]
    print('%-12s t = %.4f  L1 |rho - ref| / mean(ref) = %.4f   cell density [%.4f, %.4f]   diagonal asymmetry L1 %.2e   cells in the unit square %d'
          % (name, t, abs(m-R).mean()/R.mean(), d.min(), d.max(), abs(m-m.T).mean()/m.mean(), inside.sum()))
    maps.append((name, m))
f, ax = plt.subplots(1, len(maps), figsize=(4.6*len(maps), 4.9), squeeze=False)
lev = np.linspace(R.min(), R.max(), 32)[1:-1]; g = (np.arange(n)+.5)/n
for q, (name, m) in zip(ax[0], maps):
    im = q.imshow(m, origin='lower', extent=(0, 1, 0, 1), cmap='viridis', vmin=R.min(), vmax=R.max(), interpolation='nearest')
    q.contour(g, g, m, levels=lev, colors='k', linewidths=.3); q.set_title(name, fontsize=10); q.set_xlabel('x')
f.colorbar(im, ax=ax[0].tolist(), shrink=.8, label='density'); f.savefig(out, dpi=160, bbox_inches='tight'); print('saved', out)
