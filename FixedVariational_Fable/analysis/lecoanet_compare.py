#!/usr/bin/env python3
"""Compare a 2D KH snapshot with the Lecoanet et al. (2016) reference solution (Zenodo 5803759).

  lecoanet_compare.py <reference.h5> <khout.dat> [N=1024] [png]

Dye entropy S = int rho s dV, s = -c ln c (paper Eq. 5): reference on its own grid, ours from the cell masses and
cell dye values. L2(c - c_ref) = [int (c - c_ref)^2 dV]^1/2 (paper Eq. 11) on an N x 2N raster: the reference
averaged over blocks of its grid, ours the dye of the Laguerre cell that owns each pixel centre."""
import sys, os
from pathlib import Path
import numpy as np, h5py
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler_score as ks
from final_density_maps import owner


def ours(f):
    z = ks.state(f); raw = open(f+'.dye', 'rb').read(); n = len(z)
    r = np.frombuffer(raw[len(raw)-24*n:], dtype=[('id', '<i8'), ('m', '<f8'), ('c', '<f8')])
    o = np.argsort(r['id']); ids = r['id'][o]; k = np.searchsorted(ids, z[:, 12].astype(np.int64))
    assert np.all(ids[k] == z[:, 12]); return z, r['c'][o][k]


def sdye(c):
    c = np.clip(c, 1e-300, 1.0); return -c*np.log(c)


def main():
    ref, mine = sys.argv[1], sys.argv[2]
    N = int(sys.argv[3]) if len(sys.argv) > 3 else 1024
    with h5py.File(ref, 'r') as h:
        tref = float(h['scales/sim_time'][0]); c = h['tasks/c'][0]; rho = h['tasks/rho'][0]
    nx, nz = c.shape; dV = (1.0/nx)*(2.0/nz)
    S_ref = float(np.sum(rho*sdye(c))*dV)
    bx, bz = nx//N, nz//(2*N); assert bx*N == nx and bz*2*N == nz
    cr = c.reshape(N, bx, 2*N, bz).mean(axis=(1, 3)).T          # [z, x] raster of the block means
    del c, rho
    z, cc = ours(mine); t = ks.stamp(mine)
    S = float(np.sum(z[:, 6]*sdye(cc)))
    X, Y = np.meshgrid((np.arange(N)+.5)/N, (np.arange(2*N)+.5)/N)
    o = owner(z, np.c_[X.ravel(), Y.ravel()], (1., 2.))
    cm = cc[o].reshape(2*N, N)
    L2 = float(np.sqrt(np.sum((cm-cr)**2)*(1.0/N)*(1.0/N)))
    print('t_ref %.5f t %.5f | dye entropy S %.6f  S_ref %.6f  (S-S_ref)/S_ref %+.4f | L2(c-c_ref) %.5f  (raster %dx%d, cells %d)'
          % (tref, t, S, S_ref, (S-S_ref)/S_ref, L2, N, 2*N, len(z)))
    if len(sys.argv) > 4:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(7.5, 3.6), sharey=True)       # Lecoanet+2016 Fig. 1 style: z in [0, 1], RdBu_r
        for a, f, lab in zip(ax, (cm, cr), ('dynamic variational', 'reference (Lecoanet+2016)')):
            im = a.imshow(f[:N], origin='lower', extent=[0, 1, 0, 1], cmap='RdBu_r', vmin=0, vmax=1, interpolation='nearest')
            a.set_title('%s, t=%.2f' % (lab, t), fontsize=9); a.set_xlabel(r'$x/L_x$')
        ax[0].set_ylabel(r'$z$')
        cb = fig.colorbar(im, ax=list(ax), fraction=0.025, pad=0.02); cb.set_label('c')
        fig.savefig(sys.argv[4], dpi=150, bbox_inches='tight')


if __name__ == '__main__':
    main()
