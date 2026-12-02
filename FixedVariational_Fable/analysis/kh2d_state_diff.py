#!/usr/bin/env python3
"""Difference between 2D checkpoints of the same time: kh2d_state_diff.py <reference checkpoint> name=<checkpoint> ...
Density L1 of the 384-raster relative to the reference mean, rms velocity difference, density range, total momentum."""
import sys, numpy as np
C = '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/OriginalPVVariationalKH_20261119_v1/comparisons'
sys.path.insert(0, C); import kh_density as K
zr = K.state(sys.argv[1]); fr = K.raster(zr, 384)[0]
for a in sys.argv[2:]:
    n, f = a.split('=', 1); z = K.state(f); fa = K.raster(z, 384)[0]; rho = z[:, 6]/z[:, 8]
    print('%-14s L1(rho) %.5f %%  rms dv %.3e  rho [%.4f, %.4f]  cells %d' % (n, 100*np.sum(abs(fa[:, :, 0]-fr[:, :, 0]))/np.sum(fr[:, :, 0]),
          np.sqrt(np.average(np.sum((fa[:, :, 1:]-fr[:, :, 1:])**2, axis=2), weights=fr[:, :, 0])), rho.min(), rho.max(), len(z)))
