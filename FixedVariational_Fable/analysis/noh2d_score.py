#!/usr/bin/env python3
"""2D Noh at one time against the cold-limit solution (rho = 16 inside r_s = t/3, 1 + t/r outside).

  noh2d_score.py <checkpoint or state_ids.bin> [...]

Cells by generator radius from (1,1): volume-weighted L1 of the density in r < 0.36 (the range of the manuscript
figure), mean and rms scatter of the post-shock density in 0.05 < r < 0.8 r_s, volume-weighted mean density of the
cells with r < 0.025 and r < 0.05, and the shock position (radius where the binned density crosses 8)."""
import sys, struct
import numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as k
for p in sys.argv[1:]:
    if p.endswith('.bin'):
        a = np.fromfile(p).reshape(-1, 13); t = 0.6
    else:
        a = k.state(p); t = k.stamp(p)
    r = np.hypot(a[:, 0]-1, a[:, 1]-1); V = a[:, 8]; rho = a[:, 6]/V; rs = t/3
    ex = np.where(r < rs, 16., 1+t/np.maximum(r, 1e-12))
    u = r < .36
    L1 = np.sum(V[u]*abs(rho[u]-ex[u]))/np.sum(V[u]*ex[u])
    post = (r > .05) & (r < .8*rs)
    pre = (r > 1.2*rs) & (r < .36)
    vr = ((a[:, 0]-1)*a[:, 2]+(a[:, 1]-1)*a[:, 3])/np.maximum(r, 1e-12)
    b = np.arange(0, .4, .01); c = .5*(b[1:]+b[:-1])
    prof = np.array([np.sum(a[(r >= lo) & (r < hi), 6])/max(np.sum(V[(r >= lo) & (r < hi)]), 1e-300) for lo, hi in zip(b[:-1], b[1:])])
    j = np.where(prof > 8)[0]
    print('%s\n  t=%.3f cells %d  L1(rho, r<0.36) %.4f | post-shock rho mean %.3f rms scatter %.3f (exact 16) | pre-shock L1 %.4f | centre r<0.025: %.2f  r<0.05: %.2f | shock radius %.4f (exact %.4f) | post-shock |v_r| mean %.4f' % (
        p[-70:], t, len(a), L1, np.sum(a[post, 6])/np.sum(V[post]), np.sqrt(np.mean((rho[post]-16)**2)),
        np.sum(V[pre]*abs(rho[pre]-ex[pre]))/np.sum(V[pre]*ex[pre]),
        np.sum(a[r < .025, 6])/max(np.sum(V[r < .025]), 1e-300), np.sum(a[r < .05, 6])/np.sum(V[r < .05]),
        c[j[-1]]+.005 if len(j) else 0, rs, np.mean(abs(vr[post]))))
