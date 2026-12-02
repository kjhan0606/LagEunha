#!/usr/bin/env python3
"""Kinetic energy of 3D Taylor-Green runs from their snapshots.

  tgv_ke.py name=<run dir> [name=<run dir> ...] [--fig out.png]
Prints t, KE/M (initially 1/8), thermal energy change per mass, total-energy change per mass, max density contrast,
and the dissipation rate -d(KE/M)/dt by centred differences between snapshots."""
import glob, sys
import numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
import lag3d_io
args = [a for a in sys.argv[1:] if '=' in a]; fig = sys.argv[sys.argv.index('--fig')+1] if '--fig' in sys.argv else None
res = {}
for spec in args:
    name, _, d = spec.partition('='); rows = []
    for f in sorted(glob.glob(d+'/snap_*.l3d')):
        q, meta = lag3d_io.read_l3d(f); t = meta['time']
        m = q['mass']; M = m.sum(); ke = .5*(m*(q['vx']**2+q['vy']**2+q['vz']**2)).sum()/M; th = (m*q['u']).sum()/M
        rho = q['rho'] if 'rho' in q else m/q['vol']
        rows.append((t, ke, th, rho.min(), rho.max()))
    r = np.array(rows); res[name] = r
    print('== %s (%d snapshots)' % (name, len(r)))
    print('%7s %10s %11s %11s %8s %8s %10s' % ('t', 'KE/M', 'dU/M', 'dE/M', 'rho min', 'rho max', '-dKE/dt'))
    for k, (t, ke, th, lo, hi) in enumerate(r):
        eps = -(r[k+1, 1]-r[k-1, 1])/(r[k+1, 0]-r[k-1, 0]) if 0 < k < len(r)-1 else np.nan
        print('%7.3f %10.6f %11.3e %11.3e %8.4f %8.4f %10.5f' % (t, ke, th-r[0, 2], ke+th-r[0, 1]-r[0, 2], lo, hi, eps))
if fig:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    f, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    for name, r in res.items():
        ax[0].plot(r[:, 0], r[:, 1]/r[0, 1], label=name)
        tm = .5*(r[1:, 0]+r[:-1, 0]); ax[1].plot(tm, -np.diff(r[:, 1])/np.diff(r[:, 0]), label=name)
    ax[1].plot([8.98], [0.01252], 'k*', ms=9, label='DNS Re=1600 peak')
    ax[0].set_xlabel('t'); ax[0].set_ylabel('KE / KE(0)'); ax[1].set_xlabel('t'); ax[1].set_ylabel('-d(KE/M)/dt'); ax[1].legend(fontsize=8)
    f.tight_layout(); f.savefig(fig, dpi=150); print('saved', fig)
