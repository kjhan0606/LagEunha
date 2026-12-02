#!/usr/bin/env python3
"""Difference between 3D snapshots of the same time: l3d_state_diff.py <reference.l3d> name=<snapshot.l3d> ...
Per-particle (matched by id): mean |rho - rho_ref| / mean rho_ref, rms velocity difference, rms displacement in units
of the mean spacing, density range, total energy."""
import sys, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common'); import lag3d_io
a, ma = lag3d_io.read_l3d(sys.argv[1]); oa = np.argsort(a['id']); ra = lag3d_io.density(a)[oa]; n = len(ra)
box = np.array(ma['box'], float).reshape(3, 2) if 'box' in ma else None; L = (box[:, 1]-box[:, 0]) if box is not None else np.ones(3)
h = (np.prod(L)/n)**(1/3)
E = lambda q: float(np.sum(q['mass']*(q['u']+.5*(q['vx']**2+q['vy']**2+q['vz']**2))))
print('reference t=%.6g cells %d rho [%.4f, %.4f] E %.12g' % (float(ma['time']), n, ra.min(), ra.max(), E(a)))
for spec in sys.argv[2:]:
    name, f = spec.split('=', 1); b, mb = lag3d_io.read_l3d(f); ob = np.argsort(b['id']); rb = lag3d_io.density(b)[ob]
    dv = np.sqrt(sum((a[k][oa]-b[k][ob])**2 for k in ('vx', 'vy', 'vz')))
    dx = np.stack([a[k][oa]-b[k][ob] for k in ('x', 'y', 'z')], 1); dx -= L*np.round(dx/L)
    print('%-12s t=%.6g L1(rho) %.5f %%  rms dv %.3e  rms dx/h %.3e  rho [%.4f, %.4f]  E %.12g' % (name, float(mb['time']), 100*np.mean(abs(rb-ra))/ra.mean(),
          np.sqrt(np.mean(dv**2)), np.sqrt(np.mean((dx**2).sum(1)))/h, rb.min(), rb.max(), E(b)))
