#!/usr/bin/env python3
"""Score of the 3D sound-wave test: soundwave3d_score.py <amp> name=<run dir> [...] (runs in order of resolution).
Mean |rho_i(T) - rho_i(0)| / amp and mean |v_i(T) - v_i(0)| / amp over the particles (last snapshot against snap 0),
and the order between consecutive runs."""
import sys, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common'); import lag3d_io
amp = float(sys.argv[1]); rows = []
for spec in sys.argv[2:]:
    name, d = spec.split('=', 1); f = sorted(glob.glob(d+'/snap_*.l3d')); a, ma = lag3d_io.read_l3d(f[0]); b, mb = lag3d_io.read_l3d(f[-1])
    oa, ob = np.argsort(a['id']), np.argsort(b['id']); ra, rb = lag3d_io.density(a)[oa], lag3d_io.density(b)[ob]
    dv = np.sqrt(sum((a[k][oa]-b[k][ob])**2 for k in ('vx', 'vy', 'vz')))
    E = lambda q: np.sum(q['mass']*(q['u']+.5*(q['vx']**2+q['vy']**2+q['vz']**2)))
    rows.append((name, len(ra), float(mb['time']), np.mean(abs(rb-ra))/amp, np.mean(dv)/amp, (E(b)-E(a))/E(a)))
print('%-16s %8s %8s %12s %12s %10s %8s %8s' % ('run', 'cells', 't', 'L1 rho/amp', 'L1 v/amp', 'dE/E', 'ord rho', 'ord v'))
for k, r in enumerate(rows):
    o = ('', '')
    if k and rows[k-1][1] != r[1]:
        s = np.log((r[1]/rows[k-1][1])**(1/3)); o = ('%.2f' % (np.log(rows[k-1][3]/r[3])/s), '%.2f' % (np.log(rows[k-1][4]/r[4])/s))
    print('%-16s %8d %8.5f %12.4e %12.4e %10.1e %8s %8s' % (*r, *o))
