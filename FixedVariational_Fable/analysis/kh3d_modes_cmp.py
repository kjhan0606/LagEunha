#!/usr/bin/env python3
"""3D KH mode amplitude M(t) (McNally et al. 2012, Exam/Tests3D/KH3D/analyze.py) of runs against the archived Riemann run.

  kh3d_modes_cmp.py name=<run dir> [name=<run dir> ...]

Prints M(t) and the density range at the common snapshot times, and the relative difference from the Riemann run."""
import sys, glob, numpy as np
C = '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'
sys.path.insert(0, C+'/Exam/Tests3D/KH3D'); sys.path.insert(0, C+'/Exam/Tests3D/common'); import analyze, lag3d_io
runs = {'riemann': C+'/Research/VariationalSharedFaceEvolution_20261120_v1/native3d/kh_mcnally_matched/riemann'}
for a in sys.argv[1:]:
    k, d = a.split('=', 1); runs[k] = d
out = {}
for k, p in runs.items():
    rows = {}
    for f in sorted(glob.glob(p+'/snap_*.l3d')):
        d, m = lag3d_io.read_l3d(f); rho = lag3d_io.density(d); rows[round(float(m['time']), 3)] = (float(analyze.mode_amplitude(d)), float(rho.min()), float(rho.max()))
    out[k] = rows
ts = sorted(set.intersection(*[set(r) for r in out.values()])) if len(out) > 1 else sorted(out['riemann'])
print('%6s ' % 't'+' '.join('%34s' % k for k in out))
for t in ts[::2] if len(ts) > 16 else ts:
    print('%6.3f ' % t+' '.join('%10.5f [%5.3f,%6.3f] %+6.2f%%   ' % (*out[k][t], 100*(out[k][t][0]/out['riemann'][t][0]-1)) for k in out))
