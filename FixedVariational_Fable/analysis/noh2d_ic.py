#!/usr/bin/env python3
"""2D Noh initial condition with a prescribed exterior for the dynamic variational runner.

  noh2d_ic.py <out dir> [--rp 0.9]

Source: the regular 64^2 initial state of the manuscript run (noh_glass_approved_20261109_v1/regular, box [0,2]^2,
rho 1, P 1e-6, unit velocity towards (1,1)). The records are reordered so that the cells with r0 <= rp come first
(ids 0 .. Ne-1, evolved) and the rest follow (ids >= Ne: analytic cold inflow, GFS_VAR_PRESCRIBED_ORBIT_ID=Ne with
GFS_VAR_PRESCRIBED_RADIAL=1 and centre (1,1)). Nothing else is changed."""
import argparse, json, struct, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kepler_ic import fnv64, REC
SRC = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/'
           'material_pressure_acceleration_20261107_v1/noh_glass_approved_20261109_v1/regular')
ap = argparse.ArgumentParser(); ap.add_argument('out', type=Path); ap.add_argument('--rp', type=float, default=0.9)
a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=False)
raw = (SRC/'khout.000001.dat').read_bytes()
head = struct.unpack('<iIQIIQQQIIQ', raw[:64]); n = head[2]
assert head[3] == REC and len(raw) == 64+n*REC+52
rec = np.frombuffer(raw[64:64+n*REC], dtype='u1').reshape(n, REC).copy(); footer = raw[64+n*REC:]
x = np.ndarray((n,), '<f8', rec, 24, (REC,)); y = np.ndarray((n,), '<f8', rec, 32, (REC,))
r0 = np.hypot(x-1, y-1); order = np.argsort(r0 > a.rp, kind='stable')
rec = rec[order].copy(); ne = int((r0 <= a.rp).sum())
np.ndarray((n,), '<u8', rec, 8, (REC,))[:] = np.arange(n, dtype='u8')
body = rec.tobytes()+footer
header = struct.pack('<iIQIIQQQIIQ', head[0], head[1], n, head[3], head[4], head[5], head[6], n*REC, head[8], head[9], fnv64(body, a.out))
(a.out/'khout.000001.dat').write_bytes(header+body)
(a.out/'params.dat').write_bytes((SRC/'params.dat').read_bytes())
info = dict(cells=n, evolved=ne, prescribed=n-ne, rp=a.rp, source=str(SRC))
(a.out/'ic.json').write_text(json.dumps(info)+'\n'); print(json.dumps(info))
