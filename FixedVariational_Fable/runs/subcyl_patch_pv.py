#!/usr/bin/env python3
"""Subsonic cylinder IC for the DV host from the archived variational IC (800 x 160, Mach 3): the uniform state differs only
in the pressure, so the thermal energy, pressure and sound speed of every cell record are scaled; positions, masses,
volumes and power weights stay. Record layout found by comparing two host-made ICs that differ only in pressure
(header 64 bytes with an FNV-1a hash of the rest at byte 56; 696-byte records; f8 U at 472 and 672, f8 P at 552,
f4 P at 108 and 112, f4 U at 116, f4 c at 124; 52-byte footer).

  subcyl_patch_pv.py <mach> <out_dir>"""
import struct, subprocess, sys
from pathlib import Path
import numpy as np
mach, out = float(sys.argv[1]), Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
HERE = Path(__file__).resolve().parent; FNV = str(HERE.parent/'session_tools'/'fnv64')
src = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/OriginalPVVariationalCylinderNoBox_20261119_v1/initial')
f32 = lambda x: float(np.float32(x)); pold = f32(.08); pnew = f32(1/(1.4*mach*mach)); r = pnew/pold
fnv = lambda p, skip: int(subprocess.run([FNV, str(p), str(skip)], capture_output=True, text=True, check=True).stdout.split()[0])
b = np.fromfile(src/'cylmat.000002.dat', np.uint8); n = int(b[8:12].view('<i4')[0]); assert (len(b)-64-52) == n*696
assert int(b[56:64].view('<u8')[0]) == fnv(src/'cylmat.000002.dat', 64)
rec = b[64:64+n*696].reshape(n, 696)
for off in (472, 672, 552):
    v = rec[:, off:off+8].copy().view('<f8')[:, 0]*r; rec[:, off:off+8] = v.astype('<f8').view(np.uint8).reshape(n, 8)
rec[:, 116:120] = rec[:, 672:680].copy().view('<f8')[:, 0].astype('<f4').view(np.uint8).reshape(n, 4)   # ie must equal (float) of the thermal energy U (checked by the reader)
for off, fac in ((108, r), (112, r), (124, r**.5)):
    v = rec[:, off:off+4].copy().view('<f4')[:, 0].astype(float)*fac; rec[:, off:off+4] = v.astype('<f4').view(np.uint8).reshape(n, 4)
# gauge of the power weights: the host sets the inlet / exterior weight to 0.16 h^2 (P/2.5)^0.2 at t = 0 (material_boundary.inc);
# a common shift of all weights leaves the cells unchanged, so every cell weight (f8 at 576) is shifted by the same amount
hh = 20./800; dW = .16*hh*hh*((pnew/2.5)**.2-(pold/2.5)**.2)
v = rec[:, 576:584].copy().view('<f8')[:, 0]+dW; rec[:, 576:584] = v.astype('<f8').view(np.uint8).reshape(n, 8)
b.tofile(out/'cylmat.000002.dat')
h = fnv(out/'cylmat.000002.dat', 64); b[56:64] = np.array([h], '<u8').view(np.uint8); b.tofile(out/'cylmat.000002.dat')
e = (src/'cylmat.000002.dat.exterior').read_bytes(); head = e[:8+struct.calcsize('=IQd')]; body = np.frombuffer(e[len(head):], dtype=np.dtype([('id', '<i8'), ('d', '<f8', 11)])).copy()
assert np.allclose(body['d'][:, 8], pold*body['d'][:, 7]/(f32(1.4)-1), rtol=1e-6), body['d'][0]
body['d'][:, 8] *= r; body['d'][:, 10] += dW; ext = head+body.tobytes(); (out/'cylmat.000002.dat.exterior').write_bytes(ext)
s = (src/'cylmat.000002.dat.stream').read_bytes(); st = list(struct.unpack('=ddqQQii9dQ', s[8:]))
print('stream', s[:8], 'state hash ok', st[3] == fnv(src/'cylmat.000002.dat', 0), 'pressure', st[10])
(out/'ext.tmp').write_bytes(ext); st[3] = fnv(out/'cylmat.000002.dat', 0); st[4] = fnv(out/'ext.tmp', 0); (out/'ext.tmp').unlink(); st[10] = pnew; st[1] += dW
(out/'cylmat.000002.dat.stream').write_bytes(s[:8]+struct.pack('=ddqQQii9dQ', *st))
p = (src/'params.dat').read_text(); import re
p, k = re.subn(r'(?m)^(define CYL pressure\s*=\s*)\S+', lambda m: m[1]+repr(pnew), p); assert k == 1; (out/'params.dat').write_text(p)
print('wrote', out, 'cells', n, 'pressure', pnew, 'ratio', r)
