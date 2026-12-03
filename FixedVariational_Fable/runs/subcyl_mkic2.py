#!/usr/bin/env python3
"""Subsonic cylinder IC on an archived fixed-solid layout (n = 200 or 800 generators along x, box 20 x 4, cylinder (2.5, 2),
R = 0.5): the recipe of the main tree's cylinder_stationary_wall_20261109_v1/prepare_fixed_ic.py with another pressure.
Copies the archived positions and first checkpoint, rewrites the exterior samples and the stream record with the new
pressure and lets the main-tree host (mode "params.dat 1") initialise mass and thermal energy.

  subcyl_mkic2.py <n> <mach> <out_dir>"""
import json, os, re, shutil, struct, subprocess, sys
from pathlib import Path
import numpy as np
n, mach, out = int(sys.argv[1]), float(sys.argv[2]), Path(sys.argv[3]).resolve(); ny = n//5; h = 20/n
D = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1')
T = D/'cylinder_stationary_wall_20261109_v1'; src = T/('initial200_v3' if n == 200 else 'initial%d' % n)
out.mkdir(parents=True, exist_ok=True)
(out/'OWNER.txt').write_text('project: LagForce FixedVariational_Fable_20261125_v1\npurpose: subsonic cylinder IC\nDO_NOT_CANCEL\n')
f32 = lambda x: struct.unpack('=f', struct.pack('=f', x))[0]
gamma = f32(1.4); pressure = f32(1/(1.4*mach*mach))
for f in ('input_positions_and_original_states.bin', 'cylmat.000001.dat'): shutil.copyfile(src/f, out/f)
a = np.fromfile(out/'input_positions_and_original_states.bin').reshape(-1, 9); W = float(a[0, 7])
ext = b'GFSOPEN1'+struct.pack('=IQd', 2, 4*ny, 0.)
for col in range(4):
    for j in range(ny): ext += struct.pack('=q11d', -20000000-col*ny-j, 0., 20+(col+.5)*h, (j+.5)*h, 0., 1., 0., 0., h*h, pressure*h*h/(gamma-1), h*h, W)
old = (src/'cylmat.000001.dat.exterior').read_bytes(); assert len(old) == len(ext), (len(old), len(ext))
(out/'cylmat.000001.dat.exterior').write_bytes(ext)
def fnv(blob):
    v = 14695981039346656037
    for b in blob: v = ((v ^ b)*1099511628211) & 0xffffffffffffffff
    return v
s = (src/'cylmat.000001.dat.stream').read_bytes(); rec = list(struct.unpack('=ddqQQii9dQ', s[8:]))
assert rec[5] == n and abs(rec[10]-f32(.08)) < 1e-12, rec          # config = gamma, rho, v, pressure, ...
rec[4] = fnv(ext); rec[10] = pressure
(out/'cylmat.000001.dat.stream').write_bytes(s[:8]+struct.pack('=ddqQQii9dQ', *rec))
p = (src/'params.dat').read_text(); p, k = re.subn(r'(?m)^(define CYL pressure\s*=\s*)\S+', lambda m: m[1]+repr(pressure), p); assert k == 1
p = p.replace('define GAS gpu_enabled    = 1', 'define GAS gpu_enabled    = '+os.environ.get('SUBCYL_GPU', '1')); (out/'params.dat').write_text(p)
env = {k: v for k, v in os.environ.items() if not k.startswith(('GFS_', 'EUNHA_', 'LD_PRELOAD'))}
env.update(json.load(open(D.parent/'material_finite_slack_20261107_v1/native_runtime_paths.json'))); env.pop('I_MPI_PMI_LIBRARY', None)
env.update(I_MPI_PIN='0', I_MPI_FABRICS='shm', KMP_AFFINITY='disabled', MKL_NUM_THREADS='1')
env.update({k: str(v) for k, v in json.load(open(src/'environment.json')).items() if k.startswith(('GFS', 'EUNHA', 'HYDRO'))})
env.update(OMP_NUM_THREADS='2', OMP_STACKSIZE='256M'); env.pop('OMP_PLACES', None); env.pop('OMP_PROC_BIND', None)
r = subprocess.run([os.environ.get('SUBCYL_EXE', str(T/'native/native.exe')), 'params.dat', '1'], cwd=out, env=env, capture_output=True, text=True, timeout=3000)
(out/'log').write_text(r.stdout+r.stderr); print('rc', r.returncode, 'pressure', pressure, 'W', W); print((r.stdout+r.stderr)[-400:])
