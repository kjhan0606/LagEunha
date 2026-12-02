#!/usr/bin/env python3
"""3D sound wave for a convergence test (LAG3DV1), periodic unit cube, cubic lattice, gamma = 5/3.

  soundwave3d_ic.py <out dir> --n 32 [--amp 1e-4]

rho0 = 1, P0 = 1/gamma (sound speed 1). Plane wave along (1,1,1) with wavelength 1/sqrt(3):
  delta = amp sin(2 pi (x + y + z)),  rho = 1 + delta,  P = P0 (1 + gamma delta),  v = delta (1,1,1)/sqrt(3).
Cell masses and energies use the exact cell average of delta. After one period T = 1/sqrt(3) the linear wave is back
at its initial state; the score is mean |rho_i(T) - rho_i(0)| / amp over the particles (soundwave3d_score.py)."""
import argparse, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
import lag3d_io
ap = argparse.ArgumentParser(); ap.add_argument('out', type=Path); ap.add_argument('--n', type=int, default=32); ap.add_argument('--amp', type=float, default=1e-4)
a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=False); n = a.n; h = 1/n; g = 5/3; q = (np.arange(n)+.5)*h
z, y, x = (c.ravel() for c in np.meshgrid(q, q, q, indexing='ij'))
avg = (np.sin(np.pi*h)/(np.pi*h))**3; d = a.amp*np.sin(2*np.pi*(x+y+z)); db = d*avg
rho = 1+db; P = (1+g*db)/g; k = 1/np.sqrt(3)
data = dict(x=x, y=y, z=z, vx=d*k, vy=d*k, vz=d*k, mass=rho*h**3, u=P/((g-1)*rho), rho=rho, vol=np.full(x.shape, h**3), id=np.arange(len(x), dtype='i8'))
lag3d_io.write_l3d(str(a.out/'ic.l3d'), data, time=0., gamma=g, box=(0, 1, 0, 1, 0, 1), periodic=(1, 1, 1), G=0., softening=0.)
print(json.dumps(dict(n=n, amp=a.amp, period=k)))
