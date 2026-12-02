#!/usr/bin/env python3
"""3D shear wave for the check of the physical viscosity (LAG3DV1), periodic unit cube, cubic lattice.

  shear3d_ic.py <out dir> [--n 32] [--v0 0.01] [--gamma 1.4]

rho = 1, p = 1/gamma (sound speed 1), vx = v0 sin(2 pi y), vy = vz = 0. With kinematic viscosity nu the amplitude
decays as exp(-nu k^2 t), k = 2 pi; on the lattice the least-squares gradient is the central difference, so the
discrete rate is nu k^2 (sin(kh)/(kh))^2."""
import argparse, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
import lag3d_io
ap = argparse.ArgumentParser(); ap.add_argument('out', type=Path); ap.add_argument('--n', type=int, default=32)
ap.add_argument('--v0', type=float, default=.01); ap.add_argument('--gamma', type=float, default=1.4)
a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=False)
n = a.n; h = 1/n; g = (np.arange(n)+.5)*h
z, y, x = (q.ravel() for q in np.meshgrid(g, g, g, indexing='ij'))
d = dict(x=x, y=y, z=z, vx=a.v0*np.sin(2*np.pi*y), vy=np.zeros_like(x), vz=np.zeros_like(x), mass=np.full(x.shape, h**3),
         u=np.full(x.shape, 1/(a.gamma*(a.gamma-1))), rho=np.ones_like(x), vol=np.full(x.shape, h**3), id=np.arange(len(x), dtype='i8'))
lag3d_io.write_l3d(str(a.out/'ic.l3d'), d, time=0., gamma=a.gamma, box=(0, 1, 0, 1, 0, 1), periodic=(1, 1, 1), G=0., softening=0.)
print(json.dumps(dict(n=n, v0=a.v0, kinetic=float(.5*(d['mass']*d['vx']**2).sum()))))
