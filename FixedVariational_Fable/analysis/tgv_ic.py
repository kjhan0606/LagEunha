#!/usr/bin/env python3
"""3D Taylor-Green vortex initial condition (LAG3DV1), periodic cube (0, 2 pi)^3, cell-centred cubic lattice.

  tgv_ic.py <out dir> [--n 64] [--mach 0.1] [--gamma 1.4]

rho0 = 1, V0 = 1, uniform density (equal masses), sound speed c0 = V0/mach, p0 = rho0 c0^2/gamma,
  vx =  V0 sin x cos y cos z,   vy = -V0 cos x sin y cos z,   vz = 0,
  p  = p0 + rho0 V0^2/16 (cos 2x + cos 2y)(cos 2z + 2),        u = p/((gamma-1) rho0).
Times are in units of L/V0 with L = 1 (box 2 pi L)."""
import argparse, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
import lag3d_io
ap = argparse.ArgumentParser(); ap.add_argument('out', type=Path); ap.add_argument('--n', type=int, default=64)
ap.add_argument('--mach', type=float, default=.1); ap.add_argument('--gamma', type=float, default=1.4)
a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=False)
n, L = a.n, 2*np.pi; h = L/n; g = (np.arange(n)+.5)*h
z, y, x = (q.ravel() for q in np.meshgrid(g, g, g, indexing='ij'))
p0 = 1/(a.gamma*a.mach**2); p = p0+(np.cos(2*x)+np.cos(2*y))*(np.cos(2*z)+2)/16
d = dict(x=x, y=y, z=z, vx=np.sin(x)*np.cos(y)*np.cos(z), vy=-np.cos(x)*np.sin(y)*np.cos(z), vz=np.zeros_like(x),
         mass=np.full(x.shape, h**3), u=p/(a.gamma-1), rho=np.ones_like(x), vol=np.full(x.shape, h**3), id=np.arange(len(x), dtype='i8'))
lag3d_io.write_l3d(str(a.out/'ic.l3d'), d, time=0., gamma=a.gamma, box=(0, L, 0, L, 0, L), periodic=(1, 1, 1), G=0., softening=0.)
ke = float(.5*(d['mass']*(d['vx']**2+d['vy']**2)).sum())
info = dict(n=n, cells=len(x), mach=a.mach, gamma=a.gamma, p0=p0, mass=float(d['mass'].sum()), kinetic=ke,
            kinetic_per_mass=ke/float(d['mass'].sum()), thermal=float((d['mass']*d['u']).sum()))
(a.out/'ic.json').write_text(json.dumps(info, indent=1)+'\n'); print(json.dumps(info))
