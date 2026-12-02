#!/usr/bin/env python3
"""Athena++ Lecoanet KH runs (runs/athena_lec.sh -> external/athena_runs/A<nx>_d<drho>): dye entropy history and
L2(c - c_ref) of cell averages, computed the same way as for the Laguerre runs (lecoanet_series.l2_cell).

Athena++ kh.cpp iprob=4 uses x' = x - 1/2 in [-1/2, 1/2), z' = z - 1 in [-1, 1); cell (i, j) covers
x in [i/nx, (i+1)/nx), z in [2j/nz, 2(j+1)/nz) of the reference grid. c_ref of a cell is the rho-weighted mean of the
reference nodes inside it (nodes at k dx), as for the Laguerre cells."""
import glob, os, re
from pathlib import Path
import numpy as np, h5py

REF = Path(__file__).resolve().parent.parent/'reference'/'lecoanet2016'


def history(d):
    h = np.loadtxt(os.path.join(d, 'lec.hst'))
    return h[:, 0], h[:, 11]                                       # time, tot-S (Lecoanet eq. 5)


def _vtk_block(f):
    raw = open(f, 'rb').read(); hdr_end = raw.index(b'CELL_DATA')
    head = raw[:hdr_end].decode('latin1')
    t = float(re.search(r'time=([0-9.eE+-]+)', head).group(1))
    dims = [int(v) for v in re.search(r'DIMENSIONS (\d+) (\d+) (\d+)', head).group(1, 2, 3)]
    def coords(tag, n):
        i = raw.index(tag.encode()); j = raw.index(b'\n', i)+1
        return np.frombuffer(raw[j:j+4*n], '>f4').astype(float)
    X = coords('X_COORDINATES', dims[0]); Y = coords('Y_COORDINATES', dims[1])
    nc = (dims[0]-1)*(dims[1]-1); out = {}
    for name, ncomp in (('rho', 1), ('press', 1), ('vel', 3), ('r0', 1)):
        key = ('VECTORS %s float' if ncomp == 3 else 'SCALARS %s float') % name
        i = raw.index(key.encode(), hdr_end); j = raw.index(b'\n', i)+1
        if ncomp == 1:
            j = raw.index(b'\n', j)+1                             # LOOKUP_TABLE line
        out[name] = np.frombuffer(raw[j:j+4*nc*ncomp], '>f4').astype(float).reshape(dims[1]-1, dims[0]-1, *([3] if ncomp == 3 else []))
    return t, X, Y, out


def snapshot(d, t):
    """Assemble the full grid at output time t (vtk dt = 0.25): returns rho, c as [z, x] arrays in our coordinates."""
    k = int(round(t/0.25)); fs = sorted(glob.glob(os.path.join(d, 'lec.block*.out2.%05d.vtk' % k)))
    blocks = [_vtk_block(f) for f in fs]
    x0 = min(b[1][0] for b in blocks); y0 = min(b[2][0] for b in blocks)
    dx = blocks[0][1][1]-blocks[0][1][0]; dy = blocks[0][2][1]-blocks[0][2][0]
    nx = int(round(1.0/dx)); ny = int(round(2.0/dy)); rho = np.empty((ny, nx)); c = np.empty((ny, nx))
    for tb, X, Y, o in blocks:
        i = int(round((X[0]-x0)/dx)); j = int(round((Y[0]-y0)/dy)); a, b = o['rho'].shape
        rho[j:j+a, i:i+b] = o['rho']; c[j:j+a, i:i+b] = o['r0']
    return blocks[0][0], rho, c


def l2(d, drho, t):
    tt, rho, c = snapshot(d, t); ny, nx = c.shape
    name = ('5_2048_1_%d' if drho == 0 else '5_4096_2_%d') % t; s = 1 if drho == 0 else 2
    with h5py.File(REF/(name+'.h5'), 'r') as h:
        cr = h['tasks/c'][0][::s, ::s]; rr = h['tasks/rho'][0][::s, ::s]          # [x, z] nodes
    mx, mz = cr.shape[0]//nx, cr.shape[1]//ny
    num = (rr*cr).reshape(nx, mx, ny, mz).sum(axis=(1, 3)); den = rr.reshape(nx, mx, ny, mz).sum(axis=(1, 3))
    cref = (num/den).T
    S = float(np.sum(rho*np.where(c > 0, -c*np.log(np.clip(c, 1e-300, 1)), 0.0))/(nx*ny)*2.0)
    return tt, float(np.sqrt(np.sum((c-cref)**2)*(1.0/nx)*(2.0/ny))), S
