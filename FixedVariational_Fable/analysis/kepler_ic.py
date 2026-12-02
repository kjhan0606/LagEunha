#!/usr/bin/env python3
"""Kepler disc initial condition for the dynamic variational runner (periodic 6x6 box, centre (3,3)).

  kepler_ic.py <out dir> [--rmin 0.19] [--rin 0.2578] [--rout 2.55] [--rkeep 2.60] [--pad 0.03125]

Source: the t=0 state of the Riemann Kepler study (KeplerRiemann20piRun_20261120_v1/core_spacing_comparison/
initial: Hopkins 2015 Eq. 34 surface density with floor 0.01, uniform P = 1e-6, softened Kepler rotation,
generator spacing 0.0155 outside the refined centre).

Three sets, told apart by particle id (GFS_VAR_PRESCRIBED_ORBIT_ID / _STATIC_ID of the runner):
  evolved   rin <= R <= rout                     ids 0 .. Ne-1
  orbit     rmin <= R < rin, rout < R <= rkeep   ids Ne .. Ne+No-1   exact circular orbit, state unchanged
  static    padding lattice (spacing --pad) in the central hole and outside rkeep, at rest
The refined centre (R < rmin) and the irregular outermost cells (R > rkeep) of the source are dropped: they
are not evolved here, and the padding keeps every cell of the periodic tessellation small.
Every source cell keeps its mass and velocity; volumes are the Voronoi areas of the final generator set
(weights zero) and U = P V/(gamma-1) keeps the pressure uniform.
"""
import argparse, ctypes, json, struct, subprocess
from pathlib import Path
import numpy as np
from scipy.spatial import Voronoi

R = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research')
SRC = R/'KeplerRiemann20piRun_20261120_v1/core_spacing_comparison/initial'
REC = 696
L = 6.0
MAGIC = 0x574754494e455231


def fnv64(data, work):
    c = work/'fnv.c'
    c.write_text('#include <stdint.h>\n#include <stddef.h>\nuint64_t hash(const unsigned char*p,size_t n)'
                 '{uint64_t h=14695981039346656037ULL;while(n--){h^=*p++;h*=1099511628211ULL;}return h;}\n')
    subprocess.run(['cc', '-shared', '-fPIC', '-O2', str(c), '-o', str(work/'fnv.so')], check=True)
    lib = ctypes.CDLL(str(work/'fnv.so'))
    lib.hash.argtypes = [ctypes.c_char_p, ctypes.c_size_t]
    lib.hash.restype = ctypes.c_uint64
    return lib.hash(data, len(data))


def areas(xy):
    n = len(xy)
    tiles = [xy + (i*L, j*L) for i in (0, -1, 1) for j in (0, -1, 1)]
    v = Voronoi(np.vstack(tiles))
    out = np.empty(n)
    for i in range(n):
        region = v.regions[v.point_region[i]]
        assert -1 not in region and len(region) >= 3
        p = v.vertices[region]
        c = p.mean(axis=0)
        p = p[np.argsort(np.arctan2(p[:, 1]-c[1], p[:, 0]-c[0]))]
        out[i] = .5*abs(np.dot(p[:, 0], np.roll(p[:, 1], -1))-np.dot(p[:, 1], np.roll(p[:, 0], -1)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out', type=Path)
    ap.add_argument('--rmin', type=float, default=0.19)
    ap.add_argument('--rin', type=float, default=0.2578)
    ap.add_argument('--rout', type=float, default=2.55)
    ap.add_argument('--rkeep', type=float, default=2.60)
    ap.add_argument('--pad', type=float, default=0.03125)
    ap.add_argument('--gap', type=float, default=0.02)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    f = np.load(SRC/'physical_initial_fields.npz')
    raw = (SRC/'khout.000001.dat').read_bytes()
    head = struct.unpack('<iIQIIQQQIIQ', raw[:64])
    n0 = head[2]
    assert head[3] == REC and len(raw) == 64+n0*REC+52
    footer = raw[64+n0*REC:]
    rad = np.hypot(f['xy'][:, 0]-3, f['xy'][:, 1]-3)
    ev = (rad >= a.rin) & (rad <= a.rout)
    orb = ((rad >= a.rmin) & (rad < a.rin)) | ((rad > a.rout) & (rad <= a.rkeep))
    k = int(round(L/a.pad))
    assert abs(k*a.pad-L) < 1e-12
    gx, gy = np.meshgrid((np.arange(k)+.5)*a.pad, (np.arange(k)+.5)*a.pad)
    pad = np.c_[gx.ravel(), gy.ravel()]
    pr = np.hypot(pad[:, 0]-3, pad[:, 1]-3)
    pad = pad[(pr < a.rmin-a.gap) | (pr > a.rkeep+a.gap)]
    P0 = float(f['P'][0])
    assert np.all(f['P'] == P0)
    gamma = float(np.float32(1.666667))
    xy = np.vstack([f['xy'][ev], f['xy'][orb], pad])
    vel = np.vstack([f['velocity'][ev], f['velocity'][orb], np.zeros_like(pad)])
    ne, no, ns = int(ev.sum()), int(orb.sum()), len(pad)
    n = ne+no+ns
    V = areas(xy)
    m = np.r_[f['m'][ev], f['m'][orb], 0.01*V[ne+no:]]
    P = np.full(n, P0)
    U = P*V/(gamma-1)
    rho = m/V
    rec = np.zeros((n, REC), dtype='u1')

    def put(offset, values, dtype='<f8'):
        np.ndarray((n,), dtype=dtype, buffer=rec, offset=offset, strides=(REC,))[:] = values
    put(8, np.arange(n, dtype='u8'), '<u8')
    for off, val in ((24, xy[:, 0]), (32, xy[:, 1]), (48, m), (56, vel[:, 0]), (64, vel[:, 1]), (592, rho), (672, U), (688, V)):
        put(off, val)
    put(600, MAGIC, '<u8')
    for off, val in ((104, rho), (108, P), (112, P), (116, U), (124, np.sqrt(gamma*P/rho)), (132, V)):
        put(off, val, '<f4')
    body = rec.tobytes()+footer
    # GfsWeightSnapshotHeader: magic, version, count, record bytes, prefix bytes, features, layout tag,
    # body bytes, header bytes, endian tag, FNV-64 of records + footer
    header = struct.pack('<iIQIIQQQIIQ', head[0], head[1], n, head[3], head[4], head[5], head[6], n*REC,
                         head[8], head[9], fnv64(body, a.out))
    (a.out/'khout.000001.dat').write_bytes(header+body)
    change = np.abs(V[:ne]/f['V'][ev]-1)
    info = dict(cells=n, evolved=ne, orbit=no, static=ns, orbit_id=ne, static_id=ne+no,
                rmin=a.rmin, rin=a.rin, rout=a.rout, rkeep=a.rkeep, pad=a.pad, gap=a.gap, pressure=P0, gamma=gamma,
                max_volume_change_evolved=float(change.max()), mass_evolved=float(m[:ne].sum()),
                h=[float(np.sqrt(V.min())), float(np.sqrt(V.max()))], source=str(SRC),
                time=struct.unpack('<d', footer[:8])[0])
    (a.out/'ic.json').write_text(json.dumps(info, indent=1)+'\n')
    np.savez(a.out/'fields.npz', xy=xy, m=m, V=V, U=U, velocity=vel, kind=np.r_[np.zeros(ne, 'i1'), np.ones(no, 'i1'), 2*np.ones(ns, 'i1')])
    print(json.dumps(info))


if __name__ == '__main__':
    main()
