#!/usr/bin/env python3
"""Initial conditions on a regular lattice for the 2D runners (dynamic variational and dynamic Riemann), periodic box.

  ic2d.py yee <out dir> --n 128 [--beta 5] [--gamma 1.6666666666666667] [--boost vx,vy]
  ic2d.py gresho <out dir> --n 128 [--boost vx,vy]
  ic2d.py riemann <out dir> --n 128 --config 3 [--box 3] [--unit] [--ramp 0.25]

The checkpoint layout is the one of the Gresho initial state (common_gresho128_20261109_v1/t0002): 64-byte header,
696-byte records, 52-byte footer (time, 12 zero bytes, Nx, Ny, Lx, Ly, 8 zero bytes). Cells are squares of side
h = 1/n with the generator at the centre; m = rho(centre) h^2, U = P h^2/(gamma-1).

yee:     isentropic vortex of Yee et al. (1999) scaled into the unit box (lengths divided by 10, velocities and
         thermodynamic state unchanged, so times are divided by 10): r = 10 |x - c|,
         T = 1 - (gamma-1) beta^2/(8 gamma pi^2) exp(1-r^2), rho = T^(1/(gamma-1)), P = rho T,
         v_theta = beta/(2 pi) r exp((1-r^2)/2). It is a steady solution for every gamma.
gresho:  Gresho vortex of the manuscript (Liska & Wendroff 2003 pressure, P0 = 5, rho = 1), optionally boosted.
riemann: Lax & Liu (1998) four-quadrant Riemann problem, gamma = 1.4. The standard unit square is the centre of a
         periodic box of side --box (quadrants split at box/2), so that the waves from the periodic seam do not reach
         the unit square before the end time; n cells per unit length. With --unit all lengths and times are
         divided by --box (the Euler equations are scale free), so that the periodic box is the unit box.
         With --ramp w the jump at the periodic seam (not the one at the centre) is replaced by a smooth blend of
         the primitive variables over the distance w on either side of the seam, weight (1 - sin(pi xi/2))/2.
"""
import argparse, json, struct, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kepler_ic import fnv64, REC, MAGIC
T = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/'
         'material_pressure_acceleration_20261107_v1/common_gresho128_20261109_v1/t0002')
# Lax & Liu configurations: quadrant -> (rho, u, v, p); UR x>c,y>c; UL x<c,y>c; LL; LR
CONFIG = {3: dict(UR=(1.5, 0, 0, 1.5), UL=(.5323, 1.206, 0, .3), LL=(.138, 1.206, 1.206, .029), LR=(.5323, 0, 1.206, .3), t=.3),
          12: dict(UR=(.5313, 0, 0, .4), UL=(1, .7276, 0, 1), LL=(.8, 0, 0, 1), LR=(1, 0, .7276, 1), t=.25)}


def write(out, nx, ny, lx, ly, rho, vx, vy, P, gamma, info):
    out.mkdir(parents=True, exist_ok=False)
    raw = (T/'khout.000001.dat').read_bytes(); head = struct.unpack('<iIQIIQQQIIQ', raw[:64]); assert head[3] == REC
    n = nx*ny; h = lx/nx; assert abs(ly/ny-h) < 1e-14
    gx, gy = np.meshgrid((np.arange(nx)+.5)*h, (np.arange(ny)+.5)*h)
    x, y = gx.ravel(), gy.ravel()
    rho, vx, vy, P = (np.broadcast_to(np.asarray(f(x, y), float), x.shape) for f in (rho, vx, vy, P))
    V = np.full(n, h*h); m = rho*V; U = P*V/(gamma-1)
    rec = np.zeros((n, REC), 'u1')

    def put(off, val, dt='<f8'):
        np.ndarray((n,), dt, rec, off, (REC,))[:] = val
    put(8, np.arange(n, dtype='u8'), '<u8'); put(600, MAGIC, '<u8')
    for off, val in ((24, x), (32, y), (48, m), (56, vx), (64, vy), (552, P), (592, rho), (672, U), (688, V)): put(off, val)
    for off, val in ((104, rho), (108, P), (112, P), (116, U), (124, np.sqrt(gamma*P/rho)), (132, V)): put(off, val, '<f4')
    footer = struct.pack('<d12xiiddd', 0., nx, ny, lx, ly, 0.); assert len(footer) == 52
    body = rec.tobytes()+footer
    header = struct.pack('<iIQIIQQQIIQ', head[0], head[1], n, head[3], head[4], head[5], head[6], n*REC, head[8], head[9], fnv64(body, out))
    (out/'khout.000001.dat').write_bytes(header+body)
    par = []
    for line in (T/'params.dat').read_text().splitlines():
        for key, val in (('define Nx ', nx), ('define Ny ', ny), ('define KH Xmax', '%.17g' % lx), ('define KH Ymax', '%.17g' % ly),
                         ('define Gamma_hydro', '%.17g' % gamma)):
            if line.startswith(key): line = line.split('=')[0]+'= %s #%s' % (val, line.partition('#')[2])
        par.append(line)
    (out/'params.dat').write_text('\n'.join(par)+'\n')
    info.update(cells=n, nx=nx, ny=ny, lx=lx, ly=ly, gamma=gamma, mass=float(m.sum()), thermal=float(U.sum()),
                kinetic=float(.5*(m*(vx*vx+vy*vy)).sum()))
    (out/'ic.json').write_text(json.dumps(info, indent=1)+'\n'); print(json.dumps(info))


def yee_state(x, y, beta, gamma, c=(.5, .5)):
    X, Y = 10*(x-c[0]), 10*(y-c[1]); r2 = X*X+Y*Y
    T_ = 1-(gamma-1)*beta*beta/(8*gamma*np.pi**2)*np.exp(1-r2); rho = T_**(1/(gamma-1)); f = beta/(2*np.pi)*np.exp(.5*(1-r2))
    return rho, -f*Y, f*X, rho*T_


def gresho_state(x, y, c=(.5, .5)):
    X, Y = x-c[0], y-c[1]; r = np.hypot(X, Y); rs = np.where(r > 0, r, 1)
    v = np.where(r < .2, 5*r, np.where(r < .4, 2-5*r, 0.))
    P = np.where(r < .2, 5+12.5*r*r, np.where(r < .4, 9+12.5*r*r-20*r+4*np.log(np.where(r > 0, r, 1)/.2), 3+4*np.log(2)))
    return np.ones_like(r), -v*Y/rs, v*X/rs, P


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('kind', choices=('yee', 'gresho', 'riemann')); ap.add_argument('out', type=Path)
    ap.add_argument('--n', type=int, default=128); ap.add_argument('--beta', type=float, default=5.)
    ap.add_argument('--gamma', type=float, default=5/3); ap.add_argument('--boost', default='0,0')
    ap.add_argument('--config', type=int, default=3); ap.add_argument('--box', type=int, default=3); ap.add_argument('--unit', action='store_true'); ap.add_argument('--ramp', type=float, default=0.)
    a = ap.parse_args(); bx, by = map(float, a.boost.split(','))
    if a.kind == 'yee':
        s = lambda k: (lambda x, y: yee_state(x, y, a.beta, a.gamma)[k]+(bx if k == 1 else by if k == 2 else 0))
        write(a.out, a.n, a.n, 1., 1., s(0), s(1), s(2), s(3), a.gamma, dict(kind='yee', beta=a.beta, boost=[bx, by]))
    elif a.kind == 'gresho':
        # the archived 128^2 state itself with the boost added to the velocities (nothing else is changed)
        assert a.n == 128; a.out.mkdir(parents=True, exist_ok=False)
        raw = (T/'khout.000001.dat').read_bytes(); head = struct.unpack('<iIQIIQQQIIQ', raw[:64]); n = head[2]
        rec = np.frombuffer(raw[64:64+n*REC], 'u1').reshape(n, REC).copy(); footer = raw[64+n*REC:]
        np.ndarray((n,), '<f8', rec, 56, (REC,))[:] += bx; np.ndarray((n,), '<f8', rec, 64, (REC,))[:] += by
        body = rec.tobytes()+footer
        (a.out/'khout.000001.dat').write_bytes(struct.pack('<iIQIIQQQIIQ', *head[:10], fnv64(body, a.out))+body)
        (a.out/'params.dat').write_bytes((T/'params.dat').read_bytes())
        (a.out/'ic.json').write_text(json.dumps(dict(kind='gresho', boost=[bx, by], source=str(T)))+'\n'); print('gresho boost', bx, by)
    else:
        q = CONFIG[a.config]; L = 1. if a.unit else float(a.box); c = L/2; sc = L/a.box

        def r(x):   # weight of the state on the upper side of the centre split
            w = a.ramp*sc; xi = np.clip(np.where(x > c, x-L, x)/w, -1, 1) if w > 0 else 0.
            return np.where(abs(np.where(x > c, x-L, x)) < w, .5*(1-np.sin(.5*np.pi*xi)), x > c) if w > 0 else (x > c)*1.

        def s(k):
            return lambda x, y: (r(x)*r(y)*q['UR'][k]+(1-r(x))*r(y)*q['UL'][k]+(1-r(x))*(1-r(y))*q['LL'][k]+r(x)*(1-r(y))*q['LR'][k])
        write(a.out, a.n*a.box, a.n*a.box, L, L, s(0), s(1), s(2), s(3), 1.4,
              dict(kind='riemann', config=a.config, box=a.box, per_unit=a.n, scale=sc, ramp=a.ramp, t_end=q['t']*sc, window=[c-.5*sc, c+.5*sc]))


if __name__ == '__main__':
    main()
