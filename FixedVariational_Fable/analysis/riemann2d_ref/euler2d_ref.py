#!/usr/bin/env python3
"""Eulerian reference solver for the 2D Riemann problem of gas dynamics.

Equations : 2D compressible Euler, ideal gas, p = (gamma - 1) rho e.
Grid      : uniform Cartesian, n x n cells on [0,1]^2, cell centres (i + 1/2)/n.
Scheme    : finite volume, second order, UNSPLIT.
            - piecewise-linear (MUSCL) reconstruction of the PRIMITIVE variables
              (rho, u, v, p) with a TVD limiter (van Leer harmonic by default,
              minmod optional),
            - HLLC flux with Einfeldt/Batten wave-speed bounds
              S_L = min(u_L - c_L, u_roe - c_roe), S_R = max(u_R + c_R, u_roe + c_roe),
            - SSP-RK2 (Heun) in time; x and y fluxes are added in the same stage,
            - dt = CFL * dx / max(max(|u| + c), max(|v| + c)), CFL = 0.4,
            - zero-gradient (outflow) boundaries: two ghost layers copied from
              the edge cell.
            No density or pressure floors: the run aborts if rho <= 0 or p <= 0.

Initial data: four constant states split at (0.5, 0.5); quadrant numbering
            1 = upper right, 2 = upper left, 3 = lower left, 4 = lower right;
            each state is (rho, u, v, p).  Values: Lax & Liu (1998, SIAM J. Sci.
            Comput. 19, 319) as tabulated by Liska & Wendroff (2003).
            Extra test problems 'sod' (uniform in y) and 'sody' (uniform in x).

Output npz: x, y   1D cell-centre coordinates (length n)
            rho, u, v, p   2D arrays, INDEX ORDER [iy, ix]  (rho[j, i] is the
                           cell at x[i], y[j]; row = y, column = x)
            time, n, config, gamma, plus cfl, limiter, nsteps, wall_seconds.

Usage     : euler2d_ref.py --config 3|4|6|12 --n 800 --tend 0.3 --gamma 1.4 --out f.npz
numpy only.
"""
import argparse
import sys
import time

import numpy as np

NG = 2

# quadrant order in each tuple: (Q1 upper right, Q2 upper left, Q3 lower left, Q4 lower right)
CONFIGS = {
    3: dict(tend=0.3, q=((1.5, 0.0, 0.0, 1.5),
                         (0.5323, 1.206, 0.0, 0.3),
                         (0.138, 1.206, 1.206, 0.029),
                         (0.5323, 0.0, 1.206, 0.3))),
    4: dict(tend=0.25, q=((1.1, 0.0, 0.0, 1.1),
                          (0.5065, 0.8939, 0.0, 0.35),
                          (1.1, 0.8939, 0.8939, 1.1),
                          (0.5065, 0.0, 0.8939, 0.35))),
    6: dict(tend=0.3, q=((1.0, 0.75, -0.5, 1.0),
                         (2.0, 0.75, 0.5, 1.0),
                         (1.0, -0.75, 0.5, 1.0),
                         (3.0, -0.75, -0.5, 1.0))),
    12: dict(tend=0.25, q=((0.5313, 0.0, 0.0, 0.4),
                           (1.0, 0.7276, 0.0, 1.0),
                           (0.8, 0.0, 0.0, 1.0),
                           (1.0, 0.0, 0.7276, 1.0))),
}
SOD_TEND = 0.2


def initial_state(config, n):
    """Return x (n,) and primitives W (4, n, n) = [rho, u, v, p], index [iy, ix]."""
    x = (np.arange(n) + 0.5) / n
    X, Y = np.meshgrid(x, x)
    W = np.empty((4, n, n))
    if config in ('sod', 'sody'):
        left = (X if config == 'sod' else Y) < 0.5
        W[0] = np.where(left, 1.0, 0.125)
        W[1] = 0.0
        W[2] = 0.0
        W[3] = np.where(left, 1.0, 0.1)
    else:
        q1, q2, q3, q4 = CONFIGS[int(config)]['q']
        right = X > 0.5
        up = Y > 0.5
        for k in range(4):
            W[k] = np.where(up, np.where(right, q1[k], q2[k]),
                            np.where(right, q4[k], q3[k]))
    return x, W


def prim_to_cons(W, g):
    U = np.empty_like(W)
    U[0] = W[0]
    U[1] = W[0] * W[1]
    U[2] = W[0] * W[2]
    U[3] = W[3] / (g - 1.0) + 0.5 * W[0] * (W[1] * W[1] + W[2] * W[2])
    return U


def cons_to_prim(U, g):
    W = np.empty_like(U)
    W[0] = U[0]
    W[1] = U[1] / U[0]
    W[2] = U[2] / U[0]
    W[3] = (g - 1.0) * (U[3] - 0.5 * (U[1] * W[1] + U[2] * W[2]))
    return W


def slope_vanleer(dm, dp):
    prod = dm * dp
    pos = prod > 0.0
    return np.where(pos, 2.0 * prod / np.where(pos, dm + dp, 1.0), 0.0)


def slope_minmod(dm, dp):
    return 0.5 * (np.sign(dm) + np.sign(dp)) * np.minimum(np.abs(dm), np.abs(dp))


LIMITERS = {'vanleer': slope_vanleer, 'minmod': slope_minmod}


def hllc(QL, QR, g):
    """HLLC flux.  Q = [rho, un, ut, p]; returns [mass, normal mom, tangential mom, energy]."""
    rl, ul, tl, pl = QL
    rr, ur, tr, pr = QR
    gm1 = g - 1.0
    El = pl / gm1 + 0.5 * rl * (ul * ul + tl * tl)
    Er = pr / gm1 + 0.5 * rr * (ur * ur + tr * tr)
    cl = np.sqrt(g * pl / rl)
    cr = np.sqrt(g * pr / rr)
    sl = np.sqrt(rl)
    sr = np.sqrt(rr)
    isum = 1.0 / (sl + sr)
    uo = (sl * ul + sr * ur) * isum
    to = (sl * tl + sr * tr) * isum
    Ho = (sl * (El + pl) / rl + sr * (Er + pr) / rr) * isum
    co = np.sqrt(gm1 * (Ho - 0.5 * (uo * uo + to * to)))
    SL = np.minimum(ul - cl, uo - co)
    SR = np.maximum(ur + cr, uo + co)
    ml = rl * (SL - ul)
    mr = rr * (SR - ur)
    SM = (pr - pl + ml * ul - mr * ur) / (ml - mr)

    left = SM >= 0.0
    rk = np.where(left, rl, rr)
    uk = np.where(left, ul, ur)
    tk = np.where(left, tl, tr)
    pk = np.where(left, pl, pr)
    Ek = np.where(left, El, Er)
    Sk = np.where(left, SL, SR)
    Sc = np.where(left, np.minimum(SL, 0.0), np.maximum(SR, 0.0))

    dsu = Sk - uk
    rs = rk * dsu / (Sk - SM)
    Es = rs * (Ek / rk + (SM - uk) * (SM + pk / (rk * dsu)))

    F = np.empty((4,) + rl.shape)
    mk = rk * uk
    F[0] = mk + Sc * (rs - rk)
    F[1] = mk * uk + pk + Sc * (rs * SM - mk)
    F[2] = mk * tk + Sc * (rs * tk - rk * tk)
    F[3] = uk * (Ek + pk) + Sc * (Es - Ek)
    return F


def sweep_flux(Q, g, limiter):
    """Q (4, M, N): primitives [rho, un, ut, p], sweep along the last axis, which
    carries NG = 2 ghost cells on each side.  Returns the fluxes (4, M, N - 3) at
    the interfaces 1|2 ... N-3|N-2, i.e. all faces of the N - 4 interior cells."""
    d = Q[:, :, 1:] - Q[:, :, :-1]
    s = limiter(d[:, :, :-1], d[:, :, 1:])
    QL = Q[:, :, 1:-2] + 0.5 * s[:, :, :-1]
    QR = Q[:, :, 2:-1] - 0.5 * s[:, :, 1:]
    return hllc(QL, QR, g)


def rhs(U, g, dx, limiter):
    W = cons_to_prim(U, g)
    Wg = np.pad(W, ((0, 0), (NG, NG), (NG, NG)), mode='edge')
    F = sweep_flux(Wg[:, NG:-NG, :], g, limiter)
    Qy = np.ascontiguousarray(Wg[[0, 2, 1, 3]][:, :, NG:-NG].transpose(0, 2, 1))
    G = sweep_flux(Qy, g, limiter).transpose(0, 2, 1)
    L = -(F[:, :, 1:] - F[:, :, :-1]) / dx
    dG = (G[:, 1:, :] - G[:, :-1, :]) / dx
    L[0] -= dG[0]
    L[1] -= dG[2]
    L[2] -= dG[1]
    L[3] -= dG[3]
    return L


def check_state(U, g, step, t):
    W = cons_to_prim(U, g)
    if not np.all(np.isfinite(U)) or W[0].min() <= 0.0 or W[3].min() <= 0.0:
        sys.exit('ABORT: non-physical state at step %d t=%.6f (rho_min=%g p_min=%g)'
                 % (step, t, np.nanmin(W[0]), np.nanmin(W[3])))
    return W


def run(config, n, tend, g, cfl=0.4, limiter='vanleer', report=50):
    lim = LIMITERS[limiter]
    x, W = initial_state(config, n)
    dx = 1.0 / n
    U = prim_to_cons(W, g)
    mass0 = U[0].sum() * dx * dx
    t = 0.0
    step = 0
    t0 = time.time()
    while t < tend * (1.0 - 1e-14):
        c = np.sqrt(g * W[3] / W[0])
        smax = max((np.abs(W[1]) + c).max(), (np.abs(W[2]) + c).max())
        dt = min(cfl * dx / smax, tend - t)
        U1 = U + dt * rhs(U, g, dx, lim)
        check_state(U1, g, step, t)
        U = 0.5 * U + 0.5 * (U1 + dt * rhs(U1, g, dx, lim))
        t += dt
        step += 1
        W = check_state(U, g, step, t)
        if step % report == 0:
            print('step %6d  t=%.6f  dt=%.3e  rho=[%.5f, %.5f]  p_min=%.5f  mass=%.8f  wall=%.1fs'
                  % (step, t, dt, W[0].min(), W[0].max(), W[3].min(),
                     U[0].sum() * dx * dx, time.time() - t0), flush=True)
    wall = time.time() - t0
    print('done: config=%s n=%d steps=%d t=%.6f rho=[%.6f, %.6f] p=[%.6f, %.6f] '
          'mass0=%.8f mass=%.8f wall=%.1fs'
          % (config, n, step, t, W[0].min(), W[0].max(), W[3].min(), W[3].max(),
             mass0, U[0].sum() * dx * dx, wall), flush=True)
    return x, W, t, step, wall


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--config', required=True, choices=['3', '4', '6', '12', 'sod', 'sody'])
    ap.add_argument('--n', type=int, default=800)
    ap.add_argument('--tend', type=float, default=None,
                    help='end time (default: the standard end time of the configuration)')
    ap.add_argument('--gamma', type=float, default=1.4)
    ap.add_argument('--cfl', type=float, default=0.4)
    ap.add_argument('--limiter', default='vanleer', choices=sorted(LIMITERS))
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    tend = a.tend
    if tend is None:
        tend = SOD_TEND if a.config.startswith('sod') else CONFIGS[int(a.config)]['tend']
    print('euler2d_ref: config=%s n=%d tend=%g gamma=%g cfl=%g limiter=%s'
          % (a.config, a.n, tend, a.gamma, a.cfl, a.limiter), flush=True)
    x, W, t, nsteps, wall = run(a.config, a.n, tend, a.gamma, a.cfl, a.limiter)
    np.savez_compressed(a.out, x=x, y=x.copy(), rho=W[0], u=W[1], v=W[2], p=W[3],
                        time=t, n=a.n, config=a.config, gamma=a.gamma, cfl=a.cfl,
                        limiter=a.limiter, nsteps=nsteps, wall_seconds=wall)
    print('wrote', a.out, flush=True)


if __name__ == '__main__':
    main()
