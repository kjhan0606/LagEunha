#!/usr/bin/env python3
"""Verification numbers for the reference solver (reads the npz files in this directory).

  (a) Sod tube through the 2D code against the exact solution: L1 density error
      = mean over all cells of |rho - rho_exact(x_centre)|  (domain area 1).
  (b) diagonal symmetry of configuration 3: max |rho(x,y) - rho(y,x)|.
  (c) L1 density difference n=400 vs n=800 (n=800 restricted by 2x2 block means).
  (d) global density min / max of each run.
"""
import os
import sys

import numpy as np

from exact_riemann import sample

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    f = os.path.join(HERE, name)
    return np.load(f) if os.path.exists(f) else None


def sod(name, axis):
    d = load(name)
    if d is None:
        return
    g = float(d['gamma'])
    t = float(d['time'])
    s = d['x'] if axis == 'x' else d['y']
    re, ue, pe = sample((s - 0.5) / t, 1.0, 0.0, 1.0, 0.125, 0.0, 0.1, g)
    if axis == 'x':
        rho, un, ut, p = d['rho'], d['u'], d['v'], d['p']
        ex = lambda a: a[None, :]
        spread = np.abs(rho - rho[0:1, :]).max()
    else:
        rho, un, ut, p = d['rho'], d['v'], d['u'], d['p']
        ex = lambda a: a[:, None]
        spread = np.abs(rho - rho[:, 0:1]).max()
    print('(a) %s: n=%d t=%.4f  L1(rho)=%.4e  L1(un)=%.4e  L1(p)=%.4e  Linf(rho)=%.3e'
          % (name, int(d['n']), t, np.abs(rho - ex(re)).mean(), np.abs(un - ex(ue)).mean(),
             np.abs(p - ex(pe)).mean(), np.abs(rho - ex(re)).max()))
    print('      max transverse non-uniformity of rho=%.3e  max |ut|=%.3e' % (spread, np.abs(ut).max()))


def main():
    sod('sod_n400.npz', 'x')
    sod('sody_n400.npz', 'y')
    a = load('sod_n400.npz')
    b = load('sody_n400.npz')
    if a is not None and b is not None:
        print('      x-sweep vs y-sweep Sod: max |rho_sod - rho_sody^T|=%.3e'
              % np.abs(a['rho'] - b['rho'].T).max())
    for cfg in (3, 12):
        runs = {n: load('config%d_n%d.npz' % (cfg, n)) for n in (400, 800)}
        for n, d in runs.items():
            if d is None:
                continue
            rho = d['rho']
            print('config %2d n=%d t=%.4f steps=%d wall=%.0fs' % (cfg, n, float(d['time']),
                  int(d['nsteps']), float(d['wall_seconds'])))
            print('   (d) rho min=%.6f max=%.6f   p min=%.6f max=%.6f   mean rho=%.8f'
                  % (rho.min(), rho.max(), d['p'].min(), d['p'].max(), rho.mean()))
            print('   (b) diagonal symmetry: max|rho - rho^T|=%.3e  max|u - v^T|=%.3e  max|p - p^T|=%.3e'
                  % (np.abs(rho - rho.T).max(), np.abs(d['u'] - d['v'].T).max(),
                     np.abs(d['p'] - d['p'].T).max()))
        if runs[400] is not None and runs[800] is not None:
            for key in ('rho', 'p'):
                c = runs[400][key]
                f = runs[800][key]
                fr = f.reshape(400, 2, 400, 2).mean(axis=(1, 3))
                diff = np.abs(c - fr)
                print('   (c) %s: L1(n400 - blockmean(n800))=%.4e  (relative to mean %.4e)  Linf=%.3e'
                      % (key, diff.mean(), diff.mean() / fr.mean(), diff.max()))


if __name__ == '__main__':
    sys.exit(main())
