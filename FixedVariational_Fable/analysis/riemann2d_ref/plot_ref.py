#!/usr/bin/env python3
"""Density map with 30 contour lines for one reference run.

Usage: plot_ref.py config3_n800.npz [out.png]
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def main():
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else src.replace('.npz', '_density.png')
    d = np.load(src)
    x, y, rho = d['x'], d['y'], d['rho']
    lo, hi = float(rho.min()), float(rho.max())
    levels = np.linspace(lo, hi, 32)[1:-1]
    fig, ax = plt.subplots(figsize=(8.6, 7.6), dpi=150)
    im = ax.imshow(rho, origin='lower', extent=(0, 1, 0, 1), cmap='Blues', vmin=lo, vmax=hi,
                   interpolation='nearest')
    ax.contour(x, y, rho, levels=levels, colors='k', linewidths=0.35)
    ax.set_aspect('equal')
    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.set_title('2D Riemann configuration %s: density, t = %.2f, %d x %d cells\n'
                 '%d contours from %.3f to %.3f (MUSCL-%s + HLLC + SSP-RK2)'
                 % (str(d['config']), float(d['time']), int(d['n']), int(d['n']),
                    len(levels), levels[0], levels[-1], str(d['limiter'])), fontsize=10)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label('density')
    fig.tight_layout()
    fig.savefig(out)
    print('wrote', out)


if __name__ == '__main__':
    main()
