#!/usr/bin/env python3
"""Galilean invariance: a boosted periodic run against the unboosted run, cell by cell (same ids).

  boost_compare.py <boosted checkpoint> <unboosted checkpoint> <vx,vy> [box]
Positions of the boosted run are shifted back by boost*t (periodic), velocities by the boost."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); import kepler_score as ks
b, u = ks.state(sys.argv[1]), ks.state(sys.argv[2]); bx, by = map(float, sys.argv[3].split(',')); L = float(sys.argv[4]) if len(sys.argv) > 4 else 1.
tb, tu = ks.stamp(sys.argv[1]), ks.stamp(sys.argv[2]); assert abs(tb-tu) < 1e-9, (tb, tu)
b, u = b[np.argsort(b[:, 12])], u[np.argsort(u[:, 12])]; assert np.array_equal(b[:, 12], u[:, 12])
w = lambda d: (d+.5*L) % L-.5*L
dx, dy = w(b[:, 0]-bx*tb-u[:, 0]), w(b[:, 1]-by*tb-u[:, 1]); h = np.sqrt(L*L/len(b))
print('t = %.6f, %d cells, boost (%g, %g): displacement of the frame %.3f box lengths' % (tb, len(b), bx, by, np.hypot(bx, by)*tb/L))
print('max position difference / cell size  %.3e' % (np.hypot(dx, dy).max()/h))
print('max velocity difference              %.3e' % np.hypot(b[:, 2]-bx-u[:, 2], b[:, 3]-by-u[:, 3]).max())
print('max relative thermal-energy difference %.3e' % abs(b[:, 7]/u[:, 7]-1).max())
print('max relative volume difference         %.3e' % abs(b[:, 8]/u[:, 8]-1).max())
