#!/usr/bin/env python3
"""Manuscript Fig. 1 (2026-12-03, user: rename p->i, q->j etc. to the notation of the present text; a redrawn figure
is allowed if it is better). The old 3dneigh.pdf is a raster image, so the figure is redrawn as vector graphics from a
real three-dimensional Laguerre (power) diagram: two neighbouring cells i and j of a jittered point set with unequal
weights, their shared face f, and the quantities of Section 2 (A_f, n_if, P_f^*, u_if^*, v_i, v_j, d_ij).

  ms_fig_neigh.py <out_dir> [seed=3] [azimuth=-62] [elevation=18] [random|penta|fcc]
writes <out_dir>/fig_laguerre_pair.pdf and .png"""
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import HalfspaceIntersection
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch

plt.rcParams.update({'font.size': 10, 'font.family': 'serif', 'mathtext.fontset': 'stix', 'pdf.fonttype': 42})
CI, CJ = '#0072B2', '#D55E00'


def cell(x, w, i):
    """Faces of Laguerre cell i: {neighbour index: ordered vertex array}."""
    d = x-x[i]; keep = np.arange(len(x)) != i
    hs = np.c_[d[keep], -.5*((d[keep]**2).sum(1)+w[i]-w[keep])+0*0]
    hs[:, 3] -= (d[keep]*x[i]).sum(1)                       # a.r + b <= 0 with r absolute
    v = HalfspaceIntersection(hs, x[i]).intersections
    v = np.unique(np.round(v, 9), axis=0)
    faces = {}
    for n, h in zip(np.flatnonzero(keep), hs):
        on = v[np.abs(v@h[:3]+h[3]) < 1e-7]
        if len(on) < 3: continue
        c = on.mean(0); nrm = h[:3]/np.linalg.norm(h[:3])
        a = np.cross(nrm, [1, 0, 0]); a = a if np.linalg.norm(a) > .1 else np.cross(nrm, [0, 1, 0]); a /= np.linalg.norm(a)
        b = np.cross(nrm, a)
        faces[n] = (on[np.argsort(np.arctan2((on-c)@b, (on-c)@a))], nrm)
    return faces


def main(out, seed, az, el, mode='random'):
    az, el = np.radians(az), np.radians(el)
    view = np.array([np.cos(el)*np.cos(az), np.cos(el)*np.sin(az), np.sin(el)])      # towards the observer
    e1 = np.cross([0, 0, 1], view); e1 /= np.linalg.norm(e1); e2 = np.cross(view, e1)
    P = lambda r: np.c_[np.atleast_2d(r)@e1, np.atleast_2d(r)@e2]
    area = lambda p: .5*np.linalg.norm(np.sum(np.cross(p[1:-1]-p[0], p[2:]-p[0]), 0))
    if mode == 'penta':                                     # two regular dodecahedra sharing a pentagon
        g = (1+5**.5)/2
        nk = np.array([s*np.roll([0, 1, g], k) * np.array(t) for k in range(3) for s in (1,) for t in ((1, 1, 1), (1, -1, 1), (1, 1, -1), (1, -1, -1))])
        nk = np.unique(np.round(np.array([np.roll(np.array([0, a, c*g]), k) for k in range(3) for a in (1, -1) for c in (1, -1)]), 12), axis=0)
        nk /= np.linalg.norm(nk[0])
        k0 = int(np.argmax(nk@(e1+.8*e2+.15*view)))         # shared face towards the upper right
        nk = np.r_[nk[[k0]], np.delete(nk, k0, 0)]
        xa = np.r_[np.zeros((1, 3)), nk]; n0 = nk[0]
        xb = xa-2*np.outer(xa@n0-.5, n0)                    # mirror through the shared face
        xb[[0, 1]] = xa[[1, 0]]
        w = np.zeros(13); fi = cell(xa, w, 0); fjm = cell(xb, w, 0)
        i, j = 0, 1; x = xa; fj = {(i if n == 1 else -n): v for n, v in fjm.items()}
    else:
        if mode == 'fcc':                                   # rhombic dodecahedra: Voronoi cells of the fcc lattice
            c = np.stack(np.meshgrid(*[np.arange(-2, 3)]*3, indexing='ij'), -1).reshape(-1, 3).astype(float)
            g = np.concatenate([c, c+[.5, .5, 0], c+[.5, 0, .5], c+[0, .5, .5]]); x = g.copy(); w = np.zeros(len(g))
        else:
            rng = np.random.default_rng(seed)
            g = np.stack(np.meshgrid(*[np.arange(-2, 3)]*3, indexing='ij'), -1).reshape(-1, 3).astype(float)
            x = g+rng.uniform(-.33, .33, g.shape); w = rng.uniform(-.12, .12, len(g))
        i = int(np.argmin((g**2).sum(1))); fi = cell(x, w, i)
        # neighbour j: a large shared face seen obliquely, to the upper right of i
        score = {n: area(f)*(.25+abs(nrm@view))*(1 if (x[n]-x[i])@e1 > .2 and (x[n]-x[i])@e2 > .1 else 0) for n, (f, nrm) in fi.items()}
        j = max(score, key=score.get); fj = cell(x, w, j)

    fig, ax = plt.subplots(figsize=(3.4, 2.9)); fig.subplots_adjust(0, 0, 1, 1)
    ax.set_aspect('equal'); ax.axis('off')

    def draw(faces, col, skip, z):
        edges = {}
        for n, (f, nrm) in faces.items():
            front = nrm@view > 0
            if front and n != skip:
                ax.add_patch(Polygon(P(f), closed=True, fc=col, ec='none', alpha=.07, zorder=z))
            for a, b in zip(f, np.roll(f, -1, 0)):
                k = tuple(sorted([tuple(np.round(a, 6)), tuple(np.round(b, 6))]))
                edges[k] = edges.get(k, False) or front
        for (a, b), front in edges.items():
            q = P(np.array([a, b]))
            if front: ax.plot(q[:, 0], q[:, 1], '-', color='.15', lw=.75, solid_capstyle='round', zorder=z+2)
            else: ax.plot(q[:, 0], q[:, 1], '--', color='.6', lw=.45, dashes=(3, 2.2), zorder=z+1)

    behind, ahead = ((j, fj, CJ), (i, fi, CI)) if (x[j]-x[i])@view < 0 else ((i, fi, CI), (j, fj, CJ))
    draw(behind[1], behind[2], i if behind[0] == j else j, 1)
    f, nrm = fi[j]
    ax.add_patch(Polygon(P(f), closed=True, fc='.55', ec='.15', lw=.9, alpha=.55, zorder=5))
    draw(ahead[1], ahead[2], i if ahead[0] == j else j, 6)

    def arrow(a, b, col, lw=1.1, z=12):
        a, b = P(a)[0], P(b)[0]
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle='-|>', mutation_scale=7.5, lw=lw, color=col, shrinkA=0, shrinkB=0, zorder=z))
    xi, xj = x[i], x[j]; dij = np.linalg.norm(xj-xi); n = (xj-xi)/dij
    ell = dij/2+(w[i]-w[j])/(2*dij); foot = xi+ell*n
    q = P(np.array([xi, xj])); ax.plot(q[:, 0], q[:, 1], '-', color='.1', lw=.6, zorder=10)
    for r, col in ((xi, CI), (xj, CJ)):
        ax.plot(*P(r)[0], 'o', ms=4.2, mfc=col, mec='k', mew=.4, zorder=13)
    ax.plot(*P(foot)[0], 'o', ms=2.2, color='k', zorder=13)
    c = f.mean(0)
    base = c+.55*(f[np.argmax((f-c)@e2)]-c)                 # normal drawn from the upper part of the face
    arrow(base, base+.42*n, 'k')
    vi = .5*(.9*e1-.35*e2+.2*view); vj = .5*(.25*e1+.95*e2-.2*view)
    if mode != 'random': vi = .3*dij*(.45*e1-.9*e2); vj = .3*dij*(.3*e1+.95*e2)
    arrow(xi, xi+vi, CI); arrow(xj, xj+vj, CJ)
    T = lambda r, s, dx=0, dy=0, **k: ax.annotate(s, P(r)[0], xytext=(dx, dy), textcoords='offset points', zorder=20, **k)
    T(xi, '$i$', -9, -9, color=CI, fontsize=12); T(xj, '$j$', 6, -8, color=CJ, fontsize=12)
    T(xi+vi, r'$\boldsymbol{v}_i$', 3, -8, color=CI); T(xj+(vj if mode == 'random' else .55*vj), r'$\boldsymbol{v}_j$', *((3, -2) if mode == 'random' else (5, -3)), color=CJ)
    T(base+.42*n, r'$\boldsymbol{n}_{if}$', 2, 2)
    T(xi+.42*(foot-xi), r'$d_{ij}$', -16, -3, fontsize=9)
    low = c+.5*(f[np.argmin((f-c)@e2)]-c)
    T(low+.25*(low-c), r'$P_f^*,\ u_{if}^*$', 30, -34, ha='left', va='center', arrowprops=dict(arrowstyle='-', lw=.5, shrinkA=1, shrinkB=0))
    T(base, r'$A_f$', -13, -3)
    ax.autoscale_view(); ax.margins(.02)
    for ext in ('pdf', 'png'):
        fig.savefig(out/f'fig_laguerre_pair.{ext}', dpi=400, bbox_inches='tight', pad_inches=.02)
    print('wrote', out/'fig_laguerre_pair.pdf', 'i', i, 'j', j, 'd', round(dij, 3), 'ell/d', round(ell/dij, 3))


if __name__ == '__main__':
    a = sys.argv[1:]
    main(Path(a[0]), int(a[1]) if len(a) > 1 else 3, float(a[2]) if len(a) > 2 else -62., float(a[3]) if len(a) > 3 else 18., a[4] if len(a) > 4 else 'random')
