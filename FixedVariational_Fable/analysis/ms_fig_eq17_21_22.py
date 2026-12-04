#!/usr/bin/env python3
"""Geometric meaning of equations (17), (21) and (22) of the manuscript (2026-12-04, user: draw a single figure that can
explain equations 17, 21, 22). All four panels show the same numerically constructed Laguerre (power) diagram patch.

  (a) Eq. (16)->(17): generator i is displaced at fixed power weights; the faces of cell i move and the volumes change.
  (b) Eq. (17): the quantities of one face f and the two force terms on the pair.
  (c) Eq. (21): the velocity-gradient fit over the neighbours and the normal gas speed at the face centroid.
  (d) Eq. (22): the mean widths of the two cells along the face normal (mean length of the segments that lines
      parallel to the normal cut from the cell) and the factor d_f / lbar_f of the metric M_f.

  ms_fig_eq17_21_22.py [out_dir]   -> fig_eq17_21_22.pdf / .png   (default out_dir: ../figs/ms)
Designed for the two-column (figure*) width of AASTeX, 7.1 in."""
import sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch

plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'stix', 'pdf.fonttype': 42})
CI, CJ, CG = '#0072B2', '#D55E00', '#009E73'
BV = r'\boldsymbol'
XLIM, YLIM = (-1.16, 1.94), (-1.10, 1.00)


# ---------------------------------------------------------------- power diagram by half-plane clipping
def clip(poly, a, b, lab):
    """Clip a convex polygon [(vertex, label of the edge leaving the vertex)] with a.x <= b."""
    out = []; n = len(poly)
    for k in range(n):
        (p, L), (q, _) = poly[k], poly[(k+1) % n]
        sp, sq = a@p-b, a@q-b
        if sp <= 0:
            out.append((p, L))
            if sq > 0: out.append((p+(q-p)*sp/(sp-sq), lab))
        elif sq <= 0:
            out.append((p+(q-p)*sp/(sp-sq), L))
    return out


def power_cell(X, W, i, box=6.):
    poly = [(np.array(p, float), -1) for p in ((-box, -box), (box, -box), (box, box), (-box, box))]
    for k in range(len(X)):
        if k == i: continue
        poly = clip(poly, 2*(X[k]-X[i]), X[k]@X[k]-X[i]@X[i]+W[i]-W[k], k)
        if not poly: break
    return poly


def area_centroid(P):
    P = np.asarray(P); x, y = P[:, 0], P[:, 1]; xn, yn = np.roll(x, -1), np.roll(y, -1); c = x*yn-xn*y
    A = .5*c.sum()
    return A, np.array([((x+xn)*c).sum(), ((y+yn)*c).sum()])/(6*A)


class Mesh:
    def __init__(self, X, W):
        self.X, self.W = X, W
        self.cells = [power_cell(X, W, i) for i in range(len(X))]
        self.V = np.zeros(len(X)); self.c = np.zeros((len(X), 2))
        for i, c in enumerate(self.cells): self.V[i], self.c[i] = area_centroid([p for p, _ in c])

    def verts(self, i): return np.array([p for p, _ in self.cells[i]])

    def faces(self, i):
        """(neighbour j, end points, A_f, c_f, d_f, n_if) of each face of cell i."""
        c = self.cells[i]; out = []
        for k, (p, j) in enumerate(c):
            q = c[(k+1) % len(c)][0]; r = self.X[j]-self.X[i]; d = np.linalg.norm(r)
            out.append((j, p, q, np.linalg.norm(q-p), .5*(p+q), d, r/d))
        return out

    def chord(self, i, n):
        """l_i(n) = 2 V_i / sum_f' A_f' |n_f' . n|"""
        return 2*self.V[i]/sum(A*abs(nf@n) for _, _, _, A, _, _, nf in self.faces(i))

    def gradient(self, i, v):
        """Least-squares G_i minimizing sum_f omega_f |v_j - v_i - G_i r_ji|^2, omega_f = A_f/d_f."""
        S = np.zeros((2, 2)); R = np.zeros((2, 2))
        for j, _, _, A, _, d, _ in self.faces(i):
            r = self.X[j]-self.X[i]; S += A/d*np.outer(r, r); R += A/d*np.outer(v[j]-v[i], r)
        return R@np.linalg.inv(S)


def generators():
    rng = np.random.default_rng(11)
    pts = [np.array([a+.5*b, .866*b]) for a in range(-4, 5) for b in range(-4, 5)]
    X = np.array(pts)+rng.uniform(-.13, .13, (len(pts), 2)); W = rng.uniform(-.03, .03, len(pts))
    i = int(np.argmin(np.linalg.norm(X, axis=1))); X[i] = (0., 0.)
    j = int(np.argmin(np.linalg.norm(X-(1., 0.), axis=1))); X[j] = (1.10, .30)
    for r0, r1 in (((-.5, -.866), (-.30, -.46)),                                         # a close neighbour of i
                   ((.5, .866), (.50, .72)), ((.5, -.866), (.66, -.98))):                # face centroid off the line of centers
        X[int(np.argmin(np.linalg.norm(X-r0, axis=1)))] = r1
    W[:] = np.where(np.linalg.norm(X-X[i], axis=1) < 1.3, 0., W); W[i], W[j] = .14, -.06
    return X, W, i, j


def velocity(X):
    x, y = X[:, 0], X[:, 1]
    return np.c_[.25+.28*y+.30*x*x, .36-.18*x+.25*x*y]


# ---------------------------------------------------------------- drawing helpers
def arrow(ax, a, b, col='k', lw=1.0, ms=7, z=6, style='-|>', ls='-', alpha=1.):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=ms, lw=lw, color=col, shrinkA=0, shrinkB=0,
                                 zorder=z, linestyle=ls, alpha=alpha))


def T(ax, r, s, dx=0, dy=0, **k):
    k.setdefault('ha', 'center'); k.setdefault('va', 'center'); k.setdefault('fontsize', 8)
    return ax.annotate(s, r, xytext=(dx, dy), textcoords='offset points', zorder=9, **k)


def base(ax, M, i, j, title, tint=True):
    ax.set_aspect('equal'); ax.set_xlim(*XLIM); ax.set_ylim(*YLIM); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_linewidth(.5); s.set_color('.5')
    for k in range(len(M.X)):
        if np.all(np.abs(M.X[k]) < 3.2): ax.add_patch(Polygon(M.verts(k), closed=True, fc='none', ec='.62', lw=.55, zorder=1))
    if tint:
        ax.add_patch(Polygon(M.verts(i), closed=True, fc=CI, alpha=.09, ec='none', zorder=0))
        ax.add_patch(Polygon(M.verts(j), closed=True, fc=CJ, alpha=.09, ec='none', zorder=0))
    ax.plot(M.X[:, 0], M.X[:, 1], 'o', ms=2.2, mfc='.55', mec='none', zorder=4)
    ax.text(.012, .975, title, transform=ax.transAxes, ha='left', va='top', fontsize=8.5,
            bbox=dict(fc='w', ec='none', pad=1.5, alpha=.9), zorder=12)


def gens(ax, M, i, j, labels=True, oi=(-7, -8), oj=(7, -8)):
    for r, col in ((M.X[i], CI), (M.X[j], CJ)): ax.plot(*r, 'o', ms=4.4, mfc=col, mec='k', mew=.4, zorder=8)
    if labels:
        T(ax, M.X[i], rf'${BV}{{x}}_i$', *oi, color=CI); T(ax, M.X[j], rf'${BV}{{x}}_j$', *oj, color=CJ)


def face_of(M, i, j): return next(f for f in M.faces(i) if f[0] == j)


# ---------------------------------------------------------------- panels
def panel_a(ax, X, W, M, i, j):
    base(ax, M, i, j, rf'(a)  Eq. (16) $\rightarrow$ (17):  $\partial V_c/\partial{BV}{{x}}_i$ at fixed $W$', tint=False)
    X2 = X.copy(); X2[i] = X[i]+np.array([.20, .13]); M2 = Mesh(X2, W)
    for c in [f[0] for f in M.faces(i)]+[f[0] for f in M2.faces(i)]:
        for A, B, col in ((M2.cells[i], M.cells[c], CI), (M.cells[i], M2.cells[c], CJ)):   # gained / lost by cell i
            P = [(p, 0) for p, _ in A]
            for k in range(len(B)):
                p, q = B[k][0], B[(k+1) % len(B)][0]; a = np.array([q[1]-p[1], p[0]-q[0]]); P = clip(P, a, a@p, 0)
                if len(P) < 3: break
            if len(P) >= 3: ax.add_patch(Polygon([p for p, _ in P], closed=True, fc=col, alpha=.38, ec='none', zorder=2))
    ax.add_patch(Polygon(M.verts(i), closed=True, fc='none', ec='k', lw=1.1, zorder=3))
    ax.add_patch(Polygon(M2.verts(i), closed=True, fc='none', ec=CI, lw=1.1, ls=(0, (3.5, 2)), zorder=5))
    ax.plot(*X[i], 'o', ms=4.4, mfc=CI, mec='k', mew=.4, zorder=8); ax.plot(*X2[i], 'o', ms=4.4, mfc='w', mec=CI, mew=.9, zorder=8)
    arrow(ax, X[i], X2[i]-.045*np.array([.84, .54]), 'k', .9, 6, z=7)
    T(ax, X[i], rf'${BV}{{x}}_i$', -7, -7, color=CI)
    T(ax, M.c[i], '$V_i$', -9, 13)
    for c, off in ((j, (9, 2)), (face_of(M, i, j)[0], None)):
        if off: T(ax, M.c[c], '$V_c$', *off)
    nb = [f[0] for f in M.faces(i)]
    for c in nb:
        if c != j and M.c[c][0] < -.3 and abs(M.c[c][1]) < .5: T(ax, M.c[c], '$V_c$', -6, 0)
    x0, y0 = XLIM[1]-.92, YLIM[0]+.04
    ax.add_patch(Polygon([[x0, y0], [x0+.89, y0], [x0+.89, y0+.36], [x0, y0+.36]], fc='w', ec='.7', lw=.4, zorder=10))
    for yy, col, s in ((y0+.25, CI, r'$dV_i>0,\ dV_c<0$'), (y0+.10, CJ, r'$dV_i<0,\ dV_c>0$')):
        ax.add_patch(Polygon([[x0+.05, yy-.045], [x0+.18, yy-.045], [x0+.18, yy+.045], [x0+.05, yy+.045]], fc=col, alpha=.38, ec='none', zorder=11))
        ax.text(x0+.23, yy, s, va='center', fontsize=7.5, zorder=11)


def panel_b(ax, M, i, j):
    base(ax, M, i, j, r'(b)  Eq. (17):  one face $f$ of $\partial i$')
    xi, xj = M.X[i], M.X[j]; _, p, q, A, cf, d, n = face_of(M, i, j); mf = .5*(xi+xj); t = np.array([-n[1], n[0]])
    Pi, Pj = 1.0, .10; pbar, J, om = .5*(Pi+Pj), Pi-Pj, A/d
    ax.plot(*np.c_[mf-.62*t, mf+.50*t], color='.35', lw=.7, ls=(0, (2, 2)), zorder=3)           # bisector (equal weights)
    T(ax, mf-.62*t, '$W_i=W_j$', 4, -7, fontsize=7, color='.25')
    ax.plot(*np.c_[p, q], color='k', lw=2.0, solid_capstyle='round', zorder=5)
    ax.plot(*np.c_[xi, xj], color='.3', lw=.6, zorder=3)
    gens(ax, M, i, j, oi=(-3, 9), oj=(3, -10))
    ax.plot(*cf, 's', ms=3.4, color='k', zorder=9); ax.plot(*mf, 'o', ms=3.4, mfc='w', mec='k', mew=.7, zorder=9)
    arrow(ax, mf, cf, CG, 1.3, 6, z=8)
    T(ax, cf, rf'${BV}{{c}}_f$', 9, -5); T(ax, mf, rf'${BV}{{m}}_f$', 3, 9)
    T(ax, .5*(mf+cf), rf'${BV}{{c}}_f-{BV}{{m}}_f$', -22, -8, color=CG, fontsize=7.5)
    T(ax, xi+.80*(xj-xi), '$d_f$', 0, 7); T(ax, p+.30*(q-p), '$A_f$', -9, 0)
    e = p+.16*(q-p); arrow(ax, e, e+.42*n, 'k', 1.0, 6); T(ax, e+.42*n, rf'${BV}{{n}}_{{if}}$', 9, -3)
    T(ax, M.c[i], '$P_i$', -22, 27, color=CI, fontsize=9); T(ax, M.c[j], '$P_j$', 16, -30, color=CJ, fontsize=9)
    s = 2.0; F1, F2 = -A*pbar*n*s, om*J*(cf-mf)*s                                           # the two terms of Eq. (17) on i
    arrow(ax, xi, xi+F1, CI, 1.5, 8); arrow(ax, xi, xi+F2, CG, 1.5, 8)
    arrow(ax, xj, xj-F1, CJ, 1.5, 8, alpha=.75); arrow(ax, xj, xj-F2, CG, 1.5, 8, alpha=.75)
    T(ax, xi+F1, rf'$-A_f\bar p_f\,{BV}{{n}}_{{if}}$', 2, -9, color=CI, fontsize=7.5)
    T(ax, xi+F2, rf'$\omega_fJ_{{if}}({BV}{{c}}_f-{BV}{{m}}_f)$', 14, -9, color=CG, fontsize=7.5)
    ax.text(.985, .03, r'$\omega_f=A_f/d_f,\ \ \bar p_f=(P_i+P_j)/2,\ \ J_{if}=P_i-P_j$', transform=ax.transAxes, ha='right',
            va='bottom', fontsize=7, bbox=dict(fc='w', ec='.7', lw=.4, pad=2), zorder=12)


def panel_c(ax, M, i, j, v):
    base(ax, M, i, j, rf'(c)  Eq. (21):  fit of $\mathsf{{G}}_i$ and gas speed $\bar u_f$')
    xi, xj = M.X[i], M.X[j]; _, p, q, A, cf, d, n = face_of(M, i, j); s = .70
    for k, *_ in M.faces(i): arrow(ax, xi, M.X[k], '.45', .6, 5, z=3, style='->')
    for k, *_ in M.faces(i):
        if k != j: arrow(ax, M.X[k], M.X[k]+s*v[k], '.45', .9, 5, z=5)
    ax.plot(*np.c_[p, q], color='k', lw=2.0, solid_capstyle='round', zorder=5)
    Gi, Gj = M.gradient(i, v), M.gradient(j, v); vi, vj = v[i]+Gi@(cf-xi), v[j]+Gj@(cf-xj); ub = .5*n@(vi+vj)
    arrow(ax, xi, xi+s*v[i], CI, 1.4, 7); arrow(ax, xj, xj+s*v[j], CJ, 1.4, 7)
    arrow(ax, cf, cf+s*vi, CI, 1.1, 6, z=7); arrow(ax, cf, cf+s*vj, CJ, 1.1, 6, z=7)
    for w in (vi, vj): ax.plot(*np.c_[cf+s*w, cf+s*(w@n)*n], color='.4', lw=.5, ls=':', zorder=6)
    arrow(ax, cf, cf+s*ub*n, 'k', 1.7, 8, z=8)
    gens(ax, M, i, j, oi=(-8, -6), oj=(-7, 8)); ax.plot(*cf, 's', ms=3.4, color='k', zorder=9)
    T(ax, xi+s*v[i], rf'${BV}{{v}}_i$', -8, 6, color=CI); T(ax, xj+s*v[j], rf'${BV}{{v}}_j$', 8, 3, color=CJ)
    T(ax, xi+.38*(xj-xi), rf'${BV}{{r}}_{{ji}}$', 3, -8, color='.2')
    T(ax, cf, rf'${BV}{{c}}_f$', -9, -7)
    T(ax, cf+s*ub*n, r'$\bar u_f$', 5, -10, fontsize=9)
    T(ax, cf+s*vi, rf'${BV}{{v}}_i+\mathsf{{G}}_i({BV}{{c}}_f-{BV}{{x}}_i)$', -36, 30, color=CI, fontsize=7.5, arrowprops=dict(arrowstyle='-', lw=.4, color=CI, shrinkA=1, shrinkB=1))
    T(ax, cf+s*vj, rf'${BV}{{v}}_j+\mathsf{{G}}_j({BV}{{c}}_f-{BV}{{x}}_j)$', 52, -30, color=CJ, fontsize=7.5, arrowprops=dict(arrowstyle='-', lw=.4, color=CJ, shrinkA=1, shrinkB=1))
    ax.text(.985, .03, rf'$\mathsf{{G}}_i$:  min $\sum_f\omega_f\,|{BV}{{v}}_j-{BV}{{v}}_i-\mathsf{{G}}_i{BV}{{r}}_{{ji}}|^2$',
            transform=ax.transAxes, ha='right', va='bottom', fontsize=7, bbox=dict(fc='w', ec='.7', lw=.4, pad=2), zorder=12)
    return ub


def panel_d(ax, M, i, j):
    base(ax, M, i, j, r'(d)  Eq. (22):  mean widths $\ell$ and $M_f=A_f\,d_f/\bar\ell_f$')
    xi, xj = M.X[i], M.X[j]; _, p, q, A, cf, d, n = face_of(M, i, j); t = np.array([-n[1], n[0]])
    ax.plot(*np.c_[p, q], color='k', lw=2.0, solid_capstyle='round', zorder=5)
    out = {}
    for k, col, side in ((i, CI, -1), (j, CJ, 1)):
        l = M.chord(k, n); h = M.V[k]/l; c = M.c[k]; out[k] = l                      # h = extent of the cell across n
        P = M.verts(k); s = P@t; s0, s1 = s.min(), s.max(); ns = 9
        for a in (np.arange(ns)+.5)/ns:                                                  # lines parallel to n, equally spaced
            sv = s0+a*(s1-s0); u = []
            for m in range(len(P)):
                A0, B0 = P[m], P[(m+1) % len(P)]; da, db = A0@t-sv, B0@t-sv
                if da*db < 0: u.append((A0+(B0-A0)*da/(da-db))@n)
            if len(u) == 2: ax.plot(*np.c_[sv*t+min(u)*n, sv*t+max(u)*n], color=col, lw=.7, alpha=.55, zorder=3)
        o = c+(.20 if k == i else -.16)*h*t; arrow(ax, o-.5*l*n, o+.5*l*n, col, 1.5, 7, style='<|-|>')
        T(ax, o, rf'$\ell_{"i" if k == i else "j"}({BV}{{n}}_{{if}})$', 0, -9 if k == i else 9, color=col, fontsize=7.5,
          bbox=dict(fc='w', ec='none', pad=.5, alpha=.85))
    ax.plot(*np.c_[xi, xj], color='.3', lw=.6, zorder=3); gens(ax, M, i, j, labels=False)
    T(ax, xi+.25*(xj-xi), '$d_f$', 2, -7); T(ax, p+.30*(q-p), '$A_f$', -9, 0)
    e = p+.10*(q-p); arrow(ax, e, e+.40*n, 'k', 1.0, 6); T(ax, e+.40*n, rf'${BV}{{n}}_{{if}}$', 9, -4)
    T(ax, M.c[i], '$V_i$', -12, -26, color=CI); T(ax, M.c[j], '$V_j$', 34, 26, color=CJ)
    lbar = .5*(out[i]+out[j])
    for k, pk, qk, Ak, ck, dk, nk in M.faces(i):                                     # d_f / lbar_f of every face of cell i
        r = dk/(.5*(M.chord(i, nk)+M.chord(k, nk)))
        if k == j: continue
        ax.plot(*np.c_[pk, qk], color=CG, lw=1.6, solid_capstyle='round', zorder=4)
        ax.plot(*np.c_[xi, M.X[k]], color='.45', lw=.5, ls=':', zorder=3)
        T(ax, ck, f'{r:.2f}', 11*nk[0], 9*nk[1], fontsize=7, color='#00664b',
          bbox=dict(fc='w', ec='none', pad=.6, alpha=.9))
    T(ax, cf, f'{d/lbar:.2f}', 14, 0, fontsize=7, color='#00664b', bbox=dict(fc='w', ec='none', pad=.6, alpha=.9))
    ax.text(.985, .03, 'thin lines: cuts parallel to the normal; $\\ell$ = their mean length\n'+r'numbers: $d_f/\bar\ell_f$,   $\bar\ell_f=\frac{1}{2}[\ell_i+\ell_j]$',
            transform=ax.transAxes, ha='right', va='bottom', fontsize=7, bbox=dict(fc='w', ec='.7', lw=.4, pad=2), zorder=12)
    return d/lbar


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    X, W, i, j = generators(); M = Mesh(X, W); v = velocity(X)
    f = face_of(M, i, j); d = f[5]; ell = (f[4]-X[i])@f[6]
    print(f'pair: d_f={d:.4f}  plane offset from i={ell:.4f}  d/2+(Wi-Wj)/(2d)={d/2+(W[i]-W[j])/(2*d):.4f}  A_f={f[3]:.4f}')
    print('neighbours of i:', [k for k, *_ in M.faces(i)], ' sum V of shown cells consistent:', M.V[i] > 0)
    wfig = 7.1; ar = (YLIM[1]-YLIM[0])/(XLIM[1]-XLIM[0]); pw = .492; gap = .008
    hfig = wfig*pw*ar*2+wfig*(3*gap); ph = wfig*pw*ar/hfig; gy = wfig*gap/hfig
    fig = plt.figure(figsize=(wfig, hfig))
    ax = [fig.add_axes([gap/2+k*(pw+gap), gy+(1-r)*(ph+gy), pw, ph]) for r in (0, 1) for k in (0, 1)]
    panel_a(ax[0], X, W, M, i, j); panel_b(ax[1], M, i, j)
    ub = panel_c(ax[2], M, i, j, v); ratio = panel_d(ax[3], M, i, j)
    print(f'ubar_f={ub:.4f}  d_f/lbar_f={ratio:.4f}  l_i={M.chord(i, f[6]):.4f}  l_j={M.chord(j, f[6]):.4f}')
    for ext in ('pdf', 'png'): fig.savefig(out/f'fig_eq17_21_22.{ext}', dpi=300)
    print('wrote', out/'fig_eq17_21_22.pdf', f'({wfig:.2f} x {hfig:.2f} in)')


if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent/'figs'/'ms')
