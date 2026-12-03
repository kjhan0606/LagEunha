#!/usr/bin/env python3
"""Schematic of the dynamic variational (DV) operator for Section 3 of the manuscript (2026-12-03, user: can a figure
explain the relations of Section 3?). Panel (a): one face between cells i and j with the three speeds that Section 3.2
compares. Panel (b): what one evaluation of the operator computes and where each term goes.

  ms_fig_dv_scheme.py <out_dir>   -> fig_dv_scheme.pdf / .png"""
import sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'stix', 'pdf.fonttype': 42})
CI, CJ = '#0072B2', '#D55E00'
CP, CW, CQ = '#0072B2', '#D55E00', '#009E73'            # pressure force, weight rates, pair viscosity
BV = r'\boldsymbol'


def arrow(ax, a, b, col='k', lw=1.0, ms=7, z=5, style='-|>', rad=0.):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=ms, lw=lw, color=col, shrinkA=0, shrinkB=0,
                                 zorder=z, connectionstyle=f'arc3,rad={rad}'))


def panel_a(ax):
    ax.set_aspect('equal'); ax.axis('off')
    f0, f1 = np.array([.12, -1.0]), np.array([-.12, 1.0])
    ci = np.array([f0, f1, [-1.25, 1.45], [-2.3, .35], [-1.9, -1.15], [-.75, -1.6]])
    cj = np.array([f0, [1.3, -1.6], [3.05, -1.0], [3.4, .6], [1.7, 1.5], f1])
    ax.add_patch(Polygon(ci, closed=True, fc=CI, alpha=.08, ec='none')); ax.add_patch(Polygon(cj, closed=True, fc=CJ, alpha=.08, ec='none'))
    for c in (ci, cj): ax.add_patch(Polygon(c, closed=True, fc='none', ec='.2', lw=.8))
    ax.plot(*np.c_[f0, f1], color='k', lw=1.8, solid_capstyle='round')
    n = np.array([f1[1]-f0[1], f0[0]-f1[0]]); n /= np.linalg.norm(n); t = (f1-f0)/np.linalg.norm(f1-f0)
    cf = .5*(f0+f1)
    xi = cf-1.15*n-.62*t; xj = xi+2.05*n; mf = .5*(xi+xj)
    ax.plot(*np.c_[xi, xj], color='.35', lw=.6)
    for r, col in ((xi, CI), (xj, CJ)): ax.plot(*r, 'o', ms=4.2, mfc=col, mec='k', mew=.4, zorder=6)
    ax.plot(*cf, 's', ms=3, color='k', zorder=6); ax.plot(*mf, 'o', ms=3, mfc='w', mec='k', mew=.6, zorder=6)
    T = lambda r, s, dx=0, dy=0, **k: ax.annotate(s, r, xytext=(dx, dy), textcoords='offset points', zorder=9, **k)
    T(xi, '$i$', -4, -12, color=CI, fontsize=10); T(xj, '$j$', 2, -12, color=CJ, fontsize=10)
    T(cf, rf'${BV}{{c}}_f$', -13, -3); T(mf, rf'${BV}{{m}}_f$', -13, -4); T(.5*(mf+xj), '$d_f$', 0, -9, fontsize=7)
    T(f1, '$A_f$', -13, -9)
    T(ci[3], '$P_i,\\ Z_i$', 12, -2, color=CI); T(cj[1], '$P_j,\\ Z_j$', 6, 16, color=CJ)
    for frac, length, col, lab in ((.90, .78, 'k', r'$w_f$   face'), (.72, .50, CP, r'$\bar u_f$   gas'),
                                   (.54, .95, CJ, r'$\bar u_f+\dfrac{J_{if}}{Z_i+Z_j}$   contact')):
        q = f0+frac*(f1-f0); arrow(ax, q, q+length*n, col, 1.1)
        T(q+length*n, lab, 3, -3, color=col, fontsize=7.5)
    ax.text(.5, .0, 'One power weight per cell cannot give every face\nits contact speed. The slip heats the two cells.',
            transform=ax.transAxes, ha='center', va='top', fontsize=7, color='.25')
    ax.set_xlim(-2.4, 3.5); ax.set_ylim(-1.7, 1.6)
    ax.text(0, 1.02, '(a)', transform=ax.transAxes, ha='left', va='bottom', fontsize=9)


def cell(ax, x, y, w, h, text, fc='w', ec='.6', col='k', size=7.5, weight='normal'):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=.008', fc=fc, ec=ec, lw=.7, zorder=3))
    ax.text(x+w/2, y+h/2, text, ha='center', va='center', fontsize=size, color=col, weight=weight, zorder=4, linespacing=1.3)


def panel_b(ax):
    ax.axis('off'); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.text(0, .99, '(b)', ha='left', va='top', fontsize=9)
    # top chain: state -> geometry -> gas
    y0, h0 = .865, .105; g = '#f1f1f1'
    cell(ax, .07, y0, .26, h0, 'cell state\n' rf'$m_i,\ {BV}{{x}}_i,\ {BV}{{v}}_i,\ U_i,\ W_i$', g, '.35')
    cell(ax, .40, y0, .25, h0, 'Laguerre cells\n' rf'$V_i,\ A_f,\ d_f,\ {BV}{{c}}_f$', g, '.35')
    cell(ax, .72, y0, .27, h0, 'gas\n' r'$\rho_i=m_i/V_i,\ P_i,\ Z_i=\rho_ic_i$', g, '.35')
    arrow(ax, (.33, y0+h0/2), (.40, y0+h0/2)); arrow(ax, (.65, y0+h0/2), (.72, y0+h0/2))
    # table: rows = the three parts of the operator, columns = the rate that each part feeds
    x0, wl = .0, .215; xc = (.225, .485, .745); wc = .25; hh = .075; hr = .18; gap = .012
    yh = .73
    ax.text(x0+wl/2, yh+hh/2, 'contribution to', ha='center', va='center', fontsize=6.5, color='.3', style='italic')
    for x, s in zip(xc, (rf'momentum  $m_i\dot{{{BV}{{v}}}}_i$', r'thermal energy  $\dot U_i$', r'power weight  $\dot W_i$')):
        cell(ax, x, yh, wc, hh, s, g, '.35', size=7)
    arrow(ax, (.5, y0-.004), (.5, yh+hh+.006), '.3', .8, 6)
    rows = (('pressure force\n(Section 3.1)', CP, '#e9f2f8',
             (rf'$\sum_c P_c\,\partial V_c/\partial{BV}{{x}}_i$' '\n' r'mean face pressure' '\n' rf'$+$ term $\propto J_{{if}}({BV}{{c}}_f-{BV}{{m}}_f)$',
              r'work of the faces' '\n' r'against the pressure', None)),
            ('power-weight\nrates\n(Section 3.2)', CW, '#fbeee4',
             ('reaction on\nthe generators', r'slip heat $\geq0$',
              r'$\dot W_{\rm K}$: faces follow gas' '\n' r'$\dot W_{\rm S}$: jump $J_{if}/(Z_i+Z_j)$' '\n' r'$m=8$ local sweeps')),
            ('pair viscosity\n(Section 3.3)', CQ, '#e6f4ef',
             (rf'$\pm A_fq_f\,{BV}{{n}}_{{if}}$' '\n' r'$q_f=\delta_f\,Z_iZ_j/(Z_i+Z_j)$', r'heat $A_fq_fu_c\geq0$', None)))
    for k, (name, col, fc, cols) in enumerate(rows):
        y = yh-(k+1)*(hr+gap)
        cell(ax, x0, y, wl, hr, name, 'w', col, col, 7.2, 'bold')
        for x, s in zip(xc, cols):
            if s is None: ax.text(x+wc/2, y+hr/2, '—', ha='center', va='center', color='.6', fontsize=8)
            else: cell(ax, x, y, wc, hr, s, fc, col, size=6.4)
    ax.text(.5, .095, rf'Each row conserves energy by itself:  $\sum_i({BV}{{F}}_i\cdot{BV}{{v}}_i+\dot U_i)=0$.',
            ha='center', va='center', fontsize=7.5)
    ax.text(.5, .035, 'The summed rates are integrated with kick–drift–kick ticks (Section 3.4).', ha='center', va='center', fontsize=7.5)


def main(out):
    fig = plt.figure(figsize=(7.1, 3.5))
    panel_a(fig.add_axes([.005, .14, .36, .78])); panel_b(fig.add_axes([.375, .01, .62, .98]))
    for ext in ('pdf', 'png'): fig.savefig(out/f'fig_dv_scheme.{ext}', dpi=300)
    print('wrote', out/'fig_dv_scheme.pdf')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
