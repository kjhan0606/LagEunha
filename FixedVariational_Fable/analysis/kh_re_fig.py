#!/usr/bin/env python3
"""KH with explicit diffusion (Re = 1e5), 128x256: dynamic variational next to the dynamic Riemann run of the paper.

  kh_re_fig.py <time> <out.png|pdf> [variational run glob]
Density and tracer of the cell that owns each pixel (512x1024), panels without gaps, labels inside.
Prints the relative L1 differences of the two rasters and the mixed tracer mass sum m c (1-c) of both runs."""
import glob, os, struct, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
sys.path.insert(0, str(Path(__file__).resolve().parent)); import kepler_score as ks
from final_density_maps import owner
R = '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/'
REF = [R+'kh_dye_bound_approved_20261110_v1/timestep_contract_v2/n128/segment_*', R+'kh_dye_bound_approved_20261110_v1/n128/segment_*',
       R+'kh_re1e5_approved_20261109_v1/n128_ada', R+'physical_review_followthrough_20261110_v1/face_work_native_v1/runs/n128_t*_audit1',
       R+'physical_review_followthrough_20261110_v1/kh_csr_failure_20261111_v1/continuation_v1/n128/*/*']
t = float(sys.argv[1]); out = sys.argv[2]; mine = sys.argv[3] if len(sys.argv) > 3 else '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/kh2d_v112_paper_re1e5_t*'

def nearest(patterns, t):
    best = None
    for pat in patterns:
        for d in glob.glob(pat):
            for f in glob.glob(d+'/khout.*.dat'):
                if not os.path.isfile(f+'.dye'): continue
                dt = abs(ks.stamp(f)-t)
                if best is None or dt < best[0]: best = (dt, f)
    return best

def load(f):
    z = ks.state(f); raw = open(f+'.dye', 'rb').read(); n = len(z)
    r = np.frombuffer(raw[len(raw)-24*n:], dtype=[('id', '<i8'), ('m', '<f8'), ('c', '<f8')])
    o = np.argsort(r['id']); ids = r['id'][o]; k = np.searchsorted(ids, z[:, 12].astype(np.int64)); assert np.all(ids[k] == z[:, 12]); c = r['c'][o][k]
    return z, c

nx = 512; X, Y = np.meshgrid((np.arange(nx)+.5)/nx, (np.arange(2*nx)+.5)/nx); pts = np.c_[X.ravel(), Y.ravel()]
res = {}
for name, pat in (('Dynamic variational', [mine]), ('Dynamic Riemann', REF)):
    dt, f = nearest(pat, t); z, c = load(f); o = owner(z, pts, (1., 2.))
    if dt > 1e-3: print('WARNING: nearest %s checkpoint is %.4f away from t=%g' % (name, dt, t))
    res[name] = dict(t=ks.stamp(f), rho=(z[o, 6]/z[o, 8]).reshape(2*nx, nx), c=c[o].reshape(2*nx, nx), mix=float(np.sum(z[:, 6]*c*(1-c))), mc=float(np.sum(z[:, 6]*c)),
                     rr=(float((z[:, 6]/z[:, 8]).min()), float((z[:, 6]/z[:, 8]).max())), f=f)
    print('%-20s t=%.4f  rho [%.4f, %.4f]  sum m c = %.12f  mixed mass sum m c(1-c) = %.5f  %s' % (name, res[name]['t'], *res[name]['rr'], res[name]['mc'], res[name]['mix'], f[-60:]))
a, b = res['Dynamic variational'], res['Dynamic Riemann']
print('relative L1 difference: density %.4f  tracer %.4f' % (np.abs(a['rho']-b['rho']).sum()/b['rho'].sum(), np.abs(a['c']-b['c']).sum()/b['c'].sum()))
plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'stix', 'pdf.fonttype': 42})
w = 7.1; left, right, bot, top = .055, .995, .165, .995; pw = w*(right-left)/4; H = (2*pw)/(top-bot)
fig, ax = plt.subplots(1, 4, figsize=(w, H), sharey=True, gridspec_kw=dict(wspace=0, left=left, right=right, bottom=bot, top=top))
ims = []
for q, (name, key, lab, lo, hi) in zip(ax, (('Dynamic variational', 'rho', r'$\rho$', 1, 2), ('Dynamic Riemann', 'rho', r'$\rho$', 1, 2), ('Dynamic variational', 'c', '$c$', 0, 1), ('Dynamic Riemann', 'c', '$c$', 0, 1))):
    im = q.imshow(res[name][key], origin='lower', extent=(0, 1, 0, 2), cmap='viridis', vmin=lo, vmax=hi, aspect='equal', interpolation='nearest', rasterized=True); ims.append(im)
    q.text(.5, .985, '%s\n%s, $t=%g$' % (name, 'density' if key == 'rho' else 'tracer', round(res[name]['t'], 3)), transform=q.transAxes, ha='center', va='top', color='w', fontsize=8,
           path_effects=[pe.withStroke(linewidth=1.6, foreground='k')])
    q.set_xticks([0.25, .5, .75]); q.set_xlabel('$x$', labelpad=1); q.tick_params(direction='in', top=True, right=True, length=2)
ax[0].set_ylabel('$y$', labelpad=1); ax[0].set_yticks([0, .5, 1, 1.5, 2])
for k, lab in ((0, r'$\rho$'), (2, '$c$')):
    cax = fig.add_axes([left+(k+.35)*(right-left)/4, .075, 1.3*(right-left)/4, .014]); cb = fig.colorbar(ims[k], cax=cax, orientation='horizontal', extend='both' if k == 0 else 'neither'); cb.set_label(lab, labelpad=0); cb.ax.tick_params(length=2)
fig.savefig(out, dpi=220); print('saved', out)
