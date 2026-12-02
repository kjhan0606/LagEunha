#!/usr/bin/env python3
"""Kepler disc scores of one or more checkpoints (criteria of Docs/KEPLER_GIZMO_COMPARISON_CRITERIA_2026-11-04.md:
Hopkins 2015 Fig. 8, equal-element means in the current-radius annulus 0.8 < R < 1.2).

  kepler_score.py <checkpoint or run dir> [...] [--evolved N] [--fig out.png]

L1(v)   = mean |v_phi - v_K(R)| / v_K(R)          v_K of the softened potential (eps = 0.01175)
L1(rho) = mean |rho - 1|
plus the rms radial velocity in the annulus, the angular momentum of the evolved cells and the largest
|W|/h^2. --evolved N: only particle ids < N are scored (the prescribed cells of analysis/kepler_ic.py have
ids >= N); default: all cells.
"""
import glob, json, os, struct, subprocess, sys, tempfile
import numpy as np

M = '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105'
EPS = 0.01175


def state(p):
    rt = json.load(open(M+'/material_finite_slack_20261107_v1/native_runtime_paths.json'))
    with tempfile.TemporaryDirectory() as t:
        out = t+'/cells.bin'
        subprocess.run([M+'/material_kh_stop_20261106_v1/extract_ids', p, out], env={**os.environ, **rt}, check=True,
                       stdout=subprocess.DEVNULL)
        return np.fromfile(out).reshape(-1, 13)


def stamp(p):
    with open(p, 'rb') as f:
        f.seek(-52, 2)
        return struct.unpack('<d', f.read(8))[0]


def score(p, evolved):
    a = state(p)
    if evolved:
        a = a[a[:, 12] < evolved]
    x, y = a[:, 0]-3, a[:, 1]-3
    R = np.hypot(x, y)
    vphi = (-y*a[:, 2]+x*a[:, 3])/R
    vr = (x*a[:, 2]+y*a[:, 3])/R
    vk = R/(R*R+EPS*EPS)**.75
    rho = a[:, 6]/a[:, 8]
    s = (R > .8) & (R < 1.2)
    return dict(t=stamp(p), cells=len(a), annulus=int(s.sum()), L1_v=float(np.mean(abs(vphi[s]-vk[s])/vk[s])),
                L1_rho=float(np.mean(abs(rho[s]-1))), vr_rms=float(np.sqrt(np.mean(vr[s]**2))),
                Lz=float(np.sum(a[:, 6]*R*vphi)), W_over_h2=float(np.max(abs(a[:, 9])/a[:, 8])),
                Umean=float(np.mean(a[s, 7]/a[s, 6])), R=R, rho=rho, vphi=vphi, vk=vk, xy=a[:, :2])


def main():
    a = [x for x in sys.argv[1:] if not x.startswith('--')]
    ev = int(sys.argv[sys.argv.index('--evolved')+1]) if '--evolved' in sys.argv else 0
    fig = sys.argv[sys.argv.index('--fig')+1] if '--fig' in sys.argv else None
    a = [x for x in a if x != fig and x != str(ev)]
    files = []
    for w in a:
        files += sorted(glob.glob(w+'/khout.*.dat'), key=stamp) if os.path.isdir(w) else [w]
    print('%9s %7s %11s %11s %11s %16s %10s %11s' % ('t', 'annulus', 'L1(v)', 'L1(rho)', 'vr rms', 'Lz evolved', '|W|/h^2', 'u mean'))
    last = None
    for f in files:
        r = score(f, ev)
        print('%9.4f %7d %11.3e %11.3e %11.3e %16.9f %10.3e %11.3e' % (r['t'], r['annulus'], r['L1_v'], r['L1_rho'], r['vr_rms'], r['Lz'], r['W_over_h2'], r['Umean']))
        last = r
    if fig and last:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from scipy.spatial import cKDTree
        n = 700
        g = 3+(np.arange(n)+.5)/n*5.4-2.7
        xx, yy = np.meshgrid(g, g)
        _, idx = cKDTree(last['xy']).query(np.c_[xx.ravel(), yy.ravel()])
        img = last['rho'][idx].reshape(n, n)
        f, ax = plt.subplots(1, 2, figsize=(11.5, 5))
        im = ax[0].imshow(img, origin='lower', extent=[.3, 5.7, .3, 5.7], cmap='viridis', vmin=0, vmax=1.3)
        ax[0].set_title('surface density, t=%.2f' % last['t']); f.colorbar(im, ax=ax[0], shrink=.85)
        ax[1].plot(last['R'], last['vphi']/last['vk']-1, '.', ms=.6, alpha=.4, rasterized=True)
        ax[1].set_xlabel('R'); ax[1].set_ylabel('v_phi / v_K - 1'); ax[1].set_ylim(-.05, .05); ax[1].axvspan(.8, 1.2, color='k', alpha=.06)
        ax[1].set_title('L1(v) in 0.8<R<1.2: %.2e' % last['L1_v'])
        f.savefig(fig, dpi=110, bbox_inches='tight'); print('saved', fig)


if __name__ == '__main__':
    main()
