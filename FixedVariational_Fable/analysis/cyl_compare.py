#!/usr/bin/env python3
"""2D Mach-3 cylinder: fields of one or more runs against the Riemann reference at the same time.

  cyl_compare.py <time> name=<run dir or checkpoint> [name=...] [--fig out.png]

Every field is sampled on a fixed Eulerian grid with the exact Laguerre owner of each point (archived
sampler OriginalPVVariationalCylinderNoBox_20261119_v1/comparisons/wake_pressure_traction.material_field).
Regions as in VariationalCylinderFaceResponse_20261120_v1/field_error.py (bow, wake, rear wall) plus the
whole near field 1 < x < 8. Reported: RMS difference from the Riemann run and, for the near field, the
mean absolute difference relative to the Riemann mean.
"""
import glob, os, struct, sys, tempfile
from pathlib import Path
import numpy as np

R = '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research'
sys.path.insert(0, R + '/OriginalPVVariationalCylinderNoBox_20261119_v1/comparisons')
import wake_pressure_traction as W
SCRATCH = Path(os.environ.get('CYL_SCRATCH', tempfile.gettempdir()))
W.audit.HERE = SCRATCH
RIEMANN = [R + '/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/cylinder_stationary_wall_20261109_v1/' + d
           for d in ('matched800_t350025', 'matched800_t025025')]


def stamp(p):
    with open(p, 'rb') as f:
        f.seek(-52, 2)
        return struct.unpack('<d', f.read(8))[0]


def find(where, t):
    if os.path.isfile(where):
        return where
    best = None
    for d in where.split(','):
        for p in glob.glob(d + '/cylmat.*.dat'):
            dt = abs(stamp(p) - t)
            if best is None or dt < best[0]:
                best = (dt, p)
    if best is None or best[0] > float(os.environ.get('CYL_TOL', 6e-4)):
        raise SystemExit('no checkpoint within 6e-4 of t=%g in %s' % (t, where))
    return best[1]


REGIONS = dict(bow=(1.4, 2.5, 1.15, 2.85), wake=(3., 3.6, 1.7, 2.3), rear_wall=(3., 3.1, 1.875, 2.125),
               near=(1., 8., 0., 4.))


def grid(box, nx):
    x0, x1, y0, y1 = box
    dx = (x1 - x0) / nx
    ny = max(1, round((y1 - y0) / dx))
    xx, yy = np.meshgrid(x0 + (np.arange(nx) + .5) * dx, y0 + (np.arange(ny) + .5) * (y1 - y0) / ny)
    pts = np.c_[xx.ravel(), yy.ravel()]
    r = np.hypot(pts[:, 0] - 2.5, pts[:, 1] - 2.)
    return pts, r > .5 + 1e-9, (ny, nx)


def main():
    a = [x for x in sys.argv[1:] if not x.startswith('--')]
    fig = sys.argv[sys.argv.index('--fig') + 1] if '--fig' in sys.argv else None
    if fig:
        a = [x for x in a if x != fig]
    t = float(a[0])
    runs = [x.split('=', 1) for x in a[1:]]
    ref_cp = find(','.join(RIEMANN), t)
    fields = {'Riemann': W.material_field(Path(ref_cp))}
    times = {'Riemann': stamp(ref_cp)}
    for k, where in runs:
        cp = find(where, t)
        fields[k] = W.material_field(Path(cp))
        times[k] = stamp(cp)
    print('t =', {k: round(v, 6) for k, v in times.items()})
    print('%-22s %-10s %10s %10s %12s %12s' % ('run', 'region', 'rms rho', 'rms P', 'L1 rho/mean', 'L1 P/mean'))
    for region, box in REGIONS.items():
        pts, use, shape = grid(box, 700 if region == 'near' else 288)
        if region == 'bow':
            use &= np.hypot(pts[:, 0] - 2.5, pts[:, 1] - 2.) > .55
        z = {k: f(pts[use]) for k, f in fields.items()}
        for k in fields:
            if k == 'Riemann':
                continue
            d = {q: z[k][q] - z['Riemann'][q] for q in ('rho', 'pressure')}
            print('%-22s %-10s %10.5f %10.5f %12.5f %12.5f' % (
                k, region, np.sqrt(np.mean(d['rho'] ** 2)), np.sqrt(np.mean(d['pressure'] ** 2)),
                np.mean(abs(d['rho'])) / np.mean(z['Riemann']['rho']),
                np.mean(abs(d['pressure'])) / np.mean(z['Riemann']['pressure'])))
    if fig:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        box = tuple(float(v) for v in os.environ.get('CYL_FIG_BOX', '1,9,0,4').split(','))
        pts, use, shape = grid(box, 800)
        names = list(fields)
        f, ax = plt.subplots(len(names), 2, figsize=(13, max(3.1, 6.2*(box[3]-box[2])/(box[1]-box[0])) * len(names)), squeeze=False)
        for r, k in enumerate(names):
            z = fields[k](pts[use])
            for c, (q, lab, lo, hi) in enumerate((('rho', 'density', 0., 4.2), ('pressure', 'pressure', 0., 1.0))):
                img = np.full(len(pts), np.nan)
                img[use] = z[q]
                im = ax[r][c].imshow(img.reshape(shape), origin='lower', extent=box, cmap='viridis', vmin=lo, vmax=hi, aspect='equal')
                ax[r][c].set_title('%s: %s, t=%.3f' % (k, lab, times[k]), fontsize=10)
                ax[r][c].set_xticks([]); ax[r][c].set_yticks([])
                f.colorbar(im, ax=ax[r][c], shrink=.85)
        f.suptitle('2D Mach-3 flow past a fixed cylinder (800x160)')
        f.savefig(fig, dpi=110, bbox_inches='tight')
        print('saved', fig)


if __name__ == '__main__':
    main()
