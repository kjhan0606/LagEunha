"""3D glass Sedov t=0.002 shell density on a VOLUME raster (Fable review 2026-11-26): random points in
0.7-1.2 R are assigned to their power-diagram owner (48 nearest generators, weights from snap.weights),
so cells whose generator sits off-centre are counted where the cell is. Also: generator-radius binning
(as analysis/sedov_compare.py), fraction of shell generators outside their own cell.
Usage: sedov3d_raster.py name=rundir ...   (Riemann reference always first)"""
import sys, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
import lag3d_io
C = '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/'
F = '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/'
runs = {'riemann': C + 'Sedov3DRiemann_20261120_v1/output_validation/mean_trace/paper-cost-glass-475530/snap_000002'}
for arg in sys.argv[1:]:
    k_, d_ = arg.split('=', 1); runs[k_] = d_.rstrip('/') + '/snap_000002'
Rs = 0.09588235700884869
edges = np.linspace(.7, 1.2, 9) * Rs
rng = np.random.default_rng(1)
npts = 1500000
u = rng.random(npts)
rad = (edges[0]**3 + u * (edges[-1]**3 - edges[0]**3))**(1/3)
dirs = rng.normal(size=(npts, 3)); dirs /= np.linalg.norm(dirs, axis=1)[:, None]
for k, p in runs.items():
    try:
        d, m = lag3d_io.read_l3d(p + '.l3d')
        W = np.fromfile(p + '.weights', '<f8')
    except Exception as e:
        print(k, 'missing', e); continue
    rho = lag3d_io.density(d)
    x = np.c_[d['x'], d['y'], d['z']]
    c = np.average(x, axis=0, weights=d['mass'] * d['u'])
    h = 1 / 64.
    tree = cKDTree(x)
    # generator-radius binning (as analysis/sedov_compare.py)
    rr = np.linalg.norm(x - c, axis=1); V = d['mass'] / rho
    gen = []
    for a, b in zip(edges[:-1], edges[1:]):
        s = (rr >= a) & (rr < b); gen.append(np.sum(d['mass'][s]) / np.sum(V[s]))
    # volume raster: power owner of each sample point
    y = c + dirs * rad[:, None]
    kk = 48
    dist, idx = tree.query(y, k=kk)
    pw = dist**2 - W[idx]
    own = idx[np.arange(npts), pw.argmin(1)]
    # sanity: owner should not be the k-th (farthest) neighbour
    far = (pw.argmin(1) == kk - 1).sum()
    lab = np.digitize(rad, edges) - 1
    ras = [float(np.mean(rho[own[lab == b]])) for b in range(8)]
    # generator outside own cell: depth = max_i (W_i-W_j)/(2d) - d/2 over 24 NN
    dd, ii = tree.query(x, k=25); dd = dd[:, 1:]; ii = ii[:, 1:]
    depth = ((W[ii] - W[:, None]) / (2 * dd) - dd / 2).max(1)
    sh = (rr >= edges[0]) & (rr < edges[-1])
    outside = depth > 0
    # cell centroid estimate from raster points, for shell cells hit by samples
    cnt = np.bincount(own, minlength=len(x)).astype(float)
    cen = np.stack([np.bincount(own, weights=y[:, q], minlength=len(x)) for q in range(3)], 1)
    hit = cnt >= 30
    cen[hit] /= cnt[hit][:, None]
    off = cen[hit] - x[hit]
    er = (x[hit] - c) / np.linalg.norm(x[hit] - c, axis=1)[:, None]
    off_r = (off * er).sum(1)
    print('%-9s far=%d  gen-binned: %s' % (k, far, ' '.join('%.3f' % v for v in gen)))
    print('%-9s          raster   : %s' % ('', ' '.join('%.3f' % v for v in ras)))
    print('%-9s shell cells=%d outside own cell=%.1f%%  depth/h (outside) mean=%.3f max=%.3f | centroid-generator radial offset/h over %d sampled cells: mean=%+.3f rms=%.3f' % (
        '', sh.sum(), 100 * outside[sh].mean(), (depth[sh & outside] / h).mean() if (sh & outside).any() else 0,
        (depth[sh] / h).max(), hit.sum(), off_r.mean() / h, np.sqrt((off_r**2).mean()) / h))
