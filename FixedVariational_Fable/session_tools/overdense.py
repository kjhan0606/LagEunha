import sys, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
import lag3d_io
C = '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/'
F = '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/'
runs = {
 'riemann': C + 'Sedov3DRiemann_20261120_v1/output_validation/mean_trace/paper-cost-glass-475530/snap_000002',
 'k1_NABS2': F + 'sedov3d_dyncd8_NABS2/snap_000002',
 'k9': F + 'sedov3d_cd15_k9_local/snap_000002',
 'k9_fit': F + 'sedov3d_cd15_k9_fit_local/snap_000002',
}
Rs = 0.09588235700884869; h = 1 / 64.
for k, p in runs.items():
    d, m = lag3d_io.read_l3d(p + '.l3d'); W = np.fromfile(p + '.weights', '<f8')
    g = m['gamma']; rho = lag3d_io.density(d); P = (g - 1) * rho * d['u']; K = P / rho**g
    x = np.c_[d['x'], d['y'], d['z']]; c = np.average(x, axis=0, weights=d['mass'] * d['u'])
    rr = np.linalg.norm(x - c, axis=1) / Rs
    tree = cKDTree(x); dd, ii = tree.query(x, k=25); dd = dd[:, 1:]; ii = ii[:, 1:]
    viol = (W[ii] - W[:, None]) / (2 * dd) - dd / 2       # >0: generator of row cell lies beyond plane of neighbour
    outside = viol.max(1) > 0
    # neighbour generator intruding into this cell: plane (i,j) with W_i - W_j > d^2, i = this cell
    intr = ((W[:, None] - W[ii]) / (2 * dd) - dd / 2) > 0
    hosts = intr.any(1)
    od = rho > 4
    # entropy relative to shell cells at similar radius
    sh = (rr > .7) & (rr < 1.2)
    bins = np.linspace(.7, 1.2, 11); lab = np.digitize(rr, bins) - 1
    lnK = np.log(K); med = np.zeros(len(x))
    for b in range(10):
        s = sh & (lab == b)
        if s.any(): med[s] = np.median(lnK[s])
    dK = lnK - med
    print('%-9s rho>4: %4d  r/R of them: %s  frac own gen outside: %.2f  frac hosting an intruder: %.2f  median dlnK: %+.2f | shell: outside %.2f hosts %.2f' % (
        k, od.sum(), np.array2string(np.percentile(rr[od], [10, 50, 90]), precision=3) if od.any() else '-',
        outside[od].mean() if od.any() else 0, hosts[od].mean() if od.any() else 0, np.median(dK[od]) if od.any() else 0,
        outside[sh].mean(), hosts[sh].mean()))
    # pair geometry of the hosted intrusions in the shell: is the intruder displaced along the radial direction?
    s = sh & hosts
    if s.any():
        rows, cols = np.nonzero(intr[s]); src = np.nonzero(s)[0][rows]; dst = ii[src, cols]
        nvec = x[dst] - x[src]; nvec /= np.linalg.norm(nvec, axis=1)[:, None]
        er = (x[src] - c); er /= np.linalg.norm(er, axis=1)[:, None]
        v = np.c_[d['vx'], d['vy'], d['vz']]; dv = v[dst] - v[src]
        cos_r = np.abs((nvec * er).sum(1))
        closing = -(dv * nvec).sum(1); tang = np.linalg.norm(dv - (dv * nvec).sum(1)[:, None] * nvec, axis=1)
        print('          intrusions in shell: %d  |cos(n,radial)| median %.2f  closing/|dv_t| median %.2f  intruder outward of host: %.2f' % (
            len(src), np.median(cos_r), np.median(closing / np.maximum(tang, 1e-30)),
            np.mean(np.linalg.norm(x[dst] - c, axis=1) > np.linalg.norm(x[src] - c, axis=1))))
