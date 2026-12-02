import sys, numpy as np
from scipy.spatial import Delaunay
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
import lag3d_io
F = '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/'
Rs = 0.09588235700884869
for name in ['sedov3d_dyncd8_NABS2/snap_000001', 'sedov3d_dyncd8_NABS2/snap_000002', 'sedov3d_cd15_k9_local/snap_000002']:
    d, m = lag3d_io.read_l3d(F + name + '.l3d'); g = m['gamma']
    rho = lag3d_io.density(d); P = (g - 1) * rho * d['u']; cs = np.sqrt(g * P / rho)
    x = np.c_[d['x'], d['y'], d['z']]; v = np.c_[d['vx'], d['vy'], d['vz']]
    c0 = np.average(x, axis=0, weights=d['mass'] * d['u'])
    R = Rs * (m['time'] / 0.002)**0.4
    rr = np.linalg.norm(x - c0, axis=1) / R
    sel = np.nonzero((rr > .5) & (rr < 1.5))[0]
    tri = Delaunay(x[sel])
    e = set()
    for s in tri.simplices:
        for a in range(4):
            for b in range(a + 1, 4):
                i, j = sel[s[a]], sel[s[b]]
                e.add((min(i, j), max(i, j)))
    e = np.array(sorted(e)); i, j = e[:, 0], e[:, 1]
    r = x[j] - x[i]; dist = np.linalg.norm(r, axis=1); n = r / dist[:, None]
    keep = dist < 2.0 / 64; i, j, n = i[keep], j[keep], n[keep]
    J = P[i] - P[j]
    closing = np.maximum(0, ((v[i] - v[j]) * n).sum(1))
    zi, zj = rho[i] * cs[i], rho[j] * cs[j]
    cstar = np.maximum(cs[i], cs[j])
    Zi, Zj = rho[i] * (cstar + closing), rho[j] * (cstar + closing)   # HLLC-Davis impedances of the reference
    Zac = zi + zj; Zd = Zi + Zj
    q = J**2 / Zac                    # acoustic slip heat per unit area (production law)
    low = np.where(P[i] < P[j], 0, 1)  # index of the lower-pressure (compressed) side
    share_ac_low = np.where(low == 0, zi, zj) / Zac
    share_d_low = np.where(low == 0, Zi, Zj) / Zd
    w = q / q.sum()
    rbar = .5 * (rr[i] + rr[j])
    print('%s t=%.4g faces=%d' % (name, m['time'], len(i)))
    for lo, hi in ((.5, .85), (.85, .95), (.95, 1.0), (1.0, 1.05), (1.05, 1.5)):
        s = (rbar >= lo) & (rbar < hi)
        if not s.any(): continue
        ws = w[s]
        print('  r/R [%.2f,%.2f): slip-heat fraction %.3f | heat-weighted Z_davis/Z_acoustic %.2f | share to compressed side: acoustic %.2f, Davis %.2f' % (
            lo, hi, ws.sum(), np.sum(ws * Zd[s] / Zac[s]) / ws.sum(), np.sum(ws * share_ac_low[s]) / ws.sum(), np.sum(ws * share_d_low[s]) / ws.sum()))
