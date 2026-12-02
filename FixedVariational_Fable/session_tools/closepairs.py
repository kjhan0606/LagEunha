import sys, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import cKDTree
f = sys.argv[1]; k = int(sys.argv[2]) if len(sys.argv) > 2 else 12; g = 1.4
z = ks.state(f); t = ks.stamp(f); L = 1.0; tree = cKDTree(z[:, :2] % L, boxsize=L)
dd, nn = tree.query(z[:, :2] % L, 2); d = dd[:, 1]; j = nn[:, 1]; i = np.arange(len(z))
h = np.sqrt(.5*(z[i, 8]+z[j, 8])); q = d/h; win = (abs(z[:, 0]-.5) < 1/6) & (abs(z[:, 1]-.5) < 1/6)
sel = np.where(win & (i < j) & (j[j] == i))[0]; sel = sel[np.argsort(q[sel])][:k]
P = (g-1)*z[:, 7]/z[:, 8]; rho = z[:, 6]/z[:, 8]; c = np.sqrt(g*P/rho)
print('t=%.5f  window cells %d' % (t, win.sum()))
print('%7s %7s %8s %8s %8s %8s %8s %8s %8s %8s %8s %9s %8s %8s' % ('id1', 'id2', 'd/sqV', 'vn/c', 'vt/c', 'P1', 'P2', 'rho1', 'rho2', 'V1/V2', 'm1/m2', 'dW/(d h)', 'x', 'y'))
for a in sel:
    b = j[a]; r = z[b, :2]-z[a, :2]; r -= L*np.round(r/L); n = r/d[a]; tt = np.array([-n[1], n[0]]); dv = z[b, 2:4]-z[a, 2:4]
    print('%7d %7d %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.3f %8.3f %9.3f %8.4f %8.4f' % (z[a, 12], z[b, 12], q[a], dv@n/c[a], dv@tt/c[a], P[a], P[b], rho[a], rho[b], z[a, 8]/z[b, 8], z[a, 6]/z[b, 6],
          (z[b, 9]-z[a, 9])/(d[a]*h[a]), (z[a, 0]-1/3)*3, (z[a, 1]-1/3)*3))
