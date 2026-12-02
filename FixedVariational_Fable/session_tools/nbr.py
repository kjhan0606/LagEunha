import sys, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import cKDTree
f = sys.argv[1]; pid = int(sys.argv[2]); R = float(sys.argv[3]); g = 1.4
z = ks.state(f); t = ks.stamp(f); i = np.where(z[:, 12] == pid)[0][0]; h = np.sqrt(z[i, 8]); tree = cKDTree(z[:, :2] % 1, boxsize=1)
nb = np.array(tree.query_ball_point(z[i, :2] % 1, R*h)); r = z[nb, :2]-z[i, :2]; r -= np.round(r); o = np.argsort(np.hypot(*r.T)); nb = nb[o]; r = r[o]
P = (g-1)*z[:, 7]/z[:, 8]; c = np.sqrt(g*P[i]*z[i, 8]/z[i, 6]); e = np.array([1, 1])/np.sqrt(2); p = np.array([-1, 1])/np.sqrt(2)
print('t=%.5f centre id %d at unit-square (%.4f, %.4f), sqrt(V)=%.3f h0, c=%.3f' % (t, pid, (z[i, 0]-1/3)*3, (z[i, 1]-1/3)*3, h*384, c))
print('%7s %5s %5s %9s %9s %9s %9s %8s %8s %8s %9s' % ('id', 'ix', 'iy', 'r.diag/sV', 'r.perp/sV', 'v.diag/c', 'v.perp/c', 'P', 'rho', 'V/V0', 'W/V'))
for k, q in zip(nb, r):
    idn = int(z[k, 12]); print('%7d %5d %5d %9.4f %9.4f %9.4f %9.4f %8.4f %8.4f %8.4f %9.4f' % (idn, idn % 384, idn//384, q@e/h, q@p/h, (z[k, 2:4]-z[i, 2:4])@e/c, (z[k, 2:4]-z[i, 2:4])@p/c, P[k], z[k, 6]/z[k, 8], z[k, 8]*384**2, (z[k, 9]-z[i, 9])/z[i, 8]))
