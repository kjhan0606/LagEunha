import sys, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import cKDTree
ids = [int(v) for v in sys.argv[1].split(',')]; files = sorted(sys.argv[2:], key=ks.stamp); g = 1.4
print('%8s %8s %8s %9s %9s %9s %9s %9s %9s %9s %9s %9s %9s' % ('t', 'd/h', 'd/sqV', 'vn/c', 'vt/c', 'fit vn/c', 'fit vt/c', 'div h/c', 'P1', 'P2', 'rho1', 'rho2', 'dW/(d h)'))
for f in files:
    z = ks.state(f); t = ks.stamp(f); o = np.argsort(z[:, 12]); i, j = o[ids[0]], o[ids[1]]; assert z[i, 12] == ids[0] and z[j, 12] == ids[1]
    L = 1.0; r = z[j, :2]-z[i, :2]; r -= L*np.round(r/L); d = np.hypot(*r); n = r/d; tt = np.array([-n[1], n[0]])
    h = np.sqrt(.5*(z[i, 8]+z[j, 8])); dv = z[j, 2:4]-z[i, 2:4]
    P = (g-1)*z[:, 7]/z[:, 8]; c = np.sqrt(g*P[i]/(z[i, 6]/z[i, 8]))
    tree = cKDTree(z[:, :2] % L, boxsize=L); mid = (z[i, :2]+.5*r) % L
    nb = np.array(tree.query_ball_point(mid, 3.5*h)); X = z[nb, :2]-mid; X -= L*np.round(X/L)
    A = np.c_[np.ones(len(nb)), X]; cx = np.linalg.lstsq(A, z[nb, 2], rcond=None)[0]; cy = np.linalg.lstsq(A, z[nb, 3], rcond=None)[0]
    G = np.array([cx[1:], cy[1:]]); fv = G @ r
    print('%8.5f %8.4f %8.4f %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f %9.3f  nb=%d  pos=(%.4f,%.4f) G=[%.2f %.2f; %.2f %.2f]' % (t, d*384, d/h, dv@n/c, dv@tt/c, fv@n/c, fv@tt/c, (G[0, 0]+G[1, 1])*h/c,
          P[i], P[j], z[i, 6]/z[i, 8], z[j, 6]/z[j, 8], (z[j, 9]-z[i, 9])/(d*h), len(nb), mid[0], mid[1], *G.ravel()))
