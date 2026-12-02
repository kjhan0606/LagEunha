import sys, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import cKDTree
g = 5/3
for spec in sys.argv[1:]:
    name, d = spec.split('=', 1); f = max(glob.glob(d+'/khout.*.dat'), key=ks.stamp); z = ks.state(f); t = ks.stamp(f)
    with open(f, 'rb') as fh:
        import struct; fh.seek(-52, 2); ft = struct.unpack('<d12xiiddd', fh.read(52)); Lx, Ly = ft[3], ft[4]
    x = np.c_[z[:, 0] % Lx, z[:, 1] % Ly]; dd, nn = cKDTree(x, boxsize=(Lx, Ly)).query(x, 2); j = nn[:, 1]; q = dd[:, 1]/np.sqrt(.5*(z[:, 8]+z[j, 8]))
    rho = z[:, 6]/z[:, 8]; P = (g-1)*z[:, 7]/z[:, 8]; hi = np.argsort(rho)[-6:][::-1]
    print('%-8s t=%.3f cells %d  rho>2.6: %d  rho>3: %d  rho<0.9: %d   pairs d/sqrtV<0.2: %d  <0.1: %d  min %.4f   P range [%.3f, %.3f]' % (name, t, len(z), (rho > 2.6).sum(), (rho > 3).sum(), (rho < .9).sum(), (q < .2).sum()//2, (q < .1).sum()//2, q.min(), P.min(), P.max()))
    for i in hi[:4]:
        print('    rho %.3f P %.3f m/m_med %.2f  nearest d/sqrtV %.3f  partner rho %.3f P %.3f' % (rho[i], P[i], z[i, 6]/np.median(z[:, 6]), q[i], rho[j[i]], P[j[i]]))
