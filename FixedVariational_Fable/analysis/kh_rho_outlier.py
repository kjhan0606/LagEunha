# Densest cells of a KH snapshot (rho = m/V) and the pair around each.  python3 kh_rho_outlier.py <snapshot...>
import sys, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import cKDTree
for f in sys.argv[1:]:
    S = ks.state(f); V = S[:, 8]; h = np.sqrt(np.median(V)); rho = S[:, 6]/V
    T = cKDTree(S[:, :2]); d, j = T.query(S[:, :2], 2); d = d[:, 1]; j = j[:, 1]
    s = np.abs(S[:, 9]-S[j, 9])/d**2
    print('%s t=%.3f  rho %.3f .. %.3f; cells with rho > 2.2: %d, > 2.5: %d; nearest pairs d<0.1h: %d, sigma>9.9: %d (max %.3g)' % (f.split('/')[-2], ks.stamp(f), rho.min(), rho.max(), (rho > 2.2).sum(), (rho > 2.5).sum(), (d < 0.1*h).sum(), (s > 9.9).sum(), s.max()))
    for i in np.argsort(rho)[-6:][::-1]:
        print('    id %6d rho %.3f  V/h2 %.3f  x %.4f y %.4f  u %.2e (col7 %.3e)  nearest d/h %.3f (id %d rho %.3f) sigma %.2f  W %+.2e' % (S[i, 12], rho[i], V[i]/h**2, S[i, 0], S[i, 1], S[i, 7]/S[i, 6], S[i, 7], d[i]/h, S[j[i], 12], rho[j[i]], s[i], S[i, 9]))
