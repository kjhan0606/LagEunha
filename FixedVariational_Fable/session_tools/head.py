import sys, struct, numpy as np
sys.path.insert(0, 'analysis'); import kepler_score as ks
from final_density_maps import rho_map
n = 800; g = (np.arange(n)+.5)/n; R = np.load('analysis/riemann2d_ref/config3_n800.npz')['rho']
def rep(name, M):
    d = np.diagonal(M); s = g*np.sqrt(2); i = np.argmax(d > .42); j = np.argmax(d); k = np.where((s > .63) & (s < .70))[0]
    print('%-22s head (rho > 0.42) at s = %.3f   peak %.3f at s = %.3f   mean density for 0.63 < s < 0.70: %.3f   min there %.3f' % (name, s[i], d[j], s[j], d[k].mean(), d[k].min()))
rep('reference 800', R)
for m in (128, 174):
    e = np.load('analysis/riemann2d_ref/config3_n%d.npz' % m)['rho']; ix = np.minimum((g*m).astype(int), m-1); rep('Eulerian %d' % m, e[np.ix_(ix, ix)])
for name, p in (('variational (split)', 'runs/rp3r_n128_ms2_var_t0.1/khout.000418.dat'), ('Riemann operator', 'runs/rp3r_n128_riemann_t0.1/khout.002252.dat')):
    z = ks.state(p); z[:, :2] *= 3; z[:, [6, 8, 9]] *= 9; rep(name, rho_map(z, 1, 2, 1, 2, n, (3., 3.)))
