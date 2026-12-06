"""Pressure / entropy of the stagnation-zone cells (Astra reply 9: is the density scatter heating or volume error?)."""
import sys, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis'); import kepler_score as ks
g = 1.4; S0 = np.array([2.0, 2.0]); ids = [64074, 64879, 64075, 64078, 64076, 63277]
for lab, f in [a.split('=', 1) for a in sys.argv[1:]]:
    s = ks.state(f); X = s[:, :2]; V = s[:, 8]; rho = s[:, 6]/V; P = (g-1)*s[:, 7]/V; K = P/rho**g; r = np.hypot(*(X-S0).T)
    far = (X[:, 0] > 1.3) & (X[:, 0] < 1.6) & (abs(X[:, 1]-2) < .3)
    print('\n=== %s t=%.3f   far upstream: rho %.4f P %.4f K %.4f (scatter of K %.1e)' % (lab, ks.stamp(f), rho[far].mean(), P[far].mean(), K[far].mean(), K[far].std()/K[far].mean()))
    for zn, m in (('zone r<0.15', r < .15), ('ring 0.15-0.30', (r >= .15) & (r < .3) & (X[:, 0] < 2.2))):
        q = lambda v: '%.4f %.4f %.4f' % tuple(np.percentile(v[m], [10, 50, 90]))
        print('  %-15s n=%d  rho p10/50/90 %s | P %s | K=P/rho^g %s' % (zn, m.sum(), q(rho), q(P), q(K)))
        c = np.corrcoef(np.log(rho[m]), np.log(K[m]))[0, 1]; cp = np.corrcoef(np.log(rho[m]), np.log(P[m]))[0, 1]
        print('  %-15s rms scatter: ln rho %.4f  ln P %.4f  ln K %.4f ; corr(ln rho, ln K) %.2f  corr(ln rho, ln P) %.2f' % ('', np.log(rho[m]).std(), np.log(P[m]).std(), np.log(K[m]).std(), c, cp))
    print('  six wall generators:   id      rho      P        K      K/K_far   m/m_far')
    for i in ids:
        k = np.where(s[:, 12] == i)[0]
        if len(k): k = k[0]; print('                      %7d %.4f %.4f %.4f %.4f %.4f' % (i, rho[k], P[k], K[k], K[k]/K[far].mean(), s[k, 6]/s[far, 6].mean()))
