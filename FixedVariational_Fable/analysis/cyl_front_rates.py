import sys, numpy as np
from scipy.spatial import cKDTree
a = np.loadtxt(sys.argv[1]); idn, X, v, m, V, U, W, Vd, Wd, F, heat = a[:, 0], a[:, 1:3], a[:, 3:5], a[:, 5], a[:, 6], a[:, 7], a[:, 8], a[:, 9], a[:, 10], a[:, 11:13], a[:, 13]
g = 1.4; P = (g-1)*U/V; rho = m/V; c = np.sqrt(g*P/rho); h = np.sqrt(V); r = np.hypot(*(X-[2., 2.]).T); t = cKDTree(X)
d, j = t.query(X, k=9); dP = P/np.median(P[j[:, 1:]], 1)-1; acc = np.hypot(*(F/m[:, None]).T)
relax = -dP*P/(rho*c*h)     # acoustic estimate of (Vdot/V) that would remove the pressure difference
for zn, s in (('zone r<0.15', r < .15), ('ring 0.15-0.30', (r >= .15) & (r < .3) & (X[:, 0] < 2.2)), ('far upstream', (X[:, 0] > 1.3) & (X[:, 0] < 1.6) & (abs(X[:, 1]-2) < .3))):
    q = lambda x: '%9.3g %9.3g %9.3g' % tuple(np.percentile(x[s], [10, 50, 90]))
    print('%-15s n=%d  dP/P vs 8 nearest: %s | Vdot/V: %s | |a|: %s | heat/U: %s' % (zn, s.sum(), q(dP), q(Vd/V), q(acc), q(heat/U)))
    print('%-15s corr(Vdot/V, -dP) = %.2f ; rms Vdot/V %.3g ; rms acoustic estimate %.3g' % ('', np.corrcoef(Vd[s]/V[s], -dP[s])[0, 1], (Vd[s]/V[s]).std(), relax[s].std()))
print('six wall generators: id  P  dP/P  Vdot/V  acoustic-estimate  ax ay  vx vy  heat/U  nn/sqrtV  W-Wmean(nb)/V')
for i in (64074, 64879, 64075, 64078, 64076, 63277):
    k = np.where(idn == i)[0][0]
    print(' %7d %.4f %+.4f %+9.3g %+9.3g %+9.3g %+9.3g %+.4f %+.4f %+9.3g %.4f %+.3f' % (i, P[k], dP[k], Vd[k]/V[k], relax[k], F[k, 0]/m[k], F[k, 1]/m[k], v[k, 0], v[k, 1], heat[k]/U[k], d[k, 1]/h[k], (W[k]-W[j[k, 1:]].mean())/V[k]))
k = np.where(idn == 64074)[0][0]; nb = t.query_ball_point(X[k], .04)
print('all generators within 0.04 of id 64074 (%d):  id  x  y  P  rho  Vdot/V  W' % len(nb))
for q in sorted(nb, key=lambda q: np.hypot(*(X[q]-X[k]))): print('  %10d %.5f %.5f %.4f %.4f %+9.3g %+.6f' % (idn[q], X[q, 0], X[q, 1], P[q], rho[q], Vd[q]/V[q], W[q]))
