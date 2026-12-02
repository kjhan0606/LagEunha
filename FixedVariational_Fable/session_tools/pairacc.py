import sys, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import cKDTree
g = 1.4; L = 1.0; bins = [0, .05, .1, .2, .3, .5, .8, 1.2]
for f in sys.argv[1:]:
    z = ks.state(f); t = ks.stamp(f); x = z[:, :2] % L; tree = cKDTree(x, boxsize=L)
    dd, nn = tree.query(x, 2); d = dd[:, 1]; j = nn[:, 1]; i = np.arange(len(z)); h = np.sqrt(.5*(z[i, 8]+z[j, 8])); q = d/h
    win = (abs(z[:, 0]-.5) < 1/6) & (abs(z[:, 1]-.5) < 1/6)
    P = (g-1)*z[:, 7]/z[:, 8]; rho = z[:, 6]/z[:, 8]; c = np.sqrt(g*P/rho)
    r = x[j]-x; r -= L*np.round(r/L); n = r/d[:, None]; tt = np.c_[-n[:, 1], n[:, 0]]
    dv = z[j, 2:4]-z[:, 2:4]; da = z[j, 4:6]-z[:, 4:6]
    vn = (dv*n).sum(1)/c; vt = (dv*tt).sum(1)/c; an = (da*n).sum(1)*h/c**2; at = (da*tt).sum(1)*h/c**2
    shocked = win & (rho > 1.05*np.array([.138]).max()) & (abs(P-1.5) > 1e-3)
    print(f, 't=%.5f' % t)
    print('%12s %6s %9s %9s %9s %9s %11s %11s %11s' % ('d/sqV', 'n', 'rms vn/c', 'rms vt/c', '<an>', 'rms an', 'damp n', 'damp t', '|dP|/P'))
    for a, b in zip(bins[:-1], bins[1:]):
        s = shocked & (q >= a) & (q < b) & (i < j) | shocked & (q >= a) & (q < b) & (j[j] != i)
        if s.sum() < 2: continue
        print('[%4.2f,%4.2f) %6d %9.4f %9.4f %+9.3f %9.3f %+11.3f %+11.3f %11.4f' % (a, b, s.sum(), np.sqrt((vn[s]**2).mean()), np.sqrt((vt[s]**2).mean()), an[s].mean(), np.sqrt((an[s]**2).mean()),
              -(an[s]*vn[s]).sum()/(vn[s]**2).sum(), -(at[s]*vt[s]).sum()/(vt[s]**2).sum(), np.mean(abs(P[j[s]]-P[s])/P[s])))
