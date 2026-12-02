import sys, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
g = 5/3; edges = np.array([0, .025, .05, .1, .15, .18, .2, .22, .25, .3, .36, .45])
print('%-10s' % 'r bin' + ''.join('%14s' % ('%.3f-%.3f' % (a, b)) for a, b in zip(edges[:-1], edges[1:])))
for spec in sys.argv[1:]:
    name, d = spec.split('=', 1); f = max(glob.glob(d+'/khout.*.dat'), key=ks.stamp); z = ks.state(f); t = ks.stamp(f)
    r = np.hypot(z[:, 0]-1, z[:, 1]-1); rho = z[:, 6]/z[:, 8]; P = (g-1)*z[:, 7]/z[:, 8]; K = P/rho**g; vr = ((z[:, 0]-1)*z[:, 2]+(z[:, 1]-1)*z[:, 3])/np.maximum(r, 1e-30)
    ex = np.where(r < t/3, 16., 1+t/np.maximum(r, 1e-30))
    row = lambda q: ''.join('%14s' % q(s) for s in [(r >= a) & (r < b) for a, b in zip(edges[:-1], edges[1:])])
    print('%-10s' % name + row(lambda s: '%.2f+-%.2f' % (np.average(rho[s], weights=z[s, 8]), rho[s].std()) if s.sum() else '-'))
    print('%-10s' % ' K' + row(lambda s: '%.4f' % np.average(K[s], weights=z[s, 6]) if s.sum() else '-'))
    print('%-10s' % ' |vr+1|' + row(lambda s: '%.4f' % np.mean(abs(vr[s]+(r[s] > t/3))) if s.sum() else '-'))
