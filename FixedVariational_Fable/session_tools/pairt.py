import sys, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
ids = [int(v) for v in sys.argv[1].split(',')]; every = int(sys.argv[2]); files = sorted(glob.glob(sys.argv[3]+'/khout.*.dat'), key=ks.stamp)[::every]; g = 1.4
print('%8s %9s %8s %9s %9s %9s %9s %9s %9s %9s %10s %9s' % ('t', 'd/sqV', 'angle', 'vn/c', 'vt/c', 'an h/c2', 'at h/c2', 'P1', 'P2', 'V1/V2', 'dW/(d sqV)', 'rms v/c'))
for f in files:
    z = ks.state(f); t = ks.stamp(f); o = np.argsort(z[:, 12]); i, j = o[ids[0]], o[ids[1]]
    r = z[j, :2]-z[i, :2]; r -= np.round(r); d = np.hypot(*r); n = r/d; tt = np.array([-n[1], n[0]]); h = np.sqrt(.5*(z[i, 8]+z[j, 8]))
    P = (g-1)*z[:, 7]/z[:, 8]; c = np.sqrt(g*P[i]/(z[i, 6]/z[i, 8])); dv = z[j, 2:4]-z[i, 2:4]; da = z[j, 4:6]-z[i, 4:6]
    print('%8.4f %9.5f %8.2f %9.5f %9.5f %9.4f %9.4f %9.5f %9.5f %9.4f %10.4f %9.5f' % (t, d/h, np.degrees(np.arctan2(n[1], n[0])), dv@n/c, dv@tt/c, da@n*h/c**2, da@tt*h/c**2, P[i], P[j], z[i, 8]/z[j, 8],
          (z[j, 9]-z[i, 9])/(d*h), np.sqrt((z[:, 2:4]**2).sum(1).mean())/c))
