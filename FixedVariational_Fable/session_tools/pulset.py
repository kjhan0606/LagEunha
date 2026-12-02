import sys, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
ids = [527, 528]; every = int(sys.argv[1]); g = 1.4
for run in sys.argv[2:]:
    files = sorted(glob.glob(run+'/khout.*.dat'), key=ks.stamp)[::every]; print('==', run)
    print('%7s %9s %9s %9s %8s %9s %9s %9s %9s %10s' % ('t', 'dx/dx0', 'dy/dy0', 'd/d0', 'angle', 'rho pair', '1/rho', 'vn/c', 'vt/c', 'dW/(d h)'))
    for k, f in enumerate(files):
        z = ks.state(f); t = ks.stamp(f); o = np.argsort(z[:, 12]); i, j = o[ids[0]], o[ids[1]]
        r = z[j, :2]-z[i, :2]; r -= np.round(r); d = np.hypot(*r); n = r/d; tt = np.array([-n[1], n[0]]); h = np.sqrt(.5*(z[i, 8]+z[j, 8]))
        rho = (z[i, 6]+z[j, 6])/(z[i, 8]+z[j, 8]); P = (g-1)*z[:, 7]/z[:, 8]; c = np.sqrt(g*P[i]/(z[i, 6]/z[i, 8])); dv = z[j, 2:4]-z[i, 2:4]
        if k == 0: r0 = r.copy(); d0 = d; rho0 = rho
        print('%7.3f %9.4f %9.4f %9.4f %8.2f %9.4f %9.4f %9.4f %9.4f %10.4f' % (t, r[0]/r0[0], r[1]/r0[1], d/d0, np.degrees(np.arctan2(n[1], n[0])), rho, rho0/rho, dv@n/c, dv@tt/c, (z[j, 9]-z[i, 9])/(d*h)))
