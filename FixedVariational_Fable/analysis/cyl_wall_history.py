# History of the six wall generators: wall gap, spread of the cluster, speed.  python3 cyl_wall_history.py <dirs...>
import sys, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
C = np.array([2.5, 2.0]); Rc = 0.5; ids = [64074, 64076, 64075, 63277, 64879, 64078]
files = []
for d in sys.argv[1:]:
    f = sorted(glob.glob(d+'/cylmat.*.dat'), key=ks.stamp); files += f[::max(1, len(f)//6)]
h = None
print('     t      wall gap/h of the six (min .. max)   spread of the six /h   closest pair /h   angle (deg) min..max   |v| max     W min..max')
for f in files:
    S = ks.state(f); t = ks.stamp(f)
    if h is None: h = np.sqrt(np.median(S[:, 8]))
    k = [int(np.where(S[:, 12] == i)[0][0]) for i in ids if (S[:, 12] == i).any()]
    if len(k) < 6: continue
    P = S[k]; gap = (np.hypot(P[:, 0]-C[0], P[:, 1]-C[1])-Rc)/h
    D = np.hypot(P[:, None, 0]-P[None, :, 0], P[:, None, 1]-P[None, :, 1]); np.fill_diagonal(D, np.inf)
    ang = np.degrees(np.arctan2(P[:, 1]-C[1], P[:, 0]-C[0])) % 360
    print('%8.4f   %9.2e .. %9.2e      %9.2e          %9.2e      %7.2f .. %7.2f   %.2e  %+.2e .. %+.2e' % (t, gap.min(), gap.max(), np.where(np.isfinite(D), D, 0).max()/h, D.min()/h, ang.min(), ang.max(), np.hypot(P[:, 2], P[:, 3]).max(), P[:, 9].min(), P[:, 9].max()))
