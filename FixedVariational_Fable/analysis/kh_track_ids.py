# Track given cells of KH runs: density, internal energy per mass, entropy function E V^(g-1) (relative to the first dump).
# python3 kh_track_ids.py <id,id,...> <snapshot...>
import sys, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import cKDTree
ids = [int(x) for x in sys.argv[1].split(',')]; g = 5/3; A0 = {}
for f in sorted(sys.argv[2:], key=ks.stamp):
    S = ks.state(f); h = np.sqrt(np.median(S[:, 8])); T = cKDTree(S[:, :2]); out = '%-16s t=%.4f ' % (f.split('/')[-2], ks.stamp(f))
    for i in ids:
        k = int(np.where(S[:, 12] == i)[0][0]); d, j = T.query(S[k, :2], 2); j = j[1]; d = d[1]
        A = S[k, 7]*S[k, 8]**(g-1); A0.setdefault(i, A)
        out += ' | %d rho %.3f A/A0 %.3f d/h %.3f s %.1f' % (i, S[k, 6]/S[k, 8], A/A0[i], d/h, abs(S[k, 9]-S[j, 9])/d**2)
    print(out)
