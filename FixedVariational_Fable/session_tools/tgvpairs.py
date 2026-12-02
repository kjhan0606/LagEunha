import sys, glob, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common'); import lag3d_io
L = 2*np.pi
for d in sys.argv[1:]:
    print('==', d)
    for f in sorted(glob.glob(d+'/snap_*.l3d')):
        q, m = lag3d_io.read_l3d(f); x = np.c_[q['x'], q['y'], q['z']] % L; h = L/round(len(x)**(1/3))
        dd, nn = cKDTree(x, boxsize=L).query(x, 2); r = dd[:, 1]/h
        print('t=%.2f  nearest-neighbour distance / h: min %.3f  1%% %.3f  median %.3f   cells below 0.5: %d  below 0.3: %d' % (float(m['time']), r.min(), np.quantile(r, .01), np.median(r), (r < .5).sum(), (r < .3).sum()))
