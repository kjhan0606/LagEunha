import sys, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
def last(d):
    f = sorted(glob.glob(d+"/cylmat.*.dat")+glob.glob(d+"/khout.*.dat")+glob.glob(d+"/rtout.*.dat"), key=ks.stamp)
    return f[-1]
a, b = last(sys.argv[1]), last(sys.argv[2])
A, B = ks.state(a), ks.state(b)
print('t', ks.stamp(a), ks.stamp(b), 'files', a.split('/')[-1], b.split('/')[-1], 'cells', len(A), len(B))
if A.shape == B.shape:
    ia, ib = np.argsort(A[:, 12]), np.argsort(B[:, 12])
    A, B = A[ia], B[ib]
    d = np.abs(A-B)
    print('identical' if (d == 0).all() else 'DIFFERENT', 'max |diff| per column', ' '.join('%.1e' % v for v in d.max(0)))
