import sys, glob, json, numpy as np
sys.path.insert(0, 'analysis'); import kepler_score as ks
def last(tag, fam):
    d = sorted(glob.glob('runs/%s_%s_t*' % (tag, fam)), key=lambda p: float(p.split('_t')[-1]))
    if not d: return None
    f = [x for x in glob.glob(d[-1]+'/*.dat') if x.split('.')[-2].isdigit() and 'params' not in x and 'diag' not in x]
    return max(f, key=ks.stamp) if f else None
for fam in sys.argv[1:]:
    out = fam.ljust(8)
    fa, fb, fc = last('al', fam), last('b6', fam), last('k8', fam)
    if not fb: print(out, 'missing'); continue
    B = ks.state(fb); B = B[np.argsort(B[:, 12])]; rb = B[:, 6]/B[:, 8]
    for nm, f in (('al', fa), ('k8', fc)):
        if not f: out += ' | %s -' % nm; continue
        A = ks.state(f); A = A[np.argsort(A[:, 12])]
        if A.shape != B.shape or (A[:, 12] != B[:, 12]).any(): out += ' | %s vs b6: different cell set (%d, %d) t %.4f %.4f' % (nm, len(A), len(B), ks.stamp(f), ks.stamp(fb)); continue
        ra = A[:, 6]/A[:, 8]; w = B[:, 8]
        out += ' | %s vs b6 (t %.4g): %s, L1 rho %.2e, max %.2e, L1 |v| %.2e' % (nm, ks.stamp(f), 'identical' if (A == B).all() else 'differs', (w*abs(ra-rb)).sum()/(w*rb).sum(), abs(ra/rb-1).max(), (w*np.hypot(*(A[:, 2:4]-B[:, 2:4]).T)).sum()/w.sum())
    print(out)
