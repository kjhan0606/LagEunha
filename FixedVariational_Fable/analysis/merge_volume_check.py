# Does the weight of a merged generator give it the volume of the cells it replaced?
# python3 merge_volume_check.py <merge run dir> <run dir without merging (same start)>
import sys, re, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
from scipy.spatial import cKDTree
A, B = sys.argv[1:3]; g = 5/3
par = {}
def find(x):
    while par.get(x, x) != x: x = par[x]
    return x
ev = []
for l in open(A+'/log', errors='replace'):
    m = re.match(r'\[CYLINDER_MERGE\] t=(\S+) ids (\d+) (\d+) at .* masses (\S+) (\S+)', l)
    if m:
        t, a, b, ma, mb = float(m[1]), int(m[2]), int(m[3]), float(m[4]), float(m[5]); s, d = (a, b) if ma >= mb else (b, a)
        par[find(d)] = find(s); ev.append((t, a, b))
groups = {}
for x in set(i for e in ev for i in e[1:]): groups.setdefault(find(x), []).append(x)
fa = sorted(glob.glob(A+'/cylmat.*.dat'), key=ks.stamp); fb = sorted(glob.glob(B+'/cylmat.*.dat'), key=ks.stamp)
S0 = ks.state(fb[0]); i0 = {int(i): k for k, i in enumerate(S0[:, 12])}; h = np.sqrt(np.median(S0[:, 8]))
print('start state t=%.4f; merged groups: %d' % (ks.stamp(fb[0]), len(groups)))
for f in fa[1:4]:
    t = ks.stamp(f); S = ks.state(f); ia = {int(i): k for k, i in enumerate(S[:, 12])}
    fbt = min(fb, key=lambda p: abs(ks.stamp(p)-t)); Sb = ks.state(fbt); ib = {int(i): k for k, i in enumerate(Sb[:, 12])}
    T = cKDTree(S[:, :2]); P = (g-1)*S[:, 7]/S[:, 8]; Pb = (g-1)*Sb[:, 7]/Sb[:, 8]
    print('\n t=%.4f (no-merge state t=%.4f)   merged cell: n, V/h2 | sum of the replaced cells: at start, in the no-merge run now | ratio | rho | P / mean P of 8 nearest | same ratio without merging (mean of the group)' % (t, ks.stamp(fbt)))
    for s, mem in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        if s not in ia or any(m not in i0 for m in mem): continue
        if max(e[0] for e in ev if find(e[1]) == s) > t: continue
        k = ia[s]; V = S[k, 8]; V0 = sum(S0[i0[m], 8] for m in mem); Vb = sum(Sb[ib[m], 8] for m in mem if m in ib)
        d, j = T.query(S[k, :2], 9); pn = P[j[1:]].mean()
        kb = [ib[m] for m in mem if m in ib]; Tb = cKDTree(Sb[:, :2]); rb = []
        for q in kb:
            dd, jj = Tb.query(Sb[q, :2], 9+len(mem)); jj = [x for x in jj if x not in kb][:8]; rb.append(Pb[q]/Pb[jj].mean())
        print('   id %9d n %d  V %.3f | %.3f  %.3f | %.3f | rho %.4f | P ratio %.4f | %.4f   at (%.3f,%.3f) W %+.3e' % (s, len(mem), V/h**2, V0/h**2, Vb/h**2, V/Vb, S[k, 6]/V, P[k]/pn, np.mean(rb), S[k, 0], S[k, 1], S[k, 9]))
