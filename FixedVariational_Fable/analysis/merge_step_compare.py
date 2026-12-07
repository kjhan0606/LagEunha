# State right after a merge step against the same step without merging: volume and pressure of the merged cells,
# volume change of all other cells.  python3 merge_step_compare.py <no-merge run> <merge run> [<merge run> ...]
import sys, re, numpy as np, glob
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
g = 5/3
B = ks.state(max(glob.glob(sys.argv[1]+'/cylmat.*.dat'), key=ks.stamp)); ib = {int(i): k for k, i in enumerate(B[:, 12])}
print('run            groups | merged cells: max |V/sum-1|  max |P/P_before-1| | other cells: max |dV/V|  rms dV/V of cells changed > 1e-4   > 1e-2   > 1e-3')
for run in sys.argv[2:]:
    A = ks.state(max(glob.glob(run+'/cylmat.*.dat'), key=ks.stamp)); ia = {int(i): k for k, i in enumerate(A[:, 12])}; par = {}
    def find(x):
        while par.get(x, x) != x: x = par[x]
        return x
    for l in open(run+'/log', errors='replace'):
        m = re.match(r'\[CYLINDER_MERGE\] t=\S+ ids (\d+) (\d+) at .* masses (\S+) (\S+)', l)
        if m:
            a, b, ma, mb = int(m[1]), int(m[2]), float(m[3]), float(m[4]); s, d = (a, b) if ma >= mb else (b, a); par[find(d)] = find(s)
    grp = {}
    for x in list(par)+list(par.values()): grp.setdefault(find(x), set()).add(x)
    gone = set(); rv = []; rp = []
    for s, mem in grp.items():
        gone |= mem; k = ia[s]; kb = [ib[m] for m in mem]; rv.append(A[k, 8]/B[kb, 8].sum()-1)
        rp.append((A[k, 7]/A[k, 8])/np.mean(B[kb, 7]/B[kb, 8])-1)
    common = [i for i in ia if i in ib and i not in gone]; ka = np.array([ia[i] for i in common]); kb = np.array([ib[i] for i in common]); dv = abs(A[ka, 8]/B[kb, 8]-1)
    ch = dv[dv > 1e-4]
    print('%-14s %3d    |        %.4f                 %.4f        |      %.4f              %.4f (%d cells)          %3d      %3d' % (run.split('/')[-1], len(grp), np.abs(rv).max(), np.abs(rp).max(), dv.max(), np.sqrt((ch**2).mean()) if len(ch) else 0, len(ch), (dv > 1e-2).sum(), (dv > 1e-3).sum()))
