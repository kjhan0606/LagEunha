# line-level summary of analysis/sample_threads_lines.sh output (eu-stack -s): serial code of the main thread
# python3 stack_lines.py lines.txt
import sys, re, collections
S = []; cur = []
for l in open(sys.argv[1]):
    if l.startswith('####'): S.append((int(l.split()[1]), cur)); cur = []
    elif l.startswith('#'):
        p = l.split(); cur.append([p[2] if len(p) > 2 else '?', ''])
    elif l.startswith('    ') and cur:
        m = re.match(r'\s+(\S+?):(\d+)', l)
        if m: cur[-1][1] = m.group(1).split('/')[-1] + ':' + m.group(2)
S = [x for x in S if any(f[0].startswith('gfs_variational_pressure_native_body') for f in x[1])]   # the solver only
n = len(S)
par = lambda s: any('_omp_fn' in f[0] or f[0].startswith('GOMP_parallel') or f[0].startswith('__kmp') for f in s)
ser = [x for x in S if not par(x[1])]
print('%s: solver samples %d, serial %d (%.0f %%), mean running threads in parallel regions %.1f' %
      (sys.argv[1].split('/')[-1], n, len(ser), 100*len(ser)/n, sum(r for r, s in S if par(s))/max(1, n-len(ser))))
A = ('face_response_rhs_body', 'material_fraction_response', 'gfs_vp_block_kdk', 'gfs_variational_pressure_native_body', 'gfs_vp_region_build', 'gfs_var_pressure_evaluate_trial')
c = collections.Counter()
for r, s in ser:
    inner = next((f for f in s if f[1] and not f[1].startswith(('mpl', 'c_binding', 'initthread'))), s[0])
    anch = next((f for f in s if f[0].split('.')[0] in A), None)
    k = '%s %s' % (inner[0].split('.')[0], inner[1])
    if anch is not None and anch is not inner: k += '   <- %s %s' % (anch[0].split('.')[0], anch[1])
    c[k] += 1
for k, v in c.most_common(45): print('  %5.1f %%  %s' % (100*v/n, k))
