# per parallel region: share of the samples and mean number of running threads (analysis/sample_threads_lines.sh output)
# python3 stack_regions.py lines.txt threads
import sys, re, collections
S = []; cur = []
for l in open(sys.argv[1]):
    if l.startswith('####'): S.append((int(l.split()[1]), cur)); cur = []
    elif l.startswith('#'):
        p = l.split(); cur.append([p[2] if len(p) > 2 else '?', ''])
    elif l.startswith('    ') and cur:
        m = re.match(r'\s+(\S+?):(\d+)', l)
        if m: cur[-1][1] = m.group(1).split('/')[-1] + ':' + m.group(2)
nt = int(sys.argv[2])
S = [x for x in S if any(f[0].startswith('gfs_variational_pressure_native_body') for f in x[1])]
n = len(S); D = collections.defaultdict(list)
for r, s in S:
    k = None
    for a, f in enumerate(s):
        if '_omp_fn' in f[0]: k = f[0].split('.')[0] + ' ' + f[1].split(':')[0] + ' [region ' + f[0].split('.')[-1] + ']'; break
        if f[0].startswith(('GOMP_parallel', '__kmpc_fork')):      # the main thread waits at the end of the region
            c = s[a+1] if a+1 < len(s) else ['?', '']; k = 'WAIT at the end of a region in ' + c[0].split('.')[0] + ' ' + c[1]; break
    if k is None:
        own = next((f for f in s if f[1]), s[0]); k = 'serial: ' + next((f[0].split('.')[0] for f in s if f[0].split('.')[0] in
              ('face_response_rhs_body', 'material_fraction_response', 'gfs_vp_block_kdk', 'gfs_vp_region_build', 'gfs_vp_region_evaluate', 'vp_geometry', 'gfs_var_pressure_evaluate_trial', 'gfs_variational_pressure_native_body')), own[0])
    D[k].append(r)
print('%s: %d solver samples, mean running %.1f of %d' % (sys.argv[1].split('/')[-1], n, sum(r for r, s in S)/n, nt))
print('   share  running  lost core share   where the main thread is')
for k, v in sorted(D.items(), key=lambda x: -len(x[1])*(nt-sum(x[1])/len(x[1])))[:28]:
    print('  %5.1f %%  %5.1f   %5.1f %%   %s' % (100*len(v)/n, sum(v)/len(v), 100*len(v)*(nt-sum(v)/len(v))/(n*nt), k))
