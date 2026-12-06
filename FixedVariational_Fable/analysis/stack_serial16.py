# serial code of the main thread in an N-thread main-thread line profile, by routine and line: seconds and share of the solver wall time
# python3 stack_serial16.py lines.txt log [rows]
import sys, re, collections
S = []; cur = []
for l in open(sys.argv[1]):
    if l.startswith('####'): S.append(cur); cur = []
    elif l.startswith('#'):
        q = l.split(); cur.append([q[2] if len(q) > 2 else '?', ''])
    elif l.startswith('    ') and cur:
        m = re.match(r'\s+(\S+?):(\d+)', l)
        if m: cur[-1][1] = m.group(1).split('/')[-1] + ':' + m.group(2)
S = [s for s in S if any(f[0].startswith('gfs_variational_pressure_native_body') for f in s)]
SKIP = re.compile(r'^(vp_pair_q|vp_squeeze_factor|vp_cyl_pair_viscosity|vp_cyl_pair_viscosity_open|face_dp|face_dp_side|face_gravity|vp_trace_grad|shared_order|msort|qsort|__|_int_|malloc|free|calloc|memset|memcpy|sysmalloc|brk|munmap|mmap|madvise|vp_[a-z_]*$|face_jump_weight|gfs_fixed_cylinder_gap|sqrt|hypot|fmin|fmax|lrint|cbrt|exp|log|pow)')
KEEP = ('vp_incidence', 'vp_geometry', 'vp_cyl_fit_velocity', 'vp_cylinder_geometry', 'vp_J')
c = collections.Counter(); par = 0
for s in S:
    if any(f[0].startswith(('GOMP_parallel', '__kmpc_fork_call')) for f in s): par += 1; continue
    f = next((f for f in s if f[1] and (f[0].split('.')[0] in KEEP or not SKIP.match(f[0]))), s[0])
    ln = f[1].split(':'); b = '%s:%d' % (ln[0], 5*(int(ln[1])//5)) if len(ln) == 2 else f[1]
    c['%-38s %s' % (f[0].split('.')[0], b)] += 1
n = len(S); tot = n - par
print('%s: %d solver samples; serial code %.1f %% of the wall time' % (sys.argv[1].split('/')[-1], n, 100*tot/n))
for k, v in c.most_common(int(sys.argv[2]) if len(sys.argv) > 2 else 40): print('  %5.2f %%  %s' % (100*v/n, k))
