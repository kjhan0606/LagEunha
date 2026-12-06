# serial code of the main thread in a 1-thread line profile, by function and line (share of the solver time)
# python3 stack_serial.py lines1.txt [rows]
import sys, re, collections
sys.argv_keep = sys.argv
S = []; cur = []
for l in open(sys.argv[1]):
    if l.startswith('####'): S.append(cur); cur = []
    elif l.startswith('#'):
        q = l.split(); cur.append([q[2] if len(q) > 2 else '?', ''])
    elif l.startswith('    ') and cur:
        m = re.match(r'\s+(\S+?):(\d+)', l)
        if m: cur[-1][1] = m.group(1).split('/')[-1] + ':' + m.group(2)
S = [s for s in S if any(f[0].startswith('gfs_variational_pressure_native_body') for f in s)]
SKIP = re.compile(r'^(vp_pair_q|vp_squeeze_factor|vp_cyl_pair_viscosity|vp_cyl_pair_viscosity_open|face_dp|face_dp_side|face_gravity|vp_trace_grad|shared_order|msort|qsort|__|_int_|malloc|free|calloc|memset|memcpy|vp_sign|vp_metric_split|face_jump_weight|vp_kin_fit_weight|vp_grad_sens|gfs_fixed_cylinder_gap|vp_cyl_state|sqrt|hypot|fmin|fmax|lrint|cbrt|exp|log|pow|sysmalloc|brk|munmap|mmap|madvise|vp_)')
c = collections.Counter()
for s in S:
    if any(f[0].startswith(('GOMP_parallel', '__kmpc_fork_call')) for f in s): continue
    f = next((f for f in s if f[1] and not SKIP.match(f[0])), s[0])      # the first frame that is a routine with loops (leaf helpers skipped)
    c['%-40s %s' % (f[0].split('.')[0], f[1])] += 1
n = len(S); tot = sum(c.values())
print('%s: serial %.1f %% of %d samples' % (sys.argv[1].split('/')[-1], 100*tot/n, n))
for k, v in c.most_common(int(sys.argv[2]) if len(sys.argv) > 2 else 40): print('  %5.2f %%  %s' % (100*v/n, k))
