# per code location: main-thread time with 1 thread and with N threads, and the speedup (analysis/sample_threads_lines.sh output)
# python3 stack_diff.py lines_1thread.txt log_1thread lines_N.txt log_N N [rows]
import sys, re, collections
def wall(log): return sum(float(m.group(1)) for m in re.finditer(r'VAR_PRESSURE_ACCEPT\].*?total_s=(\S+)', open(log).read()))
A = ('face_response_rhs_body', 'material_fraction_response', 'gfs_vp_block_kdk', 'gfs_vp_region_build', 'gfs_vp_region_evaluate', 'vp_geometry', 'gfs_var_pressure_evaluate_trial', 'gfs_variational_pressure_native_body',
     'shared_make_par', 'shared_make_serial', 'local_slip', 'local_slip_serial', 'shared_constrained', 'shared_full', 'shared_full_serial', 'shared_pairs', 'kinetic_trace_transpose_serial', 'vp_incidence', 'face_shapes',
     'vp_cyl_fit_velocity', 'coupled_frequency', 'gfs_vp_region_count', 'gfs_var_level_limit', 'fv_boxw_build', 'geometry_export', 'vp_cylinder_geometry', 'gfs_vp_cylinder_boundary', 'gfs_var_pressure_cylinder', 'shared_slip_graph', 'shared_slip_graph_serial', 'shared_block_solve', 'shared_residual', 'vp_J')
def load(p):
    S = []; cur = []
    for l in open(p):
        if l.startswith('####'): S.append(cur); cur = []
        elif l.startswith('#'):
            q = l.split(); cur.append([q[2] if len(q) > 2 else '?', ''])
        elif l.startswith('    ') and cur:
            m = re.match(r'\s+(\S+?):(\d+)', l)
            if m: cur[-1][1] = m.group(1).split('/')[-1] + ':' + m.group(2)
    S = [s for s in S if any(f[0].startswith('gfs_variational_pressure_native_body') for f in s)]
    c = collections.Counter()
    for s in S:
        k = None
        for a, f in enumerate(s):
            if f[0].startswith(('GOMP_parallel', '__kmpc_fork_call')):      # a parallel region: the caller and the line of the region
                cl = s[a+1] if a+1 < len(s) else ['?', '']; k = 'par  %-34s %s' % (cl[0].split('.')[0], cl[1]); break
        if k is None:
            f = next((f for f in s if f[0].split('.')[0] in A), s[0])
            ln = f[1].split(':'); b = '%s:%d-' % (ln[0], 10*(int(ln[1])//10)) if len(ln) == 2 else ''
            k = 'SER  %-34s %s' % (f[0].split('.')[0], b)
        c[k] += 1
    return c, len(S)
c1, n1 = load(sys.argv[1]); w1 = wall(sys.argv[2]); cn, nn = load(sys.argv[3]); wn = wall(sys.argv[4]); N = int(sys.argv[5])
rows = int(sys.argv[6]) if len(sys.argv) > 6 else 32
print('wall in the solver: 1 thread %.1f s, %d threads %.1f s, speedup %.2f   (samples %d and %d)' % (w1, N, wn, w1/wn, n1, nn))
print('  %d-thread time    1-thread time   speedup   place (SER = serial code of the main thread, lines in tens; par = parallel region, caller and line)' % N)
ser1 = sum(v for k, v in c1.items() if k.startswith('SER'))/n1*w1; sern = sum(v for k, v in cn.items() if k.startswith('SER'))/nn*wn
print('  %6.2f s %4.1f %%  %6.2f s %4.1f %%  %6.2f   all serial code' % (sern, 100*sern/wn, ser1, 100*ser1/w1, ser1/max(sern, 1e-9)))
print('  %6.2f s %4.1f %%  %6.2f s %4.1f %%  %6.2f   all parallel regions' % (wn-sern, 100*(wn-sern)/wn, w1-ser1, 100*(w1-ser1)/w1, (w1-ser1)/(wn-sern)))
for k in sorted(set(c1) | set(cn), key=lambda k: -cn.get(k, 0))[:rows]:
    t1 = c1.get(k, 0)/n1*w1; tn = cn.get(k, 0)/nn*wn
    print('  %6.2f s %4.1f %%  %6.2f s %4.1f %%  %6.2f   %s' % (tn, 100*tn/wn, t1, 100*t1/w1, t1/max(tn, 1e-9), k))
