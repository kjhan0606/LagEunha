# all-thread samples (analysis/sample_all_threads.sh): number of WORKING threads (not waiting / spinning) by place of the main thread
# python3 stack_workers.py samples.txt threads [detail]
import sys, re, collections
nt = int(sys.argv[2])
WAIT = re.compile(r'(pthread_cond|futex|do_spin|do_wait|gomp_.*wait|gomp_thread_start|gomp_barrier|__kmp.*(wait|yield|suspend|hyper_barrier|barrier|launch_thread|fork_barrier)|kmp_flag|sched_yield|syscall|__lll_lock|nanosleep|usleep|epoll|poll|read$|__GI_|clone|start_thread|void$)')
S = []; th = []; cur = None
for l in open(sys.argv[1]):
    if l.startswith('#### sample'):
        if cur is not None: th.append(cur)
        S.append(th); th = []; cur = None
    elif l.startswith('TID') or l.startswith('PID'):
        if l.startswith('TID'):
            if cur is not None: th.append(cur)
            cur = []
    elif l.startswith('#') and cur is not None:
        p = l.split(); cur.append([p[2] if len(p) > 2 else '?', ''])
    elif l.startswith('    ') and cur:
        m = re.match(r'\s+(\S+?):(\d+)', l)
        if m: cur[-1][1] = m.group(1).split('/')[-1] + ':' + m.group(2)
def region(s):       # outlined body a thread is in, or None
    for f in s:
        if '_omp_fn' in f[0] or '.extracted' in f[0] or 'omp_outlined' in f[0]: return f
    return None
def working(s, main):
    if not s: return False
    top = s[0][0]
    if WAIT.search(top): return False
    if main: return True
    return region(s) is not None
A = ('face_response_rhs_body', 'material_fraction_response', 'gfs_vp_block_kdk', 'gfs_vp_region_build', 'gfs_vp_region_evaluate', 'vp_geometry', 'gfs_var_pressure_evaluate_trial', 'gfs_variational_pressure_native_body')
D = collections.defaultdict(list); n = 0
for th in S:
    if not th: continue
    main = th[0]
    if not any(f[0].startswith('gfs_variational_pressure_native_body') for f in main): continue
    n += 1
    W = sum(working(s, i == 0) for i, s in enumerate(th))
    rg = region(main)
    if rg is not None and not WAIT.search(main[0][0]): k = 'region  %s %s' % (rg[0].split('.')[0], rg[1])
    elif any(f[0].startswith(('GOMP_parallel', '__kmpc_fork')) for f in main):
        a = next(i for i, f in enumerate(main) if f[0].startswith(('GOMP_parallel', '__kmpc_fork')))
        c = main[a+1] if a+1 < len(main) else ['?', '']; k = 'region  %s %s (main waits for the others)' % (c[0].split('.')[0], c[1])
    else:
        own = next((f for f in main if f[1]), main[0]); anch = next((f for f in main if f[0].split('.')[0] in A), own)
        k = 'SERIAL  %s' % anch[0].split('.')[0]
        if len(sys.argv) > 3: k += ' %s' % anch[1]
    D[k].append(W)
tot = sum(sum(v) for v in D.values())
print('%s: %d solver samples, mean working threads %.2f of %d' % (sys.argv[1].split('/')[-1], n, tot/n, nt))
print('   time    working   lost cores    where the main thread is')
for k, v in sorted(D.items(), key=lambda x: -len(x[1])*(nt-sum(x[1])/len(x[1])))[:int(sys.argv[4]) if len(sys.argv) > 4 else 30]:
    print('  %5.1f %%   %5.1f    %5.1f %%    %s' % (100*len(v)/n, sum(v)/len(v), 100*len(v)*(nt-sum(v)/len(v))/(n*nt), k))
