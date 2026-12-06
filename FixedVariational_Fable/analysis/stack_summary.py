# summary of analysis/sample_threads.sh output: where the main thread is while few threads run
# python3 stack_summary.py stacks.txt [threads]
import sys, re, collections
S = []; cur = []
for l in open(sys.argv[1]):
    if l.startswith('####'): S.append((int(l.split()[1]), cur)); cur = []
    elif l.startswith('#'): cur.append(l.split()[2] if len(l.split()) > 2 else '?')
nt = int(sys.argv[2]) if len(sys.argv) > 2 else max(r for r, s in S)
lib = re.compile(r'^(__|GOMP|gomp|omp_|msort|qsort|_int_|malloc|free|cfree|calloc|realloc|memcpy|memset|sysmalloc|brk|sbrk|futex|do_spin|syscall|madvise|mmap|munmap|\?)')
def own(s, k=2):
    o = [f for f in s if not lib.match(f)]
    return ' < '.join(o[:k]) if o else (s[0] if s else 'none')
par = [x for x in S if any(f.startswith('GOMP_parallel') or '_omp_fn' in f for f in x[1])]
ser = [x for x in S if x not in par]
print('%s: samples %d, mean running threads %.1f of %d' % (sys.argv[1].split('/')[-1], len(S), sum(r for r, s in S)/len(S), nt))
print('  main thread inside a parallel region: %d samples (%.0f %%), mean running %.1f' % (len(par), 100*len(par)/len(S), sum(r for r, s in par)/max(1, len(par))))
print('  main thread in serial code:           %d samples (%.0f %%)' % (len(ser), 100*len(ser)/len(S)))
for name, grp in (('serial code', ser), ('parallel regions', par)):
    c = collections.Counter(own(s) for r, s in grp)
    print('  -- %s, by function (innermost < caller):' % name)
    for k, v in c.most_common(12): print('     %5.1f %%  %s' % (100*v/len(S), k))
