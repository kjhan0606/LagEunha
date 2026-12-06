# thread scaling table: python3 thread_scaling.py runs/scaling221  (dirs <case>_n<threads>/log, [VAR_PRESSURE_ACCEPT] lines)
import sys, re, glob, os
R = sys.argv[1]; N = dict(noh=4096, sedov=16384, khi=32768, cyl=126696)
for c in ['noh', 'sedov', 'khi', 'cyl']:
    base = None
    for n in [1, 2, 4, 8, 16]:
        f = '%s/%s_n%d/log' % (R, c, n)
        if not os.path.exists(f): continue
        w = [(float(m.group(1)), float(m.group(2))) for m in re.finditer(r'VAR_PRESSURE_ACCEPT\].*?wall_s=(\S+) total_s=(\S+)', open(f).read())]
        if not w: continue
        s = len(w); tw = sum(a for a, b in w); tt = sum(b for a, b in w)
        base = base or tt
        print('%-6s cells %6d threads %2d steps %4d  wall/step %.4f s  wall us/gen/step %6.1f  core-us %6.1f  speedup %5.2f  efficiency %3.0f %%' %
              (c, N[c], n, s, tt/s, 1e6*tt/s/N[c], 1e6*tt/s/N[c]*n, base/tt, 100*base/tt/n))
