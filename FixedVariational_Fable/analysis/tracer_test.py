"""Fable's discriminating measurement (2026-12-07): at the onset of the offset growth, seed passive tracers at the generators
and at the centroids of the stagnation-zone cells and advect them with the reconstructed velocity field of the dumps.
 A (physical accumulation): tracers themselves reach gaps << h at the wall / to each other.
 B (generator leaves the fluid): generator - its own tracer grows.
 C (cell leaves the fluid): centroid - its own tracer grows.
usage: tracer_test.py t0 dump1 dump2 ...  (dense dumps in time order; tracers seeded at the first dump with t >= t0)"""
import sys, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis'); import kepler_score as ks
exec(open('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis/offset_strain.py').read().split('sel, files')[0])
t0 = float(sys.argv[1]); files = [f for f in sys.argv[2:] if ks.stamp(f) >= t0-1e-9]
Z = np.array([2.0, 2.0])
def frame(f):
    s = ks.state(f); X = s[:, :2]; W = s[:, 9]; tree = cKDTree(X)
    reg = np.where(np.hypot(*(X-Z).T) < .45)[0]; C = np.full((len(reg), 2), np.nan); A = np.zeros(len(reg))
    for q, i in enumerate(reg):
        P, _ = cell(X, W, tree, i)
        if P is None: continue
        a, c, _ = mom(P); C[q] = c; A[q] = a
    ok = np.isfinite(C[:, 0]); reg, C, A = reg[ok], C[ok], A[ok]
    return dict(t=ks.stamp(f), ids=s[reg, 12], X=X[reg], C=C, A=A, V=s[reg, 2:4], tree=cKDTree(C))
def vel(F, p):
    d, j = F['tree'].query(p, k=10); D = F['C'][j]-p; w = 1/np.maximum(d, 1e-9)**2
    M = np.c_[np.ones(10), D]; return np.linalg.lstsq(M*np.sqrt(w)[:, None], F['V'][j]*np.sqrt(w)[:, None], rcond=None)[0][0]
def wallgap(p): return np.hypot(*(p-C0).T)-.5
F0 = frame(files[0]); sel = np.hypot(*(F0['X']-Z).T) < .15
import os
if os.environ.get('SEL') == 'arriving':      # cells still upstream of the saturated zone, with a small offset
    r0 = np.hypot(*(F0['X']-Z).T); off0 = np.hypot(*(F0['X']-F0['C']).T)/np.sqrt(F0['A'])
    sel = (r0 > .08) & (r0 < .30) & (F0['X'][:, 0] < 2.08) & (off0 < .05)
ids = F0['ids'][sel]; TG = F0['X'][sel].copy(); TC = F0['C'][sel].copy(); h = np.sqrt(np.median(F0['A'][sel]))
print('seeded %d tracer pairs at t=%.3f, h=%.4f' % (len(ids), F0['t'], h))
print('      t   |x-c|/h med p90 | B: |x - tracer_x|/h med p90 | C: |c - tracer_c|/h med p90 | wall gap/h min: gen tracer_x | nearest-neighbour/h p10 min: gen | tracer_x')
def nn(P):
    d, _ = cKDTree(P).query(P, k=2); return d[:, 1]/h
Fa = F0
for f in files[1:]:
    Fb = frame(f); dt = Fb['t']-Fa['t']; ns = 4
    for T in (TG, TC):
        for q in range(len(T)):
            p = T[q]
            for k in range(ns):
                a = (k+.5)/ns; v1 = (1-k/ns)*vel(Fa, p)+(k/ns)*vel(Fb, p); pm = p+.5*dt/ns*v1
                vm = (1-a)*vel(Fa, pm)+a*vel(Fb, pm); p = p+dt/ns*vm
            T[q] = p
    o = np.argsort(Fb['ids']); k = o[np.minimum(np.searchsorted(Fb['ids'][o], ids), len(o)-1)]; ok = Fb['ids'][k] == ids
    x, c = Fb['X'][k][ok], Fb['C'][k][ok]; d = np.hypot(*(x-c).T)/h; B = np.hypot(*(x-TG[ok]).T)/h; Cc = np.hypot(*(c-TC[ok]).T)/h
    ng, nt = nn(x), nn(TG[ok])
    print('  %6.3f   %6.3f %6.3f  |   %6.3f %6.3f          |   %6.3f %6.3f          |   %7.4f %7.4f        |   %6.3f %6.3f | %6.3f %6.3f' % (Fb['t'], np.median(d), np.percentile(d, 90), np.median(B), np.percentile(B, 90), np.median(Cc), np.percentile(Cc, 90), wallgap(x).min()/h, wallgap(TG[ok]).min()/h, np.percentile(ng, 10), ng.min(), np.percentile(nt, 10), nt.min()))
    Fa = Fb
