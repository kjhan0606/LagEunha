"""Close-pair mode test (user 2026-12-07, Astra reply 11 item 2): is the generator-centroid offset of a cell carried with
the flow (strained like a material vector) or frozen while the cell is compressed?

Hypothesis: the generator moves with the cell mean velocity v_i, the centroid moves with the fluid at the centroid (faces follow
the fluid), and for a linear velocity field both are v(c_i); the offset d_i = x_i - c_i is then constant in time, while a
material vector would change as d' = G d. In a compressive strain the cell thins and |d|/thickness grows; generators of
neighbouring cells then approach each other (or the wall) although their cells do not.

For every tracked generator and pair of successive dumps: offset d (generator - centroid of its Laguerre cell, clipped by the
solid polygon), cell thickness along d, the velocity gradient G of the cell (least squares over its face neighbours), and
  frozen  = |d(t2) - d(t1)|
  strain  = |(t2 - t1) G d|      (change if d were a material vector)
usage: offset_strain.py <id selection: front|all> dump1 dump2 ...   (dumps in time order)"""
import sys, re, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis'); import kepler_score as ks
from cyl_front_cells_lib import clip, area
H = '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/src2d/host/Exam/gfs_material_fixed_cylinder_data.h'
txt = open(H).read()
PX = np.array([float.fromhex(v) for v in re.search(r'gfs_fixed_cylinder_x\[128\]=\{([^}]*)\}', txt).group(1).split(',')])
PY = np.array([float.fromhex(v) for v in re.search(r'gfs_fixed_cylinder_y\[128\]=\{([^}]*)\}', txt).group(1).split(',')])
C0 = np.array([2.5, 2.0]); KNN = 200
FAC = []
for k in range(128):
    q = np.array([PX[k], PY[k]]); r = np.array([PX[(k+1) % 128], PY[(k+1) % 128]]); e = r-q; n = np.array([e[1], -e[0]])/np.hypot(*e)
    if n@(q-C0) < 0: n = -n                    # outward from the solid
    FAC.append((n, n@q))                       # solid side: n.p <= n.q (the solid is the intersection of these)
def cell(X, W, tree, i):
    P = [X[i]+np.array(v) for v in ((-.4, -.4), (.4, -.4), (.4, .4), (-.4, .4))]
    d, j = tree.query(X[i], k=KNN)
    for k in j[1:]:
        P = clip(P, 2*(X[k]-X[i]), X[k]@X[k]-X[i]@X[i]+W[i]-W[k])
        if len(P) < 3: return None, None
    P = np.asarray(P)
    if np.hypot(*(X[i]-C0)) < .5+.3:          # fluid part = cell minus (cell intersected with the convex solid)
        Q = list(P)
        for a, b in FAC:
            Q = clip(Q, a, b)
            if len(Q) < 3: break
        if len(Q) >= 3:
            return (P, np.asarray(Q)), j[1:]
    return (P, None), j[1:]
def mom(PQ):
    P, Q = PQ
    A, c, I = mom1(P)
    if Q is None: return A, c, I
    a, q, J = mom1(Q); Af = A-a
    cf = (A*c-a*q)/Af
    Sf = A*(I+np.outer(c, c))-a*(J+np.outer(q, q))      # second moments about the origin
    return Af, cf, Sf/Af-np.outer(cf, cf)
def mom1(P):
    x, y = P[:, 0], P[:, 1]; xn, yn = np.roll(x, -1), np.roll(y, -1); c = x*yn-xn*y; A = .5*c.sum()
    cx, cy = ((x+xn)*c).sum()/(6*A), ((y+yn)*c).sum()/(6*A)
    Ixx = ((x*x+x*xn+xn*xn)*c).sum()/(12*A)-cx*cx; Iyy = ((y*y+y*yn+yn*yn)*c).sum()/(12*A)-cy*cy
    Ixy = ((x*yn+2*x*y+2*xn*yn+xn*y)*c).sum()/(24*A)-cx*cy
    return A, np.array([cx, cy]), np.array([[Ixx, Ixy], [Ixy, Iyy]])
def gradient(X, Vel, i, nb):
    D = X[nb[:8]]-X[i]; dv = Vel[nb[:8]]-Vel[i]; w = 1/np.maximum(np.hypot(*D.T), 1e-12)**2
    A = (D*w[:, None]).T@D; B = (D*w[:, None]).T@dv
    return np.linalg.solve(A, B).T            # G[a,b] = d v_a / d x_b
sel, files = sys.argv[1], sys.argv[2:]
S = [ks.state(f) for f in files]; T = [ks.stamp(f) for f in files]
last = S[-1]
if sel == 'front':
    m = np.hypot(last[:, 0]-2.0, last[:, 1]-2.0) < .15
else:
    m = np.hypot(last[:, 0]-C0[0], last[:, 1]-C0[1]) < 1.5
ids = last[m, 12]
print('tracked generators: %d (selection %s at t=%.3f)' % (len(ids), sel, T[-1]))
rec = {}
for s, t in zip(S, T):
    X = s[:, :2]; W = s[:, 9]; Vel = s[:, 2:4]; tree = cKDTree(X); o = np.argsort(s[:, 12])
    k = o[np.minimum(np.searchsorted(s[o, 12], ids), len(o)-1)]; ok = s[k, 12] == ids
    for idv, i, good in zip(ids, k, ok):
        if not good: continue
        P, nb = cell(X, W, tree, i)
        if P is None: continue
        A, c, I = mom(P); d = X[i]-c
        u = d/np.hypot(*d) if np.hypot(*d) > 0 else np.array([1., 0])
        thick = np.sqrt(12*u@I@u)               # width of the cell along the offset direction
        G = gradient(X, Vel, i, nb)
        rec.setdefault(idv, []).append((t, d, np.sqrt(A), thick, G, X[i].copy(), np.hypot(*(X[i]-C0))-.5))
print('\n per pair of dumps (medians over the tracked generators)')
print('    t1 -> t2      |d|/sqrt(A)   |d|/thickness   frozen |d2-d1|/sqrt(A)   strain |dt G d|/sqrt(A)   ratio frozen/strain')
for a in range(len(T)-1):
    r1, r2, fr, st, dd = [], [], [], [], []
    for idv, L in rec.items():
        L1 = [z for z in L if z[0] == T[a]]; L2 = [z for z in L if z[0] == T[a+1]]
        if not L1 or not L2: continue
        z1, z2 = L1[0], L2[0]; dt = z2[0]-z1[0]
        r1.append(np.hypot(*z1[1])/z1[2]); r2.append(np.hypot(*z1[1])/max(z1[3], 1e-300))
        fr.append(np.hypot(*(z2[1]-z1[1]))/z1[2]); st.append(np.hypot(*(dt*z1[4]@z1[1]))/z1[2])
    if fr:
        fr, st = np.array(fr), np.array(st)
        print('  %6.3f -> %6.3f   %8.3f      %8.3f          %10.4f                %10.4f             %8.3f' % (T[a], T[a+1], np.median(r1), np.median(r2), np.median(fr), np.median(st), np.median(fr/np.maximum(st, 1e-300))))
print('\n growth of |d| over the whole interval, for the generators nearest the wall at the end')
end = sorted(rec.items(), key=lambda kv: kv[1][-1][6])[:12]
for idv, L in end:
    print('  id %d  gap/h at end %.4f : ' % (idv, L[-1][6]/L[-1][2]) + '  '.join('t%.2f |d|/sqrtA %.2f d/thick %.2f' % (z[0], np.hypot(*z[1])/z[2], np.hypot(*z[1])/z[3]) for z in L[::max(1, len(L)//5)]))
