"""Numbers for the stagnation-zone mesh degradation of the Re 20 cylinder (Astra consultation 9).
usage: cyl_front_evidence.py label=snapshot ...   (prints tables)"""
import sys, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis'); import kepler_score as ks
from cyl_front_cells_lib import clip, area
def mom(P):
    P = np.asarray(P); x, y = P[:, 0], P[:, 1]; xn, yn = np.roll(x, -1), np.roll(y, -1); c = x*yn-xn*y; A = .5*c.sum()
    cx, cy = ((x+xn)*c).sum()/(6*A), ((y+yn)*c).sum()/(6*A)
    Ixx = ((x*x+x*xn+xn*xn)*c).sum()/(12*A)-cx*cx; Iyy = ((y*y+y*yn+yn*yn)*c).sum()/(12*A)-cy*cy
    Ixy = ((x*yn+2*x*y+2*xn*yn+xn*y)*c).sum()/(24*A)-cx*cy
    e = np.linalg.eigvalsh([[Ixx, Ixy], [Ixy, Iyy]]); return A, np.array([cx, cy]), np.sqrt(max(e[1], 1e-300)/max(e[0], 1e-300))
def inside(P, p):
    P = np.asarray(P); q = np.roll(P, -1, 0); return ((q[:, 0]-P[:, 0])*(p[1]-P[:, 1])-(q[:, 1]-P[:, 1])*(p[0]-P[:, 0]) >= -1e-14).all()
def pct(v): v = np.asarray(v); return '%8.3f %8.3f %8.3f %8.3f' % tuple(np.percentile(v, [10, 50, 90, 100])) if len(v) else ' -'
C0 = np.array([2.5, 2.0]); S0 = np.array([2.0, 2.0])
for lab, f in [a.split('=', 1) for a in sys.argv[1:]]:
    s = ks.state(f); X = s[:, :2]; W = s[:, 9]; V = s[:, 8]; rho = s[:, 6]/V; h = np.sqrt(V); tree = cKDTree(X)
    zones = {'stagnation zone |x-(2,2)|<0.15': np.hypot(*(X-S0).T) < .15, 'ring 0.15-0.30': (np.hypot(*(X-S0).T) >= .15) & (np.hypot(*(X-S0).T) < .30) & (X[:, 0] < 2.2),
             'far upstream x 1.3-1.6 |y-2|<0.3': (X[:, 0] > 1.3) & (X[:, 0] < 1.6) & (abs(X[:, 1]-2) < .3)}
    print('\n=== %s  t=%.3f  file %s' % (lab, ks.stamp(f), f.split('runs/')[-1]))
    rows = {}
    for zn, m in zones.items():
        I = np.where(m)[0]; off, asp, nn, own, cut, an = [], [], [], [], [], []
        for i in I:
            d, j = tree.query(X[i], k=60); nn.append(d[1]/h[i])
            # anisotropy of the generator neighbourhood: second moment of the 6 nearest offsets
            D = X[j[1:7]]-X[i]; e = np.linalg.eigvalsh(D.T@D); an.append(np.sqrt(e[1]/max(e[0], 1e-300)))
            P = [X[i]+np.array(v) for v in ((-.3, -.3), (.3, -.3), (.3, .3), (-.3, .3))]
            for k in j[1:]:
                P = clip(P, 2*(X[k]-X[i]), X[k]@X[k]-X[i]@X[i]+W[i]-W[k])
                if len(P) < 3: break
            if len(P) < 3: own.append(0); continue
            wallcut = min(np.hypot(*(np.asarray(P)-C0).T)) < .5; cut.append(wallcut); own.append(inside(P, X[i]))
            if wallcut: continue
            A, c, a = mom(P); off.append(np.hypot(*(c-X[i]))/np.sqrt(A)); asp.append(a)
            rows[i] = (np.hypot(*(c-X[i]))/np.sqrt(A), a)
        print('-- %s: %d cells, %d cut by the wall (shape numbers below exclude those)' % (zn, len(I), int(np.sum(cut))))
        print('   quantity                              p10      p50      p90      max')
        print('   density                          ' + pct(rho[I]))
        print('   nearest generator distance/sqrt(V)' + pct(nn))
        print('   generator neighbourhood anisotropy' + pct(an) + '   (sqrt of eigenvalue ratio of the 6 nearest offsets; 1 = isotropic)')
        print('   |centroid - generator|/sqrt(A)    ' + pct(off))
        print('   cell aspect (sqrt inertia ratio)  ' + pct(asp))
        print('   generator inside its own cell: %d of %d' % (int(np.sum(own)), len(own)))
    if lab.startswith('C'):
        I = np.where(zones['stagnation zone |x-(2,2)|<0.15'])[0]; I = I[np.argsort(rho[I])]
        print('-- listing, stagnation zone of %s, the 14 lowest-density and 6 highest-density cells' % lab)
        print('   id        x        y       wall gap   sqrtV    rho     vx      vy     nn/sqrtV  off/sqrtA aspect')
        for i in list(I[:14])+list(I[-6:]):
            d, j = tree.query(X[i], k=2); o, a = rows.get(i, (np.nan, np.nan))
            print('   %-8d %.4f %.4f %9.5f %.5f %.4f %7.3f %7.3f %8.4f %8.3f %7.2f' % (s[i, 12], X[i, 0], X[i, 1], np.hypot(*(X[i]-C0))-.5, h[i], rho[i], s[i, 2], s[i, 3], d[1]/h[i], o, a))
