"""Close-pair mode, part 2: which side moves when the generator-centroid offset d = x - c of a stagnation-zone cell grows?
Dense dumps (dt ~ 0.02). For each tracked generator and pair of successive dumps:
  u_fit   = velocity field at the centroid c, least squares (linear) over the 8 nearest OTHER cells, each placed at ITS centroid
  gen     = (x2 - x1)/dt - u_fit        generator velocity relative to the fluid at the centroid
  cen     = (c2 - c1)/dt - u_fit        centroid velocity relative to the fluid at the centroid (faces not following the fluid)
  ddot    = gen - cen = d(d)/dt
reported as components along the offset direction (positive = the offset grows) in units of sqrt(A) per time.
usage: offset_rate.py dump1 dump2 ...   (time order; tracked: generators within 0.15 of (2, 2) in the last dump)"""
import sys, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis'); import kepler_score as ks
exec(open('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis/offset_strain.py').read().split('sel, files')[0])
files = sys.argv[1:]; S = [ks.state(f) for f in files]; T = [ks.stamp(f) for f in files]
import os; ZX, ZY = (float(v) for v in os.environ.get('ZONE', '2.0,2.0').split(','))
last = S[-1]; ids = last[np.hypot(last[:, 0]-ZX, last[:, 1]-ZY) < .15, 12]
def centroids(s):
    X = s[:, :2]; W = s[:, 9]; tree = cKDTree(X)
    reg = np.where(np.hypot(X[:, 0]-ZX, X[:, 1]-ZY) < .3)[0]
    C, A, out = {}, {}, {}
    for i in reg:
        P, _ = cell(X, W, tree, i)
        if P is None: continue
        a, c, _ = mom(P); C[i] = c; A[i] = a
    return X, C, A
D = []
for s in S:
    X, C, A = centroids(s); o = np.argsort(s[:, 12]); k = o[np.minimum(np.searchsorted(s[o, 12], ids), len(o)-1)]
    D.append((s, X, C, A, {idv: i for idv, i in zip(ids, k) if s[i, 12] == idv and i in C}))
print('tracked %d generators; columns: medians over generators of components along the offset (units sqrt(A) per unit time)' % len(ids))
print('    t1 -> t2     |d|/sqrtA   d(|d|)/dt    gen.dhat    cen.dhat    |gen|      |cen|    n')
for a in range(len(D)-1):
    s1, X1, C1, A1, M1 = D[a]; s2, X2, C2, A2, M2 = D[a+1]; dt = T[a+1]-T[a]
    keys = [i for i in C1]; Cs = np.array([C1[i] for i in keys]); Vs = s1[keys, 2:4]; ct = cKDTree(Cs)
    r = []
    for idv, i1 in M1.items():
        if idv not in M2: continue
        i2 = M2[idv]; c1, c2 = C1[i1], C2[i2]; x1, x2 = X1[i1], X2[i2]; h = np.sqrt(A1[i1])
        dd, jj = ct.query(c1, k=9); jj = [keys[j] for j in jj if keys[j] != i1][:8]
        Dm = np.array([C1[j] for j in jj])-c1; dv = s1[jj, 2:4]; w = 1/np.maximum(np.hypot(*Dm.T), 1e-12)**2
        M = np.c_[np.ones(len(jj)), Dm]; coef = np.linalg.lstsq(M*np.sqrt(w)[:, None], dv*np.sqrt(w)[:, None], rcond=None)[0]
        ufit = coef[0]
        d1 = x1-c1; d2 = x2-c2; nd = np.hypot(*d1)
        if nd <= 0: continue
        e = d1/nd; gen = (x2-x1)/dt-ufit; cen = (c2-c1)/dt-ufit
        r.append((nd/h, (np.hypot(*d2)-nd)/dt/h, gen@e/h, cen@e/h, np.hypot(*gen)/h, np.hypot(*cen)/h))
    if r:
        r = np.array(r); m = np.median(r, axis=0)
        print('  %6.3f -> %6.3f  %8.3f  %9.3f   %9.3f   %9.3f  %8.3f  %8.3f  %3d' % (T[a], T[a+1], *m, len(r)))
# ---- part 3 (2026-12-07): does the acoustic slip of the faces predict the centroid drift?
# predicted centroid velocity relative to the fluid from the pressure-jump part alone: each face moves at the acoustic
# contact speed s = (P_i - P_j)/(Z_i + Z_j), Z = rho c, outward from the higher pressure; the first moment of the cell then
# changes at sum_f A_f s_f (c_f - c_i), so  cdot_slip = sum_f A_f s_f (c_f - c_i) / V_i.
if os.environ.get('SLIP'):
    G = 1.4
    def faces(X, W, tree, i, P):
        d, j = tree.query(X[i], k=KNN); out = []
        for k in j[1:]:
            a = 2*(X[k]-X[i]); b = X[k]@X[k]-X[i]@X[i]+W[i]-W[k]; on = np.abs(P@a-b) <= 1e-9*max(1, abs(b))
            if on.sum() >= 2:
                q = P[on]; L = np.hypot(*(q.max(0)-q.min(0))); out.append((k, L, q.mean(0)))
        return out
    print('\n part 3: measured centroid drift along the offset (cen.dhat) against the drift predicted by the acoustic face slip')
    print('    t1 -> t2    corr(meas,pred)   median meas   median pred   slope (meas on pred)   n')
    for a in range(len(D)-1):
        s1, X1, C1, A1, M1 = D[a]; s2, X2, C2, A2, M2 = D[a+1]; dt = T[a+1]-T[a]; W1 = s1[:, 9]; tree = cKDTree(X1)
        keys = [i for i in C1]; Cs = np.array([C1[i] for i in keys]); ct = cKDTree(Cs)
        Pp = (G-1)*s1[:, 7]/s1[:, 8]; Z = np.sqrt(G*Pp*s1[:, 6]/s1[:, 8])
        meas, pred = [], []
        for idv, i1 in M1.items():
            if idv not in M2: continue
            i2 = M2[idv]; c1, c2 = C1[i1], C2[i2]; x1 = X1[i1]; d1 = x1-c1; nd = np.hypot(*d1)
            if nd <= 0: continue
            e = d1/nd; h = np.sqrt(A1[i1])
            dd, jj = ct.query(c1, k=9); jj = [keys[j] for j in jj if keys[j] != i1][:8]
            Dm = np.array([C1[j] for j in jj])-c1; dv = s1[jj, 2:4]; w = 1/np.maximum(np.hypot(*Dm.T), 1e-12)**2
            M = np.c_[np.ones(len(jj)), Dm]; ufit = np.linalg.lstsq(M*np.sqrt(w)[:, None], dv*np.sqrt(w)[:, None], rcond=None)[0][0]
            Pc, _ = cell(X1, W1, tree, i1); P0 = Pc[0]
            sl = np.zeros(2)
            for k, L, cf in faces(X1, W1, tree, i1, P0):
                sl += L*(Pp[i1]-Pp[k])/(Z[i1]+Z[k])*(cf-c1)
            sl /= A1[i1]
            meas.append(((c2-c1)/dt-ufit)@e/h); pred.append(sl@e/h)
        meas, pred = np.array(meas), np.array(pred)
        if len(meas) > 3:
            from scipy.stats import spearmanr
            print('  %6.3f -> %6.3f    %8.3f      %9.3f    %9.3f       %9.3f        %3d   spearman %.3f  p90|pred| %.2f max %.2f' % (T[a], T[a+1], np.corrcoef(meas, pred)[0, 1], np.median(meas), np.median(pred), (meas@pred)/(pred@pred), len(meas), spearmanr(meas, pred)[0], np.percentile(abs(pred), 90), abs(pred).max()))
