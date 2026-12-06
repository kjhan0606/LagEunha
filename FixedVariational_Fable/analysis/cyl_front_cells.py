"""Upstream density of the Re 20 cylinder drawn with the actual Laguerre cells (power diagram of x and W, column 9),
next to the nearest-generator painting of the earlier maps. usage: cyl_front_cells.py out.png label=snapshot ..."""
import sys, numpy as np
from scipy.spatial import cKDTree
from scipy.interpolate import griddata
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib import font_manager
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis'); import kepler_score as ks
font_manager.fontManager.addfont('/home/kjhan/.fonts/NotoSansCJKkr-Regular.otf')
plt.rcParams.update({'font.family': 'Noto Sans CJK KR', 'axes.unicode_minus': False, 'font.size': 9})
def clip(P, a, b):      # keep a.x <= b
    out = []
    for k in range(len(P)):
        p, q = P[k], P[(k+1) % len(P)]; fp, fq = a@p-b, a@q-b
        if fp <= 0: out.append(p)
        if (fp < 0) != (fq < 0) and fp != fq: out.append(p+(q-p)*fp/(fp-fq))
    return out
def area(P):
    P = np.asarray(P); x, y = P[:, 0], P[:, 1]; return .5*(x*np.roll(y, -1)-np.roll(x, -1)*y).sum()
out = sys.argv[1]; specs = [a.split('=', 1) for a in sys.argv[2:]]
lo, hi = np.array([1.55, 1.55]), np.array([2.15, 2.45])
fig, ax = plt.subplots(2, len(specs), figsize=(4.4*len(specs), 9.6), squeeze=False)
for c, (lab, f) in enumerate(specs):
    s = ks.state(f); X = s[:, :2]; W = s[:, 9]; rho = s[:, 6]/s[:, 8]
    tree = cKDTree(X); sel = np.where(((X > lo-.05) & (X < hi+.05)).all(1))[0]
    polys, vals, err = [], [], []
    for i in sel:
        d, j = tree.query(X[i], k=60)
        P = [X[i]+np.array(v) for v in ((-.3, -.3), (.3, -.3), (.3, .3), (-.3, .3))]
        for k in j[1:]:
            P = clip(P, 2*(X[k]-X[i]), X[k]@X[k]-X[i]@X[i]+W[i]-W[k])
            if len(P) < 3: break
        if len(P) < 3: continue
        polys.append(np.array(P)); vals.append(rho[i])
        if np.hypot(*(X[i]-[2.5, 2])) > .62: err.append(area(P)/s[i, 8]-1)
    err = np.array(err)
    print('%-22s t=%.2f cells drawn %d; power-cell area / V - 1 away from the wall: median %.1e, max |.| %.1e' % (lab, ks.stamp(f), len(polys), np.median(err), abs(err).max()))
    a = ax[0, c]; pc = PolyCollection(polys, array=np.array(vals), cmap='turbo', edgecolors='k', linewidths=.15); pc.set_clim(1.04, 1.12); a.add_collection(pc)
    a.plot(X[sel, 0], X[sel, 1], '.', color='w', ms=1.2)
    a.set_title('%s (t=%.2f)\n실제 라게르 셀 (흰 점 = 생성점)' % (lab, ks.stamp(f)), fontsize=9, loc='left')
    b = ax[1, c]; gx, gy = np.meshgrid(np.linspace(lo[0], hi[0], 400), np.linspace(lo[1], hi[1], 600))
    g = griddata(X[sel], rho[sel], (gx, gy), method='nearest'); g[np.hypot(gx-2.5, gy-2) < .5] = np.nan
    b.imshow(g, origin='lower', extent=(lo[0], hi[0], lo[1], hi[1]), cmap='turbo', vmin=1.04, vmax=1.12, aspect='equal')
    b.set_title('가장 가까운 생성점으로 칠한 맵 (이전 방식)', fontsize=9, loc='left')
    for q in (a, b):
        q.add_patch(plt.Circle((2.5, 2), .5, color='0.3', zorder=5)); q.set_xlim(lo[0], hi[0]); q.set_ylim(lo[1], hi[1]); q.set_aspect('equal')
fig.colorbar(pc, ax=ax, shrink=.5, label='밀도')
fig.suptitle('원기둥 Re 20 상류: 실제 셀로 그린 밀도와 이전 방식의 비교', fontsize=11)
fig.savefig(out, dpi=130, bbox_inches='tight'); print('wrote', out)
