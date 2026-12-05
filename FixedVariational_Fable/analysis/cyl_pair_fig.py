#!/usr/bin/env python3
"""Figure of the close-pair failure at the front of the cylinder (Re 20, v197, stop at t=10.4888).
  cyl_pair_fig.py <run_dir> <failure_snapshot> <id1> <id2> <out.png>"""
import sys, glob, re, math
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
sys.path.insert(0, str(Path(__file__).resolve().parent))
import kepler_score as ks
for f in ('/home/kjhan/.fonts/NotoSansCJKkr-Regular.otf', '/home/kjhan/.fonts/NotoSansCJKkr-Bold.otf'):
    font_manager.fontManager.addfont(f)
plt.rcParams.update({'font.family': 'Noto Sans CJK KR', 'axes.unicode_minus': False, 'font.size': 10})
M = '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'
t = open(M+'/Exam/gfs_material_fixed_cylinder_data.h').read()
X = np.array([float.fromhex(v) for v in re.search(r'gfs_fixed_cylinder_x\[128\]=\{([^}]*)\}', t).group(1).split(',')])
Y = np.array([float.fromhex(v) for v in re.search(r'gfs_fixed_cylinder_y\[128\]=\{([^}]*)\}', t).group(1).split(',')])
ex, ey = np.roll(X, -1)-X, np.roll(Y, -1)-Y
L = np.hypot(ex, ey); nx, ny = ey/L, -ex/L
if np.mean(nx*(X-2.5)+ny*(Y-2)) < 0:
    nx, ny = -nx, -ny
def sdist(p):
    return ((p[:, 0, None]-X[None])*nx[None]+(p[:, 1, None]-Y[None])*ny[None]).max(1)
run, fail, i1, i2, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
fs = sorted(glob.glob(run+'/to_t*/cylmat.*.dat'), key=ks.stamp)+[fail]
ts = np.array([ks.stamp(f) for f in fs])

fig = plt.figure(figsize=(13, 8.6))
gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1])
# (a) the front of the cylinder at the failure
a = fig.add_subplot(gs[:, 0])
s = ks.state(fail); xy = s[:, :2]
d, j = cKDTree(xy).query(xy, k=2); r = d[:, 1]/np.sqrt(s[:, 8])
box = (xy[:, 0] > 1.86) & (xy[:, 0] < 2.12) & (xy[:, 1] > 1.80) & (xy[:, 1] < 2.22)
wd = np.full(len(s), np.inf); nb = np.hypot(xy[:, 0]-2.5, xy[:, 1]-2) < .56; wd[nb] = sdist(xy[nb])
onwall = box & (wd < 1e-3*np.sqrt(s[:, 8]))
a.fill(np.r_[X, X[0]], np.r_[Y, Y[0]], color='0.85', zorder=0)
a.plot(np.r_[X, X[0]], np.r_[Y, Y[0]], '-', color='0.4', lw=.8, zorder=1)
a.plot(X, Y, 'o', color='0.4', ms=3.5, zorder=1)
a.plot(xy[box, 0], xy[box, 1], '.', color='#1f77b4', ms=5, zorder=2, label='생성점')
a.plot(xy[onwall, 0], xy[onwall, 1], 's', color='#2ca02c', ms=4, zorder=2, label='벽(다각형)에 붙은 생성점 (거리 < 0.001√V)')
for lim, col, lab in ((.1, '#ff7f0e', 'r < 0.1'), (.03, '#d62728', 'r < 0.03'), (.01, 'k', 'r < 0.01')):
    m = box & (r < lim)
    a.plot(xy[m, 0], xy[m, 1], 'o', mfc='none', mec=col, ms=7 if lim == .1 else 9 if lim == .03 else 11, mew=1.3, zorder=3, label=lab+' (가까운 쌍)')
pair = [k for k in range(len(s)) if int(s[k, 12]) in (i1, i2)]
a.annotate('실패한 쌍\n간격 7e-7 = 3e-5 √V', xy[pair[0]], xytext=(2.035, 2.15), arrowprops=dict(arrowstyle='->', color='k'), fontsize=9.5)
a.annotate('정체점 (꼭짓점)', (2.0, 2.0), xytext=(1.90, 1.95), arrowprops=dict(arrowstyle='->', color='0.3'), fontsize=9, color='0.3')
a.annotate('흐름', (1.93, 2.0), xytext=(1.875, 2.0), arrowprops=dict(arrowstyle='->', color='0.3', lw=1.5), fontsize=9, color='0.3', va='center')
a.set_xlim(1.86, 2.12); a.set_ylim(1.80, 2.22); a.set_aspect('equal')
a.set_xlabel('x'); a.set_ylabel('y')
a.set_title('(a) 실패 시점 t=%.4f, 원기둥 앞쪽 (회색: 128각형 고체)\n r = 가장 가까운 이웃까지 거리 / √V' % ks.stamp(fail), loc='left', fontsize=10)
a.legend(fontsize=8.5, loc='lower right')
# (b) history of the failing pair
b = fig.add_subplot(gs[0, 1])
tt, dd, w1, w2 = [], [], [], []
for f, tf in zip(fs, ts):
    q = ks.state(f)
    at = {int(rr[12]): rr for rr in q if int(rr[12]) in (i1, i2)}
    if len(at) < 2:
        continue
    p1, p2 = at[i1], at[i2]
    tt.append(tf); dd.append(np.hypot(*(p2[:2]-p1[:2]))/np.sqrt(.5*(p1[8]+p2[8])))
    w = sdist(np.array([p1[:2], p2[:2]])); w1.append(w[0]/np.sqrt(p1[8])); w2.append(w[1]/np.sqrt(p2[8]))
b.semilogy(tt, dd, 'k.-', label='쌍의 간격 / √V')
b.semilogy(tt, np.array(w1), '.', color='#1f77b4', ms=4, label='생성점 1의 벽(다각형)까지 거리 / √V')
b.semilogy(tt, np.array(w2), '.', color='#d62728', ms=4, label='생성점 2의 벽(다각형)까지 거리 / √V')
b.set_xlabel('t'); b.set_ylabel('√V 단위의 거리'); b.set_ylim(1e-9, 3)
b.set_title('(b) 실패한 쌍 (id %d, %d): 벽에 붙은 채 서로 다가감' % (i1, i2), loc='left', fontsize=10)
b.legend(fontsize=8.5, loc='lower left'); b.grid(alpha=.3, which='both')
# (c) census over time
c = fig.add_subplot(gs[1, 1])
cs = []
for tc in np.arange(4.5, ts.max()+1e-9, 0.25):
    k = int(np.argmin(abs(ts-tc)))
    q = ks.state(fs[k]); p = q[:, :2]
    dq, jq = cKDTree(p).query(p, k=2); rq = dq[:, 1]/np.sqrt(q[:, 8])
    front = (p[:, 0] < 2.5) & (np.hypot(p[:, 0]-2.5, p[:, 1]-2) < .65)
    cs.append((ts[k], (front & (rq < .03)).sum(), (front & (rq < .01)).sum(), rq.min()))
cs = np.array(sorted(set(map(tuple, cs))))
c.plot(cs[:, 0], cs[:, 1], 'o-', color='#d62728', label='앞쪽의 r < 0.03 쌍 수')
c.plot(cs[:, 0], cs[:, 2], 's-', color='k', label='앞쪽의 r < 0.01 쌍 수')
c2 = c.twinx(); c2.semilogy(cs[:, 0], cs[:, 3], 'v--', color='#1f77b4', label='가장 가까운 쌍의 r'); c2.set_ylabel('가장 가까운 쌍의 r', color='#1f77b4')
c.set_xlabel('t'); c.set_ylabel('쌍의 수 (생성점 기준)')
c.set_title('(c) 앞쪽 정체 영역에 가까운 쌍이 쌓임 (v197, t ≥ 4.5)', loc='left', fontsize=10)
h1, l1 = c.get_legend_handles_labels(); h2, l2 = c2.get_legend_handles_labels(); c.legend(h1+h2, l1+l2, fontsize=8.5, loc='upper left')
c.grid(alpha=.3)
fig.suptitle('원기둥 Re 20 (v197) 정지 원인: 점착 벽의 정체점에서 생성점이 벽에 붙고 서로 겹침 → 벽으로 자른 셀이 퇴화 (코드 4)', fontsize=11.5)
fig.tight_layout(rect=(0, 0, 1, .96))
fig.savefig(out, dpi=140); print('wrote', out)
