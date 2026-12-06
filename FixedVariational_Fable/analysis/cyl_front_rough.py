"""Upstream (front) density of the Re 20 cylinder: zoom maps and cell-scale roughness.
roughness_i = |rho_i - median(rho of 8 nearest cells)| / rho_i ; region: x in [1.3, 2.3], |y-2| < 0.7.
usage: cyl_front_rough.py out.png label=snapshot ..."""
import sys, numpy as np
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis'); import kepler_score as ks
font_manager.fontManager.addfont('/home/kjhan/.fonts/NotoSansCJKkr-Regular.otf')
plt.rcParams.update({'font.family': 'Noto Sans CJK KR', 'axes.unicode_minus': False, 'font.size': 9})
out = sys.argv[1]; specs = [a.split('=', 1) for a in sys.argv[2:]]
fig, ax = plt.subplots(2, len(specs), figsize=(4.6*len(specs), 7.6), squeeze=False)
for k, (lab, f) in enumerate(specs):
    s = ks.state(f); x, y, m, V = s[:, 0], s[:, 1], s[:, 6], s[:, 8]
    rho = m/V
    reg = (x > 1.3) & (x < 2.3) & (abs(y-2) < .7)
    xy = np.c_[x, y]; d, j = cKDTree(xy).query(xy[reg], k=9)
    rough = abs(rho[reg]-np.median(rho[j[:, 1:]], axis=1))/rho[reg]
    wall = np.hypot(x[reg]-2.5, y[reg]-2)-.5
    near = wall < .1
    print('%-28s t=%.3f cells %d  roughness median %.2e p90 %.2e max %.2e | within 0.1 of the wall: median %.2e p90 %.2e (cells %d) | rho %.3f-%.3f' % (
        lab, ks.stamp(f), reg.sum(), np.median(rough), np.percentile(rough, 90), rough.max(), np.median(rough[near]), np.percentile(rough[near], 90), near.sum(), rho[reg].min(), rho[reg].max()))
    a = ax[0, k]; sc = a.scatter(x[reg], y[reg], c=rho[reg], s=7, cmap='turbo', vmin=1.02, vmax=1.12, marker='s', linewidths=0)
    a.add_patch(plt.Circle((2.5, 2), .5, color='0.3')); a.set_xlim(1.3, 2.3); a.set_ylim(1.3, 2.7); a.set_aspect('equal')
    a.set_title('%s (t=%.2f)\n밀도 (셀 값)' % (lab, ks.stamp(f)), fontsize=9, loc='left'); plt.colorbar(sc, ax=a, shrink=.8)
    b = ax[1, k]; sc = b.scatter(x[reg], y[reg], c=np.log10(rough+1e-6), s=7, cmap='magma', vmin=-4, vmax=-1.5, marker='s', linewidths=0)
    b.add_patch(plt.Circle((2.5, 2), .5, color='0.3')); b.set_xlim(1.3, 2.3); b.set_ylim(1.3, 2.7); b.set_aspect('equal')
    b.set_title('log10 거칠기 |ρ − 이웃 8개 중앙값|/ρ\n중앙값 %.1e, 벽 0.1 이내 %.1e' % (np.median(rough), np.median(rough[near])), fontsize=9, loc='left'); plt.colorbar(sc, ax=b, shrink=.8)
fig.suptitle('원기둥 Re 20 상류(정체 영역) 밀도와 셀 간 거칠기', fontsize=11)
fig.tight_layout(rect=(0, 0, 1, .96)); fig.savefig(out, dpi=130); print('wrote', out)
