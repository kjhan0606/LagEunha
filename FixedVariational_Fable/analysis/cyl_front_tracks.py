"""Tracks of generators that start upstream on / near the stagnation streamline and head for the front of the cylinder."""
import sys, glob, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis'); import kepler_score as ks
font_manager.fontManager.addfont('/home/kjhan/.fonts/NotoSansCJKkr-Regular.otf')
plt.rcParams.update({'font.family': 'Noto Sans CJK KR', 'axes.unicode_minus': False, 'font.size': 9})
R = 'runs/subcyl800_m03_re20_v197/'
fs = sorted(set(glob.glob(R+'to_t8/cylmat.*.dat')+glob.glob(R+'to_t10/cylmat.*.dat')), key=ks.stamp)
s0 = ks.state(fs[0]); t0 = ks.stamp(fs[0])
sel = (s0[:, 0] > 1.2) & (s0[:, 0] < 1.4) & (abs(s0[:, 1]-2) < .0875); ids = s0[sel, 12]; y0 = s0[sel, 1]-2
wall = np.array([64074, 64879, 64075, 64078, 64076, 63277.]); allid = np.concatenate([ids, wall])
T, XY, RHO = [], [], []
for f in fs:
    s = ks.state(f); o = np.argsort(s[:, 12]); k = o[np.searchsorted(s[o, 12], allid)]; ok = s[k, 12] == allid
    xy = np.where(ok[:, None], s[k, :2], np.nan); T.append(ks.stamp(f)); XY.append(xy); RHO.append(np.where(ok, s[k, 6]/s[k, 8], np.nan))
T = np.array(T); XY = np.array(XY); RHO = np.array(RHO); n = len(ids); gap = np.hypot(XY[..., 0]-2.5, XY[..., 1]-2)-.5
np.savez('runs/cyl_audit9/front_tracks.npz', T=T, XY=XY, RHO=RHO, ids=allid, y0=y0)
fig, ax = plt.subplots(1, 3, figsize=(15, 5.2)); cm = plt.cm.coolwarm; cn = lambda v: cm(.5+v/.19)
a = ax[0]
for i in range(n): a.plot(XY[:, i, 0], XY[:, i, 1], '-', color=cn(y0[i]), lw=.7); a.plot(XY[-1, i, 0], XY[-1, i, 1], 'o', color=cn(y0[i]), ms=3, mec='k', mew=.3)
a.plot(XY[-1, n:, 0], XY[-1, n:, 1], 'k*', ms=7); a.add_patch(plt.Circle((2.5, 2), .5, color='0.75'))
a.set_xlim(1.15, 2.6); a.set_ylim(1.3, 2.7); a.set_aspect('equal'); a.set_xlabel('x'); a.set_ylabel('y')
a.set_title('t=%.1f에 x 1.2–1.4, |y−2|<0.09에 있던 생성점 %d개의 경로 (t=%.0f까지)\n색 = 처음 y−2, 동그라미 = 마지막 위치, 별 = 벽의 여섯 생성점' % (t0, n, T[-1]), fontsize=8.5, loc='left')
a = ax[1]
for i in range(n): a.semilogy(T, np.abs(gap[:, i]), '-', color=cn(y0[i]), lw=.7)
for i in range(n, n+6): a.semilogy(T, np.abs(gap[:, i]), 'k-', lw=.5)
a.axhline(.025, color='0.5', ls=':'); a.text(T[0], .027, '셀 크기', color='0.4', fontsize=8)
a.set_xlabel('시간'); a.set_ylabel('벽까지 거리'); a.set_title('벽까지 거리 (검은 선 = 벽의 여섯 생성점)', fontsize=8.5, loc='left')
a = ax[2]; ang = np.degrees(np.arctan2(XY[..., 1]-2, 2.5-XY[..., 0]))
for i in range(n): a.plot(T, ang[:, i], '-', color=cn(y0[i]), lw=.7)
for i in range(n, n+6): a.plot(T, ang[:, i], 'k-', lw=.5)
a.set_xlabel('시간'); a.set_ylabel('정면에서 잰 각도 (도)'); a.set_ylim(-100, 100); a.set_title('원기둥 중심에서 본 방향 (0 = 정면 정체점)', fontsize=8.5, loc='left')
fig.tight_layout(); fig.savefig('figs/subcyl/front_tracks_20261206.png', dpi=130)
end = gap[-1, :n]; print('t0 %.3f -> %.3f, %d snapshots, %d tracked' % (t0, T[-1], len(T), n))
for lo, hi in ((0, .0126), (.0126, .0376), (.0376, .0626), (.0626, .09)):
    m = (abs(y0) >= lo) & (abs(y0) < hi); e = end[m]; x = XY[-1, :n, 0][m]
    print('|y0-2| %.3f-%.3f: %d tracked; still ahead of x=2.5: %d; within 0.025 of the wall: %d; min gap %.2e; lost %d' % (lo, hi, m.sum(), np.sum(x < 2.5), np.sum(e < .025), np.nanmin(e), np.isnan(e).sum()))
print('six wall generators: gap at t0', gap[0, n:], 'angle at t0', ang[0, n:], 'angle at end', ang[-1, n:])
