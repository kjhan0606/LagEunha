"""Bit-identical speed builds of the 2D local ticks (2026-12-06): wall time of three restart tests for builds v212-v218.
Sources: runs/v213_ident/results*.txt (F = Re 20 cylinder, no diffusion limits + pair patches + 256 ticks, t=10 -> 10.002;
A = Re 20 cylinder, default settings, t=10 -> 10.003 incl. the restart burst of 75 retried steps; K = KH 256x512 Re 1e5,
t=7.5 -> 7.502). All fields identical between consecutive builds. All bars measured on cores 105-120 (v212 repeated there as 212c).
usage: python3 tick_speed_fig.py <out.png>"""
import sys, re, glob
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont('/home/kjhan/.fonts/NotoSansCJKkr-Regular.otf')
plt.rcParams.update({'font.family': 'Noto Sans CJK KR', 'axes.unicode_minus': False, 'font.size': 10})
R = '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/v213_ident/'
t = {}
for f in sorted(glob.glob(R+'results*.txt')):
    for line in open(f):
        m = re.match(r'(\w+) (v\d+) rc 0 wall ([\d.]+)', line)
        if m:
            t[m.group(1)] = float(m.group(3))
builds = ['212c', '214b', '215', '216', '217', '218']      # all on cores 105-120 (same conditions)
label = {'212c': 'v212\n(기준)', '214b': 'v213+v214\n패치 기하 병렬\n+지연 재생', '215': 'v215\n빠른 재생\n+목록 루프',
         '216': 'v216\n경계 버퍼', '217': 'v217\n희소 가중치표', '218': 'v218\n외부면 병렬\n운동 전치'}
tests = [('F', '원기둥 Re 20: 확산 상한 없음 + 쌍 패치 + 256틱\n(t=10 → 10.002)', '#1f77b4'),
         ('A', '원기둥 Re 20: 기본 설정 (확산 상한)\n(t=10 → 10.003, 재시작 직후 재시도 75회 포함)', '#2ca02c'),
         ('K', 'KH 256×512 Re 1e5 (국소 틱)\n(t=7.5 → 7.502)', '#d62728')]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.9))
for a, (p, title, col) in zip(ax, tests):
    xs, ys = [], []
    for k, b in enumerate(builds):
        key = p+b
        if key in t:
            xs.append(k); ys.append(t[key])
    a.bar(xs, ys, color=col, alpha=.8)
    base = ys[0]
    for x, y in zip(xs, ys):
        a.annotate('%.1f s\n×%.2f' % (y, base/y), (x, y), textcoords='offset points', xytext=(0, 3), ha='center', fontsize=8)
    a.set_xticks(range(len(builds))); a.set_xticklabels([label[b] for b in builds], fontsize=7.5)
    a.set_ylim(0, max(ys)*1.22); a.set_ylabel('벽시계 시간 [s] (16코어)'); a.grid(alpha=.3, axis='y')
    a.set_title(title, loc='left', fontsize=9.5)
fig.suptitle('국소 틱 속도 개선 (물리량 비트 단위 동일, 13개 항목 × 전 셀): 빌드별 벽시계 시간', fontsize=11.5)
fig.text(0.01, 0.01, '모두 코어 105-120에서 측정 (같은 조건). ×: v212 대비 배수. v213+v214 막대는 원기둥 F만 측정.',
         fontsize=8.5, color='0.3')
fig.tight_layout(rect=(0, 0.04, 1, 0.93))
fig.savefig(sys.argv[1], dpi=140); print('wrote', sys.argv[1])
