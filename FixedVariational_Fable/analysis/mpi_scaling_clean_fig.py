"""Corrected MPI timing (2026-12-06): steady-state evaluation times on 16 physical cores with idle hyperthread siblings
(cores 41-56, 105-120 idle), distributed runner build2d/v211 against one rank with 16 OpenMP threads.
Sources (runs/halo_test): tm_r1_fsal, tm_r1_nofsal, tm_d2, tm_d4, tm_d8, tm_d16 (KH 256x512 Re 1e5, t=7.5 -> 7.502);
t512_r1, t512_d16 (KH 512x1024, t=2.0 -> 2.0002). One-rank times = median of the whole-mesh evaluations after the first
(the first evaluation of a run, 0.50-0.55 s at 256, includes one-time initialisation and was the wrong baseline of
figs/mpi/mpi_scaling_20261205.png). Distributed = mean block evaluation of rank 0 incl. exchange.
usage: python3 mpi_scaling_clean_fig.py <out.png>"""
import sys
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont('/home/kjhan/.fonts/NotoSansCJKkr-Regular.otf')
plt.rcParams.update({'font.family': 'Noto Sans CJK KR', 'axes.unicode_minus': False, 'font.size': 10})
lay = ['1×16\n(OpenMP)', '2×8', '4×4', '8×2', '16×1']
t256 = [0.296, 0.402, 0.329, 0.293, 0.301]
t512 = {0: 0.818, 4: 0.788}
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
a = ax[0]
a.plot(range(5), t256, 'o-', color='#1f77b4', label='KH 256×512 (13만 셀)')
a.plot(list(t512), list(t512.values()), 's--', color='#d62728', label='KH 512×1024 (52만 셀)')
for i, v in enumerate(t256):
    a.annotate('%.3f' % v, (i, v), textcoords='offset points', xytext=(0, 7), ha='center', fontsize=8.5, color='#1f77b4')
for i, v in t512.items():
    a.annotate('%.3f' % v, (i, v), textcoords='offset points', xytext=(0, 7), ha='center', fontsize=8.5, color='#d62728')
a.set_xticks(range(5)); a.set_xticklabels(lay)
a.set_ylabel('전체 격자 계산 1회 [s] (정상 상태)'); a.set_xlabel('랭크 × 스레드 (16코어 고정)')
a.set_ylim(0, 1.0); a.grid(alpha=.3); a.legend(fontsize=9, loc='center right')
a.set_title('(a) 계산 1회 시간: 16코어에서 MPI 이득 없음', loc='left')
b = ax[1]
cases = ['256: 1랭크\n(FSAL 켬)', '256: 1랭크\n(FSAL 끔)', '256: 2×8', '256: 16×1', '512: 1랭크', '512: 16×1']
wall = [15.6, 32.7, None, 48.2, 44, 109]
steps = [34, 34, 34, 68, 7, 55]
cols = ['#1f77b4', '#1f77b4', '#1f77b4', '#ff7f0e', '#d62728', '#ff7f0e']
xs = range(len(cases))
b.bar(xs, steps, color=cols, alpha=.8)
for x, s, w in zip(xs, steps, wall):
    b.annotate('%d 스텝' % s + ('\n%.0f s' % w if w else ''), (x, s), textcoords='offset points', xytext=(0, 3), ha='center', fontsize=8.5)
b.set_xticks(list(xs)); b.set_xticklabels(cases, fontsize=8.5)
b.set_ylabel('같은 구간의 매크로 스텝 수'); b.set_ylim(0, 85)
b.set_title('(b) 경계에 걸친 패치 → 국소 틱 포기 → 스텝 증가', loc='left')
b.grid(alpha=.3, axis='y')
fig.suptitle('MPI 분산 실행기 (v211) 정정된 측정: 형제 코어 비움, 정상 상태 (첫 계산 제외)', fontsize=11.5)
fig.text(0.01, 0.01, '256: t=7.5→7.502, 512: t=2.0→2.0002. 2랭크는 경계가 전단층에서 멀어 1랭크와 같은 패치 일정. '
         '4랭크 이상은 패치가 경계에 닿으면 그 스텝을 가장 작은 셀 한계로 진행 (4.2 미구현).', fontsize=8.5, color='0.3')
fig.tight_layout(rect=(0, 0.04, 1, 0.94))
fig.savefig(sys.argv[1], dpi=140); print('wrote', sys.argv[1])
