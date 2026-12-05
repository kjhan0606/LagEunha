"""MPI scaling of the distributed block evaluation (2026-12-05).

Reads the [DIST_TEST] lines of runs/halo_test/<run>/log (build2d/v204/v205, KH 256x512 Re 1e5, t=7.5, 131072 cells):
every rank evaluates a block made of its own particles and the ppadding() halo; rank 0 evaluates the whole mesh of the
same state (fresh workspace) as the reference. Times are those of one evaluation with a fresh workspace (first call).

usage: python3 mpi_scaling_fig.py <out.png>
"""
import re, sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

for f in ('/home/kjhan/.fonts/NotoSansCJKkr-Regular.otf', '/home/kjhan/.fonts/NotoSansCJKkr-Bold.otf'):
    font_manager.fontManager.addfont(f)
plt.rcParams.update({'font.family': 'Noto Sans CJK KR', 'axes.unicode_minus': False, 'font.size': 10})

RUNS = Path('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/halo_test')
BINS = ['<1', '<2', '<4', '<8', '<16', '<32', '<64', '>=64']


def parse(run):
    txt = (RUNS/run/'log').read_text(errors='ignore').splitlines()
    out = {'ref': None, 'cases': []}
    cur = None
    for line in txt:
        m = re.search(r'reference: whole mesh on rank 0, ok 1, ([0-9.]+) s', line)
        if m:
            out['ref'] = float(m.group(1))
        m = re.search(r'=== ranks (\d+), halo ([0-9.]+) spacings .*exchange in the sweeps (\w+)', line)
        if m:
            cur = {'ranks': int(m.group(1)), 'halo': float(m.group(2)), 'sync': m.group(3) == 'ON'}
            out['cases'].append(cur)
            continue
        if cur is None:
            continue
        m = re.search(r'slots \d+ \(([0-9.]+) n\)', line)
        if m:
            cur['slots'] = float(m.group(1))
        m = re.search(r'blocks failed (\d+)', line)
        if m:
            cur['failed'] = int(m.group(1))
        m = re.search(r'ppadding ([0-9.]+) s, build \(\+plan\) ([0-9.]+) s, evaluate ([0-9.]+) s \(exchange ([0-9.]+) s', line)
        if m:
            cur['pad'], cur['build'], cur['eval'], cur['xch'] = map(float, m.groups())
        m = re.match(r'\[DIST_TEST\]\s+(Fx|Fy|Wdot|Vdot|heat|V|bound)\s+((?:[0-9.e+-]+\s*){8})$', line)
        if m:
            cur[m.group(1)] = [float(v) for v in m.group(2).split()]
    return out


# 16 cores: ranks x threads = 16 (the 2 x 16 run gives the 1-rank 16-thread reference of rank 0)
cfg = {1: 'sc_r2t16', 2: 'sc_r2t8', 4: 'sc_r4t4', 8: 'sc_r8t2', 16: 'sc_r16t1'}
data = {r: parse(run) for r, run in cfg.items()}
xcfg = {2: 'scx_r2t8', 4: 'scx_r4t4', 8: 'scx_r8t2', 16: 'scx_r16t1'}      # halo 9, exchange in the sweeps (v205)
xdata = {r: parse(run)['cases'][0] for r, run in xcfg.items()}
omp = {16: data[1]['ref'], 8: data[2]['ref'], 4: data[4]['ref'], 2: data[8]['ref'], 1: data[16]['ref']}   # 1 rank, T threads
t1 = omp[1]
halos = [20.0, 12.0, 7.0]
colors = {20.0: '#1f77b4', 12.0: '#2ca02c', 7.0: '#d62728', 9.0: 'k', 5.0: '#8c564b'}
lab = {20.0: '헤일로 20칸, 교환 없음 (정확)', 12.0: '헤일로 12칸, 교환 없음 (경계 셀 오차 1e-6)', 7.0: '헤일로 7칸, 교환 없음 (경계 셀 오차 1e-2)'}


def case(r, halo, sync=False):
    for c in data[r]['cases']:
        if c['halo'] == halo and c['sync'] == sync:
            return c
    return None


fig, ax = plt.subplots(2, 2, figsize=(12, 9))
fig.suptitle('2D 동적 변분, KH 256×512 (131,072셀), 전체 격자 계산 1회: 블록 = 자기 입자 + k-section 헤일로 (ppadding)',
             fontsize=11.5)

# (a) 16 cores, ranks x threads
a = ax[0, 0]
rk = [2, 4, 8, 16]
for hw in halos:
    ts = [case(r, hw)['eval'] for r in rk]
    a.plot([1]+rk, [omp[16]]+ts, 'o-', color=colors[hw], label=lab[hw], alpha=.75)
a.plot([1]+rk, [omp[16]]+[xdata[r]['eval'] for r in rk], '*-', color='k', ms=11, lw=2, label='헤일로 9칸 + 반복 사이 교환 (정확)')
a.axhline(t1/16, color='k', ls='--', lw=1, label=f'이상적 (1코어 {t1:.2f} s / 16)')
a.set_xscale('log', base=2)
a.set_xticks([1, 2, 4, 8, 16])
a.set_xticklabels(['1×16\n(OpenMP만)', '2×8', '4×4', '8×2', '16×1'])
a.set_xlabel('랭크 × 스레드 (16코어 고정)')
a.set_ylabel('가장 느린 랭크의 계산 시간 [s]')
a.set_ylim(0, 0.75)
a.set_xlim(0.8, 26)
a.set_title('(a) 같은 16코어: 랭크를 늘릴수록 빠름', loc='left')
for hw in halos:
    t = case(16, hw)['eval']
    a.annotate(f'{t1/16/t*100:.0f}%', (16, t), textcoords='offset points', xytext=(7, -3), color=colors[hw], fontsize=8.5)
t = xdata[16]['eval']
a.annotate(f'효율 {t1/16/t*100:.0f}%', (16, t), textcoords='offset points', xytext=(7, 5), color='k', fontsize=9, weight='bold')
a.annotate(f'효율 {t1/16/omp[16]*100:.0f}%', (1, omp[16]), textcoords='offset points', xytext=(-8, -16), fontsize=8.5)
a.legend(fontsize=8.5, loc='upper right')
a.grid(alpha=.3)

# (b) OpenMP threads of one rank against MPI ranks of one thread
b = ax[0, 1]
T = sorted(omp)
b.plot(T, [omp[t] for t in T], 's-', color='0.3', label='1랭크, OpenMP 스레드')
b.plot([16], [xdata[16]['eval']], '*', color='k', ms=13, label='16랭크×1스레드, 헤일로 9칸 + 교환 (정확)')
b.plot([16], [case(16, 20.0)['eval']], 'o', color=colors[20.0], ms=8, label='16랭크×1스레드, 헤일로 20칸 (정확)')
b.plot(T, [t1/t for t in T], 'k--', lw=1, label='이상적')
b.set_xscale('log', base=2)
b.set_yscale('log')
b.set_xticks(T)
b.set_xticklabels([str(t) for t in T])
b.set_yticks([0.2, 0.3, 0.5, 1, 2, 3])
b.set_yticklabels(['0.2', '0.3', '0.5', '1', '2', '3'])
b.minorticks_off()
b.set_xlabel('코어 수')
b.set_ylabel('계산 시간 [s]')
b.set_title('(b) OpenMP 스레드 확장과 MPI 랭크 (16코어)', loc='left')
b.legend(fontsize=8.5)
b.grid(alpha=.3, which='both')

# (c) halo overhead
c = ax[1, 0]
for hw in halos:
    c.plot(rk, [case(r, hw)['slots'] for r in rk], 'o-', color=colors[hw], label=f'헤일로 {hw:.0f}칸', alpha=.75)
c.plot(rk, [xdata[r]['slots'] for r in rk], '*-', color='k', ms=11, lw=2, label='헤일로 9칸 (교환과 함께 정확)')
c.set_xscale('log', base=2)
c.set_xticks(rk)
c.set_xticklabels([str(r) for r in rk])
c.set_xlabel('랭크 수')
c.set_ylabel('계산하는 셀 수 / 전체 셀 수')
c.set_title('(c) 헤일로 때문에 더 계산하는 양', loc='left')
pads = [case(r, hw)['pad'] for r in rk for hw in halos]
c.text(0.03, 0.97, f'k-section 헤일로 교환 (ppadding) 1회:\n{min(pads)*1e3:.0f}–{max(pads)*1e3:.0f} ms '
       f'(계산 1회의 1–6 %)', transform=c.transAxes, va='top', fontsize=8.5)
c.legend(fontsize=8.5, loc='upper left', bbox_to_anchor=(0.0, 0.86))
c.grid(alpha=.3)

# (d) accuracy against halo width without the exchange in the sweeps
d = ax[1, 1]
r4 = parse('sync_r4_off')
for r, mk in ((2, 'v'), (4, 'o'), (8, 's'), (16, 'D')):
    cs = sorted((cc for cc in (r4['cases'] if r == 4 else data[r]['cases']) if not cc['sync']), key=lambda cc: cc['halo'])
    d.plot([cc['halo'] for cc in cs], [max(max(cc['Vdot']), max(cc['Fx']), max(cc['Fy'])) for cc in cs],
           marker=mk, ls='-', label=f'{r}랭크, 교환 없음', alpha=.75)
sync = None
try:
    sync = parse('sync5_r4_on')
except FileNotFoundError:
    pass
if sync and sync['cases'] and all(cc.get('failed', 1) == 0 and 'Vdot' in cc for cc in sync['cases']):
    cs = sorted(sync['cases'], key=lambda cc: cc['halo'])
    d.plot([cc['halo'] for cc in cs], [max(max(cc['Vdot']), max(cc['Fx']), max(cc['Fy'])) for cc in cs],
           marker='*', ms=13, ls='-', lw=2, color='k', label='4랭크, 반복 사이 교환 (v205)')
d.set_yscale('log')
d.set_xlabel('헤일로 폭 [평균 셀 간격]')
d.set_ylabel('max |블록 − 전체| / max|전체|  (힘, 부피 변화율)')
d.set_title('(d) 헤일로 폭과 정확도: 가중치 반복 사이 교환의 효과', loc='left')
d.axhspan(1e-16, 1e-10, color='0.9', zorder=0)
d.text(14, 1e-14, '반올림 수준', ha='center', fontsize=9, color='0.35')
d.legend(fontsize=8.5)
d.grid(alpha=.3, which='both')

fig.text(0.01, 0.005, '시간: 새 작업 공간의 첫 계산 1회 (가장 느린 랭크). 같은 설정의 반복 측정에서 ±20 % 차이. '
         '작업 공간을 재사용하면 1랭크·다랭크 모두 약 0.55–0.6배로 줄어듦.', fontsize=8.5, color='0.3')
fig.tight_layout(rect=(0, 0.02, 1, 0.96))
fig.savefig(sys.argv[1], dpi=140)
print('wrote', sys.argv[1])
print('OpenMP (1 rank) T:time', omp)
for r in rk:
    print(r, [(hw, case(r, hw)['eval'], case(r, hw)['slots'], case(r, hw)['pad']) for hw in halos], 'exchange halo 9:', xdata[r]['eval'], xdata[r]['slots'], xdata[r]['xch'])
