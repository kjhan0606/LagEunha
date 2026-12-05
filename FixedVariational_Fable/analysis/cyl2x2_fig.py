#!/usr/bin/env python3
"""Astra consultation 8 experiment (runs/cyl2x2): restart of the Re 20 cylinder from t=10 with
A current contact + diffusion caps, B elastic contact + caps, C current contact without caps, D elastic without caps.
Plots the tracked pair (ids 64074/64075): separation / sqrt(V), approach speed, wall gaps; failures and contacts.
  cyl2x2_fig.py <out.png>"""
import sys, re, glob
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager
for f in ('/home/kjhan/.fonts/NotoSansCJKkr-Regular.otf',):
    font_manager.fontManager.addfont(f)
plt.rcParams.update({'font.family': 'Noto Sans CJK KR', 'axes.unicode_minus': False, 'font.size': 10})
R = Path('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/cyl2x2')
cases = [('A_base', 'A: 현재 접촉 + 상한 (생산과 같음)', 'k'), ('B_elastic', 'B: 탄성 접촉 + 상한', '#d62728'),
         ('C_nocap', 'C: 현재 접촉, 상한 없음', '#1f77b4'), ('D_elastic_nocap', 'D: 탄성 접촉, 상한 없음', '#2ca02c'),
         ('E_rowsum', 'E: 현재 접촉, 행 합 상한 (v212 시험)', '#9467bd')]
data = {}
for key, lab, col in cases:
    t, d, ap, g1, g2 = [], [], [], [], []
    fails, contacts, stop = [], [], None
    log = R/key/'log'
    if not log.exists():
        continue
    for line in open(log, errors='ignore'):
        if line.startswith('[TRACK]'):
            m = re.search(r't=(\S+) ids \S+ \S+ d (\S+) d/sqrtV (\S+) approach (\S+) wall gaps (\S+) (\S+)', line)
            if m:
                t.append(float(m.group(1))); d.append(float(m.group(3))); ap.append(float(m.group(4)))
                g1.append(abs(float(m.group(5)))); g2.append(abs(float(m.group(6))))
        elif line.startswith('[BLOCK_KDK_FAIL] t='):
            m = re.search(r't=(\S+)', line); fails.append(float(m.group(1)))
        elif line.startswith('[WALL_CONTACT]'):
            m = re.search(r't=(\S+) H=(\S+) contacts (\d+) impulse on the wall (\S+) (\S+)', line)
            if m:
                contacts.append((float(m.group(1)), float(m.group(2)), int(m.group(3)), float(m.group(4)), float(m.group(5))))
        elif 'variational_pressure_stop' in line and 'RK4_FAILURE_SNAPSHOT' in line:
            m = re.search(r't_start=([0-9.eE+-]+)', line); stop = float(m.group(1)) if m else None
    data[key] = dict(t=np.array(t), d=np.array(d), ap=np.array(ap), g1=np.array(g1), g2=np.array(g2), fails=np.array(fails),
                     contacts=np.array(contacts) if contacts else np.zeros((0, 5)), stop=stop, lab=lab, col=col)
fig, ax = plt.subplots(2, 2, figsize=(13, 8.5))
a, b, c, e = ax[0, 0], ax[0, 1], ax[1, 0], ax[1, 1]
for key, v in data.items():
    if len(v['t']):
        a.semilogy(v['t'], v['d'], '-', color=v['col'], lw=1, label=v['lab']+(' — 정지 t=%.5f' % v['stop'] if v['stop'] else ''))
        b.plot(v['t'], v['ap'], '-', color=v['col'], lw=.7, alpha=.8)
        c.semilogy(v['t'], np.maximum(np.minimum(v['g1'], v['g2']), 1e-12)/0.025, '-', color=v['col'], lw=.7, alpha=.8)
    if len(v['fails']):
        e.plot(np.sort(v['fails']), np.arange(1, len(v['fails'])+1), '-', color=v['col'], label=v['lab'])
a.set_ylabel('쌍의 간격 / √V'); a.set_title('(a) 추적한 쌍 (id 64074, 64075)의 간격', loc='left'); a.legend(fontsize=8); a.grid(alpha=.3, which='both')
b.set_ylabel('접근 속도 (양수 = 다가감)'); b.set_title('(b) 쌍의 접근 속도', loc='left'); b.grid(alpha=.3)
c.set_ylabel('벽(다각형)까지 거리 / h (두 생성점 중 작은 쪽)'); c.set_title('(c) 쌍의 벽 거리', loc='left'); c.grid(alpha=.3, which='both')
e.set_ylabel('재시도된 실패 수 (누적)'); e.set_title('(d) 실패 (BLOCK_KDK_FAIL) 누적', loc='left'); e.legend(fontsize=8); e.grid(alpha=.3)
for x in (a, b, c, e):
    x.set_xlabel('t')
fig.suptitle('원기둥 Re 20, t=10 재시작 실험 (아스트라 자문 8): 접촉 규칙 × 확산 상한, E = 행 합 상한', fontsize=11.5)
fig.tight_layout(rect=(0, 0, 1, .96)); fig.savefig(sys.argv[1], dpi=140); print('wrote', sys.argv[1])
for key, v in data.items():
    ct = v['contacts']
    imp = ct[:, 3].sum()/max(ct[:, 1].sum(), 1e-30) if len(ct) else 0
    print('%-16s t reached %.5f stop %s failures %d, pair min d/sqrtV %.2e, contacts per macro step %.1f, mean contact force on the wall x %.3e (Cd share %.3f)' % (
        key, v['t'].max() if len(v['t']) else float('nan'), v['stop'], len(v['fails']), v['d'].min() if len(v['d']) else float('nan'),
        ct[:, 2].mean() if len(ct) else 0, imp, 2*imp))
