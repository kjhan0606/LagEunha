#!/usr/bin/env python3
"""Rank-count test of the DR KH 256 run (user 2026-12-05: more MPI ranks on the same cores). From the last checked
checkpoint of runs/dr256, advance 0.001 with the same binary / parameters / environment and N ranks x T threads.
Writes only below runs/dr256_ranktest/. usage: ranktest.py <ranks> <threads>"""
import json, os, shutil, struct, subprocess, sys, time
from pathlib import Path
R = Path('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs'); OUT = R/'dr256_ranktest'
SRC = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/KhReproducibleInverse_20261116_v1/deployment/continuation/to_t4p0/attempt_471716_1795125883794232776')
nr, nt = int(sys.argv[1]), int(sys.argv[2])
src = Path(json.loads((R/'dr256/to_t4.30/checked.json').read_text())['checkpoint']); t0 = 4.30; goal = t0+0.001
saved = json.loads((SRC/'environment.json').read_text()); cmd = json.loads((SRC/'command.json').read_text())
cmd[cmd.index('-n')+1] = str(nr)
live = ('SLURM', 'CUDA_VISIBLE_DEVICES', 'GPU_DEVICE_ORDINAL', 'ROCR_VISIBLE_DEVICES', 'TMPDIR', 'HOSTNAME', 'PWD', 'OLDPWD', 'SHLVL', 'I_MPI_HYDRA', 'OMPI_MCA')
base = {k: v for k, v in saved.items() if not k.startswith(live)}
base.update({k: v for k, v in os.environ.items() if k.startswith(live)})
seg = OUT/('r%d_t%d' % (nr, nt)); (seg/'tmp').mkdir(parents=True, exist_ok=True); (OUT/'cuda_cache').mkdir(exist_ok=True)
shutil.copy2(src, seg/'khout.000001.dat'); shutil.copy2(str(src)+'.dye', seg/'khout.000001.dat.dye'); shutil.copy2(SRC/'params.dat', seg/'params.dat')
env = dict(base, HYDRO_TSTOP=repr(goal), EUNHA_DUMP_DT=repr(goal), TMPDIR=str(seg/'tmp'), OMP_NUM_THREADS=str(nt), CUDA_CACHE_PATH=str(OUT/'cuda_cache'),
           GFS_MATERIAL_TRACE_FAILURE_DUMP=str(seg/'csr_failure.bin'))
json.dump(env, open(seg/'environment.json', 'w'), indent=1); json.dump(cmd, open(seg/'command.json', 'w'))
s = time.time()
with open(seg/'log', 'w') as lg: rc = subprocess.run(cmd, cwd=seg, env=env, stdout=lg, stderr=subprocess.STDOUT).returncode
steps = sum(1 for l in open(seg/'log', errors='ignore') if l.startswith('Time='))
open(OUT/'results.txt', 'a').write('ranks %d threads %d rc %d wall %.1f s steps %d\n' % (nr, nt, rc, time.time()-s, steps))
