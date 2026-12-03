#!/usr/bin/env python3
"""DR (dynamic Riemann) KH 256x512, Re = 1e5: continue the main-tree trajectory from its checkpoint at t = 4 in segments of
0.05 (same binary, parameter file, environment and command as the last main-tree segment; only the stop time, the output
directory and the scheduler variables differ). Writes only below runs/dr256/. Restartable: the last segment with a
checked.json is the source of the next one. Resubmits itself when the job has run longer than RESUBMIT_AFTER seconds."""
import json, os, shutil, struct, subprocess, sys, time
from pathlib import Path
OUT = Path('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/dr256')
SRC = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/KhReproducibleInverse_20261116_v1/deployment/continuation/to_t4p0/attempt_471716_1795125883794232776')
TARGET = float(os.environ.get('DR256_TARGET', '10.0')); STEP = 0.05
RESUBMIT_AFTER = float(os.environ.get('DR256_RESUBMIT_AFTER', 36*3600)); T0 = time.time()
JOBS = OUT.parent/'JOBS.txt'


def log(s):
    with open(JOBS, 'a') as f: f.write('[%s] dr256_chain: %s\n' % (time.strftime('%Y-%m-%d %H:%M'), s))


def stamp(p):
    with open(p, 'rb') as f:
        f.seek(-52, 2); return struct.unpack('d', f.read(8))[0]


def latest():
    best = (4.0, SRC/'khout.001621.dat')
    for c in OUT.glob('to_t*/checked.json'):
        r = json.loads(c.read_text())
        if r['time'] > best[0]: best = (r['time'], Path(r['checkpoint']))
    return best


def main():
    saved = json.loads((SRC/'environment.json').read_text()); cmd = json.loads((SRC/'command.json').read_text())
    live = ('SLURM', 'CUDA_VISIBLE_DEVICES', 'GPU_DEVICE_ORDINAL', 'ROCR_VISIBLE_DEVICES', 'TMPDIR', 'HOSTNAME', 'PWD', 'OLDPWD', 'SHLVL', 'I_MPI_HYDRA', 'OMPI_MCA')
    base = {k: v for k, v in saved.items() if not k.startswith(live)}
    base.update({k: v for k, v in os.environ.items() if k.startswith(live)})
    base['CUDA_CACHE_PATH'] = str(OUT/'cuda_cache'); (OUT/'cuda_cache').mkdir(exist_ok=True)
    while True:
        t, src = latest()
        if t >= TARGET-1e-9: log('done to t=%g' % t); return 0
        if time.time()-T0 > RESUBMIT_AFTER:
            r = subprocess.run(['sbatch', str(OUT.parent/'LAGFORCE_dr256.sbatch')], capture_output=True, text=True)
            log('resubmitted at t=%g: %s %s' % (t, r.stdout.strip(), r.stderr.strip())); return 0
        goal = round(t+STEP, 6); seg = OUT/('to_t%.2f' % goal)
        if seg.exists(): seg.rename(OUT/('to_t%.2f.incomplete_%d' % (goal, int(time.time()))))
        (seg/'tmp').mkdir(parents=True)
        shutil.copy2(src, seg/'khout.000001.dat'); shutil.copy2(str(src)+'.dye', seg/'khout.000001.dat.dye')
        shutil.copy2(SRC/'params.dat', seg/'params.dat')
        env = dict(base, HYDRO_TSTOP=repr(goal), EUNHA_DUMP_DT=repr(goal), TMPDIR=str(seg/'tmp'),
                   GFS_MATERIAL_TRACE_FAILURE_DUMP=str(seg/'csr_failure.bin'))
        json.dump(env, open(seg/'environment.json', 'w'), indent=1); json.dump(cmd, open(seg/'command.json', 'w'))
        s = time.time()
        with open(seg/'log', 'w') as lg: rc = subprocess.run(cmd, cwd=seg, env=env, stdout=lg, stderr=subprocess.STDOUT).returncode
        outs = sorted(p for p in seg.glob('khout.*.dat') if p.name != 'khout.000001.dat' and Path(str(p)+'.dye').exists())
        if rc != 0 or not outs or abs(stamp(outs[-1])-goal) > 1e-9:
            log('segment to t=%g FAILED: rc=%d, last output %s, wall %d s' % (goal, rc, outs[-1].name if outs else None, time.time()-s)); return 1
        json.dump(dict(time=goal, checkpoint=str(outs[-1]), source=str(src), wall_seconds=time.time()-s), open(seg/'checked.json', 'w'), indent=1)
        log('segment to t=%g done, %d s' % (goal, time.time()-s))


if __name__ == '__main__':
    sys.exit(main())
