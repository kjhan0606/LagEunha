#!/usr/bin/env python3
"""Dynamic Riemann run of a 2D periodic problem with the archived binary and environment of the manuscript's Gresho
run (common_gresho128_20261109_v1/native.exe, t0002/environment.json). Reads the main tree only.

  riemann_run2d.py --ic <khout.000001.dat> --params <params.dat> --name <prefix> --cores 59,60 [--dt 0.000125]
                   [--dump-dt 0.1] [--set KEY=VAL ...] TARGET [TARGET ...]

Writes runs/<prefix>_t<target> for every target (segments of at most 0.4, the window of the archived environment)."""
import argparse, json, os, shutil, subprocess, sys, struct
from pathlib import Path
here = Path(__file__).resolve().parent
C = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1')
M = C/'Research/MaterialVolume_20261105'
G = M/'material_pressure_acceleration_20261107_v1/common_gresho128_20261109_v1'


def stamp(p):
    with open(p, 'rb') as f:
        f.seek(-52, 2); return struct.unpack('<d', f.read(8))[0]


ap = argparse.ArgumentParser(); ap.add_argument('--ic', required=True, type=Path); ap.add_argument('--params', required=True, type=Path)
ap.add_argument('--name', required=True); ap.add_argument('--cores', required=True); ap.add_argument('--dt'); ap.add_argument('--dump-dt', default='.1')
ap.add_argument('--set', action='append', default=[]); ap.add_argument('targets', nargs='+')
a = ap.parse_args(); ic = a.ic
cpus = []
for part in a.cores.split(','):
    lo, _, hi = part.partition('-'); cpus += list(range(int(lo), int(hi or lo)+1))
for target in a.targets:
    out = here/f'{a.name}_t{target}'
    out.mkdir(exist_ok=False)
    shutil.copyfile(ic, out/'khout.000001.dat'); shutil.copyfile(a.params, out/'params.dat')
    env = {k: v for k, v in os.environ.items() if not k.startswith(('GFS_', 'EUNHA_', 'HYDRO_', 'LAG_', 'SEDOV_', 'LD_PRELOAD'))}
    env.update(json.loads((M/'material_finite_slack_20261107_v1/native_runtime_paths.json').read_text())); env.pop('I_MPI_PMI_LIBRARY', None)
    e = json.loads((G/'t0002/environment.json').read_text())
    e.update(HYDRO_TSTOP=str(target), EUNHA_DUMP_DT=a.dump_dt, OMP_NUM_THREADS=str(len(cpus)), OMP_PROC_BIND='false',
             GFS_MATERIAL_TRACE_FAILURE_DUMP=str(out/'failed.bin'), I_MPI_PIN='0', KMP_AFFINITY='disabled')
    e.pop('OMP_PLACES', None)
    if a.dt: e['GFS_MATERIAL_DT'] = a.dt
    for kv in a.set:
        k, _, v = kv.partition('='); e[k] = v
    env.update({k: str(v) for k, v in e.items()})
    (out/'environment.json').write_text(json.dumps(e, indent=1))
    (out/'OWNER.txt').write_text('project: LagForce FixedVariational (Claude session 2026-11-29)\nrepo: /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1\n'
                                 'purpose: dynamic Riemann counterpart of a new standard test (archived Gresho binary)\nDO_NOT_CANCEL\n')
    with (out/'log').open('w') as log:
        rc = subprocess.run(['nice', '-n', '10', 'taskset', '-c', a.cores, str(G/'native.exe'), 'params.dat', '1'], cwd=out, env=env, stdout=log, stderr=log).returncode
    final = max(out.glob('khout.*.dat'), key=stamp)
    print(json.dumps(dict(target=target, rc=rc, end=stamp(final), output=str(final))), flush=True)
    if rc or abs(stamp(final)-float(target)) > 1e-9: sys.exit(1)
    ic = final
