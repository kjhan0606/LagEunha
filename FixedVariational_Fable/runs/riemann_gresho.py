#!/usr/bin/env python3
"""Riemann reference for long Gresho: continue the archived dynamic-Riemann run (common_gresho128_20261109_v1,
its binary, parameters and environment) from its t=0.6 checkpoint in windows of 0.4. Reads the main tree only;
writes runs/gresho2d_riemann_long_t<target>.   usage: riemann_gresho.py CORES TARGET [TARGET ...]"""
import json, os, shutil, subprocess, sys, struct
from pathlib import Path
here = Path(__file__).resolve().parent
C = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1')
M = C/'Research/MaterialVolume_20261105'
G = M/'material_pressure_acceleration_20261107_v1/common_gresho128_20261109_v1'
def stamp(p):
    with open(p, 'rb') as f:
        f.seek(-52, 2); return struct.unpack('<d', f.read(8))[0]
cores = sys.argv[1]; ic = Path(os.environ.get('RG_IC', str(G/'t06/khout.002401.dat')))
for target in sys.argv[2:]:
    out = here/f'gresho2d_riemann_long_t{target}'
    out.mkdir(exist_ok=False)
    shutil.copyfile(ic, out/'khout.000001.dat'); shutil.copyfile(G/'t06/params.dat', out/'params.dat')
    env = {k: v for k, v in os.environ.items() if not k.startswith(('GFS_', 'EUNHA_', 'HYDRO_', 'LAG_', 'SEDOV_', 'LD_PRELOAD'))}
    env.update(json.loads((M/'material_finite_slack_20261107_v1/native_runtime_paths.json').read_text())); env.pop('I_MPI_PMI_LIBRARY', None)
    a = json.loads((G/'t06/environment.json').read_text())
    a.update(HYDRO_TSTOP=str(target), EUNHA_DUMP_DT='.2', OMP_NUM_THREADS=str(len(cores.split(','))), OMP_PROC_BIND='false',
             GFS_MATERIAL_TRACE_FAILURE_DUMP=str(out/'failed.bin'), I_MPI_PIN='0', KMP_AFFINITY='disabled')
    a.pop('OMP_PLACES', None)
    env.update({k: str(v) for k, v in a.items()})
    (out/'environment.json').write_text(json.dumps(a, indent=1))
    (out/'OWNER.txt').write_text('project: LagForce FixedVariational (Claude session 2026-11-27)\nrepo: /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1\npurpose: Riemann reference for long Gresho (archived binary, continued from its t=0.6 state)\nDO_NOT_CANCEL\n')
    with (out/'log').open('w') as log:
        rc = subprocess.run(['nice', '-n', '10', 'taskset', '-c', cores, str(G/'native.exe'), 'params.dat', '1'], cwd=out, env=env, stdout=log, stderr=log).returncode
    final = max(out.glob('khout.*.dat'), key=stamp)
    print(json.dumps(dict(target=target, rc=rc, end=stamp(final), output=str(final))), flush=True)
    if rc or abs(stamp(final)-float(target)) > 1e-9: sys.exit(1)
    ic = final
