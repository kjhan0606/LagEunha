#!/usr/bin/env python3
"""Dynamic Riemann run of the cylinder (inviscid, free-slip wall: the Riemann material path has no viscosity) with the
archived binary and environment of the manuscript's Mach-3 reference (cylinder_stationary_wall_20261109_v1). Reads the
main tree only. Needs the local GPU (kernels for sm_89).

  riemann_cyl_run.py --ic <cylmat.NNNNNN.dat> --pressure P --out <dir> --cores 57,58 --tstop T [--astep 0.5]"""
import argparse, json, os, re, shutil, subprocess, struct
from pathlib import Path
C = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'); M = C/'Research/MaterialVolume_20261105'
REF = M/'material_pressure_acceleration_20261107_v1/cylinder_stationary_wall_20261109_v1'
def stamp(p):
    with open(p, 'rb') as f:
        f.seek(-52, 2); return struct.unpack('<d', f.read(8))[0]
ap = argparse.ArgumentParser(); ap.add_argument('--ic', required=True, type=Path); ap.add_argument('--pressure', required=True)
ap.add_argument('--out', required=True, type=Path); ap.add_argument('--cores', required=True); ap.add_argument('--tstop', required=True)
ap.add_argument('--astep', default='0.5'); ap.add_argument('--set', action='append', default=[]); a = ap.parse_args()
out = a.out.resolve(); out.mkdir(parents=True, exist_ok=False); idx = int(a.ic.name.split('.')[1])
for s in ('', '.exterior', '.stream'): shutil.copyfile(str(a.ic)+s, out/(a.ic.name+s))
p = (REF/'matched800_t025025/params.dat').read_text()
p, n1 = re.subn(r'(define CYL pressure\s*=\s*)\S+', r'\g<1>'+a.pressure, p); p, n2 = re.subn(r'(define Astep\s*=\s*)\S+', r'\g<1>'+a.astep, p)
assert n1 == 1 and n2 == 1; (out/'params.dat').write_text(p)
env = {k: v for k, v in os.environ.items() if not k.startswith(('GFS_', 'EUNHA_', 'HYDRO_', 'LAG_', 'SEDOV_', 'LD_PRELOAD'))}
env.update(json.loads((M/'material_finite_slack_20261107_v1/native_runtime_paths.json').read_text())); env.pop('I_MPI_PMI_LIBRARY', None)
e = json.loads((REF/'matched800_t350025/environment.json').read_text()); cpus = a.cores.split(',')
e.update(HYDRO_TSTOP=a.tstop, OMP_NUM_THREADS=str(len(cpus)), OMP_PLACES=','.join('{%s}' % c for c in cpus), I_MPI_PIN='0')
for kv in a.set:
    k, _, v = kv.partition('='); e[k] = v
env.update({k: str(v) for k, v in e.items()}); (out/'environment.json').write_text(json.dumps(e, indent=1))
(out/'OWNER.txt').write_text('project: LagForce FixedVariational (Fable)\nrepo: /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1\npurpose: dynamic Riemann subsonic cylinder (inviscid)\nDO_NOT_CANCEL\n')
with (out/'log').open('w') as log:
    rc = subprocess.run(['nice', '-n', '10', 'taskset', '-c', a.cores, str(REF/'native/native.exe'), 'params.dat', str(idx)], cwd=out, env=env, stdout=log, stderr=log).returncode
final = max(out.glob('cylmat.*.dat'), key=stamp); print(json.dumps(dict(rc=rc, end=stamp(final), output=str(final))), flush=True)
