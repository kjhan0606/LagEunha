"""Rebuild libstandard1d.so and suite_checked from src1d/<src> with the archived gcc commands.

usage: python3 build1d.py OUT_DIR [SRC_DIR]   (SRC_DIR default: src1d/src)
Only the source directory and the output paths of lib-command.json / command.json are replaced.
"""
import hashlib, json, subprocess, sys
from pathlib import Path

here = Path(__file__).resolve().parent
CN = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/VariationalGeometricSupport_20261122_v1/orbit/forest_kinetic_bins/certified_native')
orig = CN / 'planar_reduction/line_shared_contact'
out = Path(sys.argv[1]).resolve(); out.mkdir(parents=True, exist_ok=True)
src = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else here / 'src'
record = {}
for name, target in (('lib-command.json', 'libstandard1d.so'), ('command.json', 'suite_checked')):
    cmd = json.loads((here / name).read_text())
    cmd = [a.replace(str(orig / 'src'), str(src)) for a in cmd]
    assert cmd[-2] == '-o'
    cmd[-1] = str(out / target)
    assert not any(str(orig) in a for a in cmd), cmd
    with (out / (target + '.log')).open('w') as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    record[target] = dict(command=cmd, sha256=hashlib.sha256((out / target).read_bytes()).hexdigest())
(out / 'build.json').write_text(json.dumps(record, indent=2))
print(out, {k: v['sha256'][:12] for k, v in record.items()})
