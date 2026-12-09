#!/usr/bin/env python3
"""Launch one 2D native run the way the Nov-25 from-IC runs were launched.

Mirrors certified_native/pressure_work_3d/rt2d-contact-cost/compare_forward_support_sedov.py:main
(KH/Sedov) and VariationalSharedFaceEvolution_20261120_v1/branch.py (Gresho):
archived env json + toolchain runtime paths + LD_PRELOAD of the operator library.

  run2d.py --env env/gresho.json --ic <khout.000001.dat> --out <dir> --tstop 0.002
           [--exe EXE] [--lib LIB] [--cores 24-31] [--dump-dt X] [--set KEY=VAL ...]
"""
import argparse, json, os, shutil, struct, subprocess, sys
import threading, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
BUILD = HERE.parent/'build2d'
RUNTIME = Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/'
               'MaterialVolume_20261105/material_finite_slack_20261107_v1/native_runtime_paths.json')


def stamp(path):
    with open(path, 'rb') as f:
        f.seek(-52, 2)
        return struct.unpack('<d', f.read(8))[0]


def physical(cpus):
    """One logical CPU per physical core, in the order given."""
    seen, keep = set(), []
    for c in cpus:
        try:
            sib = Path(f'/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list').read_text().strip()
        except OSError:
            sib = str(c)
        if sib not in seen:
            seen.add(sib); keep.append(c)
    return keep


def pin_threads(proc, cpus, out):
    """Pin the threads of the run one per physical core: the process id (nice -> taskset -> native.exe exec in place) is the
    main thread; the other threads follow in order of creation. Threads beyond the number of cores keep the whole mask.
    Repeats while the run lives, because the worker teams are created at the first parallel regions."""
    cores, done, start = physical(cpus), {}, time.time()
    while proc.poll() is None:
        try:
            tids = sorted(int(x) for x in os.listdir(f'/proc/{proc.pid}/task'))
        except OSError:
            break
        order = [proc.pid] + [x for x in tids if x != proc.pid]
        changed = False
        for k, tid in enumerate(order):
            want = cores[k] if k < len(cores) else None
            if done.get(tid, -1) == want or want is None:
                continue
            try:
                os.sched_setaffinity(tid, {want}); done[tid] = want; changed = True
            except OSError:
                pass
        if changed:
            (out/'pin.json').write_text(json.dumps(dict(pid=proc.pid, cores=cores, threads=len(order),
                                                        pinned={str(k): v for k, v in done.items()}), indent=1)+'\n')
        time.sleep(1 if time.time()-start < 120 else 20)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--env', required=True, type=Path)
    p.add_argument('--ic', required=True, type=Path)
    p.add_argument('--params', type=Path, help='default: params.dat next to --ic')
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--tstop', required=True, type=float)
    p.add_argument('--exe', type=Path, default=BUILD/'native.exe')
    p.add_argument('--lib', type=Path, default=BUILD/'libpressure_variational.so')
    p.add_argument('--cores', default='24-31')
    p.add_argument('--bind', default='false', help="OMP_PROC_BIND; default 'false': threads float inside the taskset mask. "
                   "Do not use close/spread: native.exe loads libgomp and libiomp5; libgomp pins the initial thread to one "
                   "place and libiomp5 (KMP_AFFINITY=disabled) workers inherit that single core")
    p.add_argument('--pin', default='1', help="1 (default): the launcher pins every thread of the run to its own physical core of "
                   "--cores (one logical CPU per core; main thread first, workers in order of creation), because the two OpenMP "
                   "runtimes of native.exe cannot bind themselves (see --bind) and floating threads share cores. 0: threads float. "
                   "Not applied with --ranks > 1.")
    p.add_argument('--dump-dt')
    p.add_argument('--nice', type=int, default=5)
    p.add_argument('--ranks', type=int, default=1, help='MPI ranks (mpirun -np); OMP_NUM_THREADS is then threads per rank')
    p.add_argument('--set', action='append', default=[], metavar='KEY=VAL')
    a = p.parse_args()

    archived = {k: v for k, v in json.loads(a.env.read_text()).items() if not k.startswith('_')}
    cpus = []
    for part in a.cores.split(','):
        lo, _, hi = part.partition('-')
        cpus += list(range(int(lo), int(hi or lo) + 1))
    first, last = 0, len(cpus) - 1
    threads = last - first + 1
    t0 = stamp(a.ic)
    prefix = {'rt': 'rtout', 'cylinder': 'cylmat'}.get(archived.get('EUNHA_IC'), 'khout')
    index = 2 if prefix == 'cylmat' else 1
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    (out/'tmp').mkdir()
    shutil.copyfile(a.ic, out/f'{prefix}.{index:06d}.dat')
    if t0 > 0 and Path(str(a.ic)+'.dye').is_file():
        shutil.copyfile(str(a.ic)+'.dye', out/f'{prefix}.{index:06d}.dat.dye')
    for suffix in ('.exterior', '.stream'):
        if prefix == 'cylmat':
            shutil.copyfile(str(a.ic)+suffix, out/f'{prefix}.{index:06d}.dat{suffix}')
    if prefix == 'cylmat':
        # same relabelling as VariationalCylinderFaceResponse_20261120_v1/run.py: the archived variational
        # checkpoint carries the older stream tag; the record layout is unchanged
        stream = out/f'{prefix}.{index:06d}.dat.stream'
        raw = stream.read_bytes()
        if raw[:8] == b'GFSVCPV2':
            stream.write_bytes(b'GFSVFRC1'+raw[8:])
    shutil.copyfile(a.params or a.ic.parent/'params.dat', out/'params.dat')

    env = {k: v for k, v in os.environ.items()
           if not k.startswith(('GFS_', 'EUNHA_', 'HYDRO_', 'LAG_', 'SEDOV_', 'LD_PRELOAD', 'VAR_'))}
    env.update(json.loads(RUNTIME.read_text()))
    env.pop('I_MPI_PMI_LIBRARY', None)
    env.update(I_MPI_PIN='0', I_MPI_FABRICS='shm', KMP_AFFINITY='disabled', KMP_BLOCKTIME='0',
               MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', CUDA_VISIBLE_DEVICES='')
    # 2026-12-09: shm alone cannot reach another node (ranks on 2 nodes died at start-up with SIGFPE); several nodes
    # of a Slurm allocation use the default fabric (shm within a node, ofi between nodes)
    if a.ranks > 1 and int(os.environ.get('SLURM_NNODES', '1')) > 1:
        env.pop('I_MPI_FABRICS', None)
    env.update({k: str(v) for k, v in archived.items() if k != 'LD_LIBRARY_PATH'})
    lib = a.lib.resolve(strict=True)
    env.update(OMP_NUM_THREADS=str(threads), OMP_PROC_BIND=a.bind, OMP_STACKSIZE='128M',
               OMP_WAIT_POLICY='PASSIVE', LD_PRELOAD=str(lib),
               LD_LIBRARY_PATH=str(lib.parent)+':'+env['LD_LIBRARY_PATH'],
               TMPDIR=str(out/'tmp'), HYDRO_TSTOP=repr(a.tstop), GFS_KDK_MAX_WINDOW=repr(a.tstop-t0),
               GFS_EXACT_STOP='1',
               **({} if a.bind=='false' else dict(OMP_PLACES='cores')), GFS_MATERIAL_TRACE_FAILURE_DUMP=str(out/'failed_edges.bin'))
    if a.dump_dt:
        env['EUNHA_DUMP_DT'] = a.dump_dt
    for kv in a.set:
        k, v = kv.split('=', 1)
        env[k] = v
    (out/'environment.json').write_text(json.dumps(
        {k: v for k, v in sorted(env.items())
         if k.startswith(('GFS_', 'LAG_', 'EUNHA_', 'HYDRO_', 'OMP_', 'MKL_', 'LD_PRELOAD', 'SEDOV_'))},
        indent=2)+'\n')
    mpi = ['/opt/ohpc/pub/intel/oneapi/mpi/2021.17/bin/mpirun', '-np', str(a.ranks)] if a.ranks > 1 else []
    cmd = ['nice', '-n', str(a.nice), 'taskset', '-c', a.cores, *mpi, str(a.exe.resolve(strict=True)), 'params.dat', str(index)]
    (out/'launch.json').write_text(json.dumps(dict(cmd=cmd, ic=str(a.ic), t0=t0, tstop=a.tstop), indent=2)+'\n')
    with (out/'log').open('x') as log:
        proc = subprocess.Popen(cmd, cwd=out, env=env, stdout=log, stderr=log)
        if a.pin == '1' and a.ranks == 1:
            threading.Thread(target=pin_threads, args=(proc, cpus, out), daemon=True).start()
        rc = proc.wait()
    final = max(out.glob(f'{prefix}.*.dat'), key=stamp)
    print(json.dumps(dict(rc=rc, t0=t0, end=stamp(final), output=str(final))))
    sys.exit(rc)


if __name__ == '__main__':
    main()
