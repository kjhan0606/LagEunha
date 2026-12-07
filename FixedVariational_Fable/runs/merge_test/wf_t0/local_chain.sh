#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
module purge; module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
export PATH=/home/kjhan/miniconda3/bin:$PATH
R=runs/merge_test/wf_t0; ic=runs/subcyl800_m03_re20/ic/cylmat.000002.dat
for T in 2 4 6 8 10 12 14; do o=$R/to_t$T
 if ! grep -q '"rc": 0' $R/local_t$T.out 2>/dev/null; then
  python3 src2d/run2d.py --env runs/subcyl_env_re20c.json --ic $ic --params runs/subcyl800_m03_re20_v197/ic/params.dat --tstop $T --exe build2d/v248/native.exe --lib build2d/v248/libpressure_variational.so --out $o --cores 41-56 --dump-dt 0.25 --set OMP_NUM_THREADS=16 --set GFS_VAR_WALL_FIT=1 > $R/local_t$T.out 2>&1
  echo "[$(date '+%Y-%m-%d %H:%M')] wf_t0 (v248 GFS_VAR_WALL_FIT=1, local) to t=$T: $(tail -c 160 $R/local_t$T.out | tr '\n' ' ')" >> runs/JOBS.txt
  grep -q '"rc": 0' $R/local_t$T.out || exit 1
 fi
 ic=$(python3 -c "import json;print(json.loads(open('$R/local_t$T.out').read().strip().splitlines()[-1])['output'])")
done
