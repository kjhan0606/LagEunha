#!/bin/bash -l
#SBATCH --partition=a10,a40
#SBATCH --account=kias
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --chdir=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
#SBATCH --time=48:00:00
#SBATCH --output=runs/merge_test/slurm-%x-%j.out
#SBATCH --error=runs/merge_test/slurm-%x-%j.err
# LagForce FixedVariational: Re 20 cylinder with generator merging (GFS_VAR_MERGE, user 2026-12-07). TAG VER EXTRA IC PARAMS TLIST. DO_NOT_CANCEL
set -uo pipefail
module purge
module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
export PATH=/home/kjhan/miniconda3/bin:$PATH
CORES=$(awk '/Cpus_allowed_list/{print $2}' /proc/self/status)
R=runs/merge_test/$TAG; mkdir -p $R; ic=$IC
for T in $TLIST; do o=$R/to_t$T
 if ! grep -q '"rc": 0' $R/local_t$T.out 2>/dev/null; then
  [ -d $o ] && mv $o $o.aborted_$(date +%s)
  python3 src2d/run2d.py --env runs/subcyl_env_re20c.json --ic $ic --params $PARAMS --tstop $T --exe build2d/$VER/native.exe --lib build2d/$VER/libpressure_variational.so --out $o --cores $CORES --dump-dt ${DUMPDT:-0.25} --set OMP_NUM_THREADS=16 $EXTRA > $R/local_t$T.out 2>&1
  echo "[$(date '+%Y-%m-%d %H:%M')] merge_test $TAG ($VER $EXTRA) to t=$T (Slurm $SLURM_JOB_ID): $(tail -c 160 $R/local_t$T.out | tr '\n' ' ')" >> runs/JOBS.txt
  grep -q '"rc": 0' $R/local_t$T.out || exit 1
 fi
 ic=$(python3 -c "import json;print(json.loads(open('$R/local_t$T.out').read().strip().splitlines()[-1])['output'])")
done
