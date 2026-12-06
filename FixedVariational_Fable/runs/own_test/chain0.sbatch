#!/bin/bash -l
#SBATCH --partition=a10,a40
#SBATCH --account=kias
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --chdir=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
#SBATCH --time=48:00:00
#SBATCH --output=runs/own_test/slurm-%x-%j.out
#SBATCH --error=runs/own_test/slurm-%x-%j.err
# LagForce FixedVariational: Re 20 cylinder from its initial condition (t=0) in segments of 2, build $VER, switches $EXTRA.
# Restartable: a finished segment is skipped. TAG names the run (runs/own_test/${TAG}/to_t*). DO_NOT_CANCEL
set -uo pipefail
module purge
module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
export PATH=/home/kjhan/miniconda3/bin:$PATH
CORES=$(awk '/Cpus_allowed_list/{print $2}' /proc/self/status)
R=runs/own_test/$TAG; mkdir -p $R; ic=runs/subcyl800_m03_re20/ic/cylmat.000002.dat
for T in 2 4 6 8 10 12; do o=$R/to_t$T
 if ! grep -q '"rc": 0' $R/local_t$T.out 2>/dev/null; then
  [ -d $o ] && mv $o $o.aborted_$(date +%s)
  python3 src2d/run2d.py --env runs/subcyl_env_re20c.json --ic $ic --params runs/subcyl800_m03_re20/ic/params.dat --tstop $T --exe build2d/$VER/native.exe --lib build2d/$VER/libpressure_variational.so --out $o --cores $CORES --dump-dt 0.5 --set OMP_NUM_THREADS=16 $EXTRA > $R/local_t$T.out 2>&1
  echo "[$(date '+%Y-%m-%d %H:%M')] own_test $TAG ($VER $EXTRA) to t=$T (Slurm $SLURM_JOB_ID): $(tail -c 160 $R/local_t$T.out | tr '\n' ' ')" >> runs/JOBS.txt
  grep -q '"rc": 0' $R/local_t$T.out || exit 1
 fi
 ic=$(python3 -c "import json;print(json.loads(open('$R/local_t$T.out').read().strip().splitlines()[-1])['output'])")
done
