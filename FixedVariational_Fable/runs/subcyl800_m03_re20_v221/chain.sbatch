#!/bin/bash -l
#SBATCH --job-name=LAGFORCE_subcyl_re20_v221
#SBATCH --partition=a10,a40
#SBATCH --account=kias
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --chdir=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
#SBATCH --time=48:00:00
#SBATCH --output=runs/subcyl800_m03_re20_v221/slurm-%j.out
#SBATCH --error=runs/subcyl800_m03_re20_v221/slurm-%j.err
# LagForce FixedVariational: Re 20 cylinder production, build v221 (no diffusion limits, default patches and ticks), from
# runs/cyl2x2/C_nocap t=10.5 in segments of 0.5 to t=12. Restartable: a finished segment is skipped. DO_NOT_CANCEL
set -uo pipefail
module purge
module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
export PATH=/home/kjhan/miniconda3/bin:$PATH
CORES=$(awk '/Cpus_allowed_list/{print $2}' /proc/self/status)
R=runs/subcyl800_m03_re20_v221; ic=runs/cyl2x2/C_nocap/cylmat.027455.dat
for T in 11 11.5 12; do o=$R/to_t$T
 if ! grep -q '"rc": 0' $R/local_t$T.out 2>/dev/null; then
  python3 src2d/run2d.py --env runs/subcyl_env_re20c.json --ic $ic --params runs/subcyl800_m03_re20_v197/ic/params.dat --tstop $T --exe build2d/v221/native.exe --lib build2d/v221/libpressure_variational.so --out $o --cores $CORES --dump-dt 0.1 --set OMP_NUM_THREADS=16 > $R/local_t$T.out 2>&1
  echo "[$(date '+%Y-%m-%d %H:%M')] subcyl re20 v221 to t=$T (Slurm $SLURM_JOB_ID): $(tail -c 160 $R/local_t$T.out | tr '\n' ' ')" >> runs/JOBS.txt
  grep -q '"rc": 0' $R/local_t$T.out || exit 1
 fi
 ic=$(python3 -c "import json;print(json.loads(open('$R/local_t$T.out').read().strip().splitlines()[-1])['output'])")
done
