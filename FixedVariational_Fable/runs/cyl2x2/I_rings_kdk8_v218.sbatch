#!/bin/bash -l
#SBATCH --job-name=LAGFORCE_cylI_rings_kdk8
#SBATCH --partition=a10,a40
#SBATCH --account=kias
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=16:00:00
#SBATCH --chdir=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
#SBATCH --output=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/cyl2x2/I_rings_kdk8_v218_slurm/slurm-%j.out
#SBATCH --error=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/cyl2x2/I_rings_kdk8_v218_slurm/slurm-%j.err
# LagForce FixedVariational: Re 20 cylinder restart t=10 -> 10.5, arm I = arm C (no diffusion limits) with the DEFAULT patches
# (3 rings, guard 2) and 256 ticks (GFS_VAR_BLOCK_KDK=8) on the adopted build v218. DO_NOT_CANCEL
set -uo pipefail
module purge
module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
CORES=$(awk '/Cpus_allowed_list/{print $2}' /proc/self/status)
echo "node $(hostname) cores $CORES start $(date '+%F %T')"
/home/kjhan/miniconda3/bin/python3 src2d/run2d.py --env runs/subcyl_env_re20c.json --ic runs/subcyl800_m03_re20_v197/to_t10/cylmat.006911.dat \
  --params runs/subcyl800_m03_re20_v197/ic/params.dat --tstop 10.5 --exe build2d/v218/native.exe --lib build2d/v218/libpressure_variational.so \
  --out runs/cyl2x2/I_rings_kdk8_v218_slurm/run --cores $CORES --dump-dt 0.1 --set OMP_NUM_THREADS=16 \
  --set GFS_VAR_TRACK_IDS=64074,64075 --set GFS_VAR_CONDUCTION_IMPLICIT=0 --set GFS_VAR_STRESS_LIMIT_X=1e300 --set GFS_VAR_BLOCK_KDK=8 \
  > runs/cyl2x2/I_rings_kdk8_v218_slurm/local.out 2>&1
echo "end $(date '+%F %T') rc $?"
echo "[$(date '+%Y-%m-%d %H:%M')] cyl2x2 arm I (Slurm $SLURM_JOB_ID) finished: $(tail -c 160 runs/cyl2x2/I_rings_kdk8_v218_slurm/local.out | tr '\n' ' ')" >> runs/JOBS.txt
