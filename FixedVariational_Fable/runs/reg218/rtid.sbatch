#!/bin/bash -l
#SBATCH --job-name=LAGFORCE_rtid_v197_v218
#SBATCH --partition=a10,a40
#SBATCH --account=kias
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --chdir=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
# LagForce FixedVariational: RT t=1.5 -> 1.78 (patch steps with gravity in the drift) with v197 and v218. DO_NOT_CANCEL
set -uo pipefail
module purge
module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
export PATH=/home/kjhan/miniconda3/bin:$PATH
C=$(python3 -c "import os;c=sorted(os.sched_getaffinity(0));print(','.join(map(str,c[:8]))+' '+','.join(map(str,c[8:])))")
one(){ python3 src2d/run2d.py --env runs/al_rt_t1.75/environment.json --ic runs/al_rt_t1.5/rtout.001002.dat --params runs/al_rt_t1.75/params.dat --tstop 1.78 \
  --exe build2d/$1/native.exe --lib build2d/$1/libpressure_variational.so --out runs/reg218/rtid_$1 --cores $2 --dump-dt 1000 --set OMP_NUM_THREADS=8 > runs/reg218/local_rtid_$1.out 2>&1; }
one v197 ${C% *} & one v218 ${C#* } & wait
echo "[$(date '+%Y-%m-%d %H:%M')] rtid v197/v218 done (Slurm $SLURM_JOB_ID): $(tail -c 90 runs/reg218/local_rtid_v197.out | tr '\n' ' ') | $(tail -c 90 runs/reg218/local_rtid_v218.out | tr '\n' ' ')" >> runs/JOBS.txt
