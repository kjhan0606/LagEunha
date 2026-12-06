#!/bin/bash -l
#SBATCH --partition=a10,a40
#SBATCH --account=kias
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --chdir=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
#SBATCH --time=36:00:00
#SBATCH --output=runs/own_test/slurm-%x-%j.out
#SBATCH --error=runs/own_test/slurm-%x-%j.err
# LagForce FixedVariational: Re 20 cylinder from t=10.5 (runs/cyl2x2/C_nocap) to t=11 with build v232 and the switches of $EXTRA
# (test of the ownership constraint / wall contact, user 2026-12-06 night). TAG names the run. DO_NOT_CANCEL
set -uo pipefail
module purge
module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
export PATH=/home/kjhan/miniconda3/bin:$PATH
CORES=$(awk '/Cpus_allowed_list/{print $2}' /proc/self/status)
R=runs/own_test; o=$R/${TAG}_t11
python3 src2d/run2d.py --env runs/subcyl_env_re20c.json --ic runs/cyl2x2/C_nocap/cylmat.027455.dat --params runs/subcyl800_m03_re20_v197/ic/params.dat --tstop 11 --exe build2d/${VER:-v232}/native.exe --lib build2d/${VER:-v232}/libpressure_variational.so --out $o --cores $CORES --dump-dt 0.05 --set OMP_NUM_THREADS=16 $EXTRA > $R/local_${TAG}_t11.out 2>&1
echo "[$(date '+%Y-%m-%d %H:%M')] own_test $TAG ($EXTRA) to t=11 (Slurm $SLURM_JOB_ID): $(tail -c 160 $R/local_${TAG}_t11.out | tr '\n' ' ')" >> runs/JOBS.txt
