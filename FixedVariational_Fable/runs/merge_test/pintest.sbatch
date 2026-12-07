#!/bin/bash -l
#SBATCH --partition=a10,a40
#SBATCH --account=kias
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --chdir=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
#SBATCH --time=02:00:00
#SBATCH --output=runs/merge_test/slurm-%x-%j.out
#SBATCH --error=runs/merge_test/slurm-%x-%j.err
# LagForce FixedVariational: threads pinned one per core by run2d.py (--pin 1) against floating threads (--pin 0),
# same run twice each (Re 20 cylinder with merging, t=10.5 -> 10.52): wall time, occupancy, identity. DO_NOT_CANCEL
set -uo pipefail
module purge
module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
export PATH=/home/kjhan/miniconda3/bin:$PATH
CORES=$(awk '/Cpus_allowed_list/{print $2}' /proc/self/status); R=runs/merge_test/pintest_$SLURM_JOB_ID; mkdir -p $R
echo "node $(hostname) cores $CORES"
for tag in pin1_a pin0_a pin1_b pin0_b; do pin=${tag:3:1}; s=$(date +%s)
 python3 src2d/run2d.py --env runs/subcyl_env_re20c.json --ic runs/cyl2x2/C_nocap/cylmat.027455.dat --params runs/subcyl800_m03_re20_v197/ic/params.dat --tstop 10.52 --exe build2d/v240/native.exe --lib build2d/v240/libpressure_variational.so --out $R/$tag --cores $CORES --dump-dt 1000 --pin $pin --set OMP_NUM_THREADS=16 --set GFS_VAR_MERGE=0.05 > $R/local_$tag.out 2>&1 &
 w=$!
 sleep 60; echo "== $tag"; bash analysis/thread_occupancy.sh 30 pintest_$SLURM_JOB_ID/$tag; wait $w
 echo "$tag wall $(( $(date +%s)-s )) s steps $(grep -a -c VAR_PRESSURE_ACCEPT $R/$tag/log) $(cut -c1-40 $R/local_$tag.out)"
done
