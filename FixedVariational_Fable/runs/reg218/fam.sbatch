#!/bin/bash -l
#SBATCH --partition=a10,a40
#SBATCH --account=kias
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --chdir=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
# LagForce FixedVariational: nine 2D families with build v218; TAG=$TAG EXTRA=$EXTRA. DO_NOT_CANCEL
set -uo pipefail
module purge
module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
export PATH=/home/kjhan/miniconda3/bin:$PATH
mapfile -t LANE < <(python3 -c "
import os
c=sorted(os.sched_getaffinity(0)); k=len(c)//4
for i in range(4): print(','.join(map(str,c[i*k:(i+1)*k])))")
echo "node $(hostname) lanes ${LANE[*]} TAG=$TAG EXTRA=$EXTRA start $(date '+%F %T')"
fam(){ local s=$(date +%s); FAM=al_$1 NEW=${TAG}_$1 VER=v218 EXTRA="$EXTRA" CORES=$2 bash runs/rerun_family.sh; echo "[$(date '+%Y-%m-%d %H:%M')] reg218 $TAG $1: rc=$? wall=$(( $(date +%s)-s )) s (Slurm $SLURM_JOB_ID)" >> runs/JOBS.txt; }
( fam cyl ${LANE[0]} ) &
( fam rt ${LANE[1]}; fam noh ${LANE[1]}; fam sedov2d ${LANE[1]} ) &
( fam khi ${LANE[2]}; fam rp12 ${LANE[2]}; fam rp3 ${LANE[2]} ) &
( fam kepler ${LANE[3]}; fam gresho ${LANE[3]} ) &
wait; echo "end $(date '+%F %T')"
