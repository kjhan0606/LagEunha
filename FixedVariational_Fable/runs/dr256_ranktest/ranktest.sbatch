#!/bin/bash -l
#SBATCH --job-name=LAGFORCE_dr256_ranktest
#SBATCH --partition=a40
#SBATCH --account=kias
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:A40:1
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --chdir=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/dr256_ranktest
#SBATCH --output=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/dr256_ranktest/slurm-%j.out
#SBATCH --error=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/dr256_ranktest/slurm-%j.err
# LagForce FixedVariational: rank-count test of the DR KH 256 run (4x8, 8x4, 16x2, 32x1 on 32 cores). DO_NOT_CANCEL
set -uo pipefail
module purge
module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
for c in "4 8" "8 4" "16 2" "32 1"; do /home/kjhan/miniconda3/bin/python ranktest.py $c; done
