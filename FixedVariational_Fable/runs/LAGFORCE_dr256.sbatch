#!/bin/bash -l
#SBATCH --job-name=LAGFORCE_dr256
#SBATCH --partition=a40
#SBATCH --account=kias
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:A40:1
#SBATCH --mem=64G
#SBATCH --time=1-23:00:00
#SBATCH --chdir=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/dr256
#SBATCH --output=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/dr256/slurm-%j.out
#SBATCH --error=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/dr256/slurm-%j.err
# LagForce FixedVariational (Claude session 2026-12-03): DR KH 256x512 Re=1e5 from t=4 (main-tree checkpoint) in my tree. DO_NOT_CANCEL
# same modules and settings as the main-tree run_a40.sbatch of KhReproducibleInverse_20261116_v1
set -uo pipefail
module purge
module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
nvidia-smi --query-gpu=index,name,memory.total,memory.used --format=csv,noheader
exec /home/kjhan/miniconda3/bin/python /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/dr256_chain.py
