#!/bin/bash
#SBATCH -p a10,a40,a100,a100_pcie,h100,h200
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 12
#SBATCH -t 6:00:00
#SBATCH -o slurm-%x-%j.out
# LagForce 2D variational test through src2d/run2d.py on a compute node (Claude session 2026-11-26).
# usage: sbatch -J LAGFORCE_2D_<name> run2d_slurm.sbatch <run2d.py arguments without --cores>
set -euo pipefail
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
CORES=$(python3 -c "import os;print(','.join(map(str,sorted(os.sched_getaffinity(0)))))")
echo "host $(hostname) cores $CORES"
unset SLURM_JOBID SLURM_JOB_ID PMI_FD PMI_RANK PMI_SIZE I_MPI_PMI_LIBRARY 2>/dev/null || true
python3 src2d/run2d.py "$@" --cores "$CORES" --nice 0
