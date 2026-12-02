#!/bin/bash
#SBATCH -p a10,a40
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 12
#SBATCH -t 2-00:00:00
#SBATCH -o /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/slurm-%x-%j.out
# LagForce FixedVariational (Claude session 2026-11-30): run one shell command line of this tree on the allocated cores.
#   sbatch -c N -J LAGFORCE_<name> LAGFORCE_cmd.sbatch '<command line; $CORES = list of the allocated cores>'      DO_NOT_CANCEL
set -uo pipefail
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
export PATH=/home/kjhan/miniconda3/bin:$PATH
export CORES=$(taskset -cp $$ | sed 's/.*: //')
hostname; date; echo "cores $CORES"; echo "$1"
eval "$1"
echo "exit=$?"; date
