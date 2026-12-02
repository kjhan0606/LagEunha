#!/bin/bash
#SBATCH -p a10,a40
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH -t 2-00:00:00
#SBATCH -o /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/slurm-%x-%j.out
# LagForce FixedVariational (Claude session 2026-11-30): 3D dynamic variational run in runs/<dir> with extra environment.
#   sbatch -J LAGFORCE_<name> LAGFORCE_run3d.sbatch <dir> KEY=VAL ...      DO_NOT_CANCEL (see OWNER.txt in the run directory)
set -uo pipefail
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/$1 || exit 1
sha256sum -c input.sha256 > /dev/null || exit 2
export NT=$SLURM_CPUS_PER_TASK; source ../local3d_env.sh
for kv in "${@:2}"; do export "$kv"; done
env | grep -E "^(GFS_VAR|LAG3D_SUPPORT|LAG3D_VAR_VISC)" | sort > env-slurm.txt
hostname; date
srun --cpu-bind=cores ./solver params.dat > log-local 2>&1
echo "exit=$? (75 = stopped at the time chunk with a checkpoint)"; date
