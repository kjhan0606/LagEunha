#!/bin/bash
#SBATCH -J LAGFORCE_rp3r256_riemann
#SBATCH -p h100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --gres=gpu:1
#SBATCH -t 2-00:00:00
#SBATCH -o /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/slurm-%x-%j.out
# LagForce FixedVariational (Claude session 2026-11-30): dynamic Riemann operator, 2D Riemann problem (Lax-Liu 3) at 256 per unit
# (768^2 = 589,824 cells), archived binary and environment of the manuscript's Gresho run via runs/riemann_run2d.py. DO_NOT_CANCEL
set -uo pipefail
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
hostname; date; nvidia-smi --query-gpu=index,name,memory.used,memory.total --format=csv 2>&1 | head -n 12
CORES=$(taskset -cp $$ | sed 's/.*: //'); echo "cores $CORES gpu ${CUDA_VISIBLE_DEVICES:-unset}"
/home/kjhan/miniconda3/bin/python3 runs/riemann_run2d.py --ic runs/ic_new/rp3r_n256_unit/khout.000001.dat --params runs/ic_new/rp3r_n256_unit/params.dat \
  --name rp3r_n256_riemann_dt1 --cores "$CORES" --dt .00001 --dump-dt .0333333333333 --set CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-0} 0.1
echo "exit=$?"; date
