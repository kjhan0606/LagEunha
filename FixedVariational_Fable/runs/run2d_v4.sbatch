#!/bin/bash
#SBATCH -p a10,a40,a100,a100_pcie
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 12
#SBATCH --mem=32G
#SBATCH -t 10:00:00
#SBATCH -o slurm-%x-%j.out
# LagForce 2D variational comparison (Claude session 2026-11-25). See OWNER.txt. Args: env ic out tstop [--set ...]
set -euo pipefail
W=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
cpus=$(awk '/Cpus_allowed_list/{print $2}' /proc/self/status)
envf=$1; ic=$2; out=$3; tstop=$4; shift 4
python3 $W/src2d/run2d.py --env $W/src2d/env/$envf --ic $ic --out $out --tstop $tstop --exe $W/build2d/v4/native.exe --lib $W/build2d/v4/libpressure_variational.so --cores "$cpus" --nice 0 "$@"
echo "run2d exit=$?"
