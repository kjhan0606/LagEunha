#!/bin/bash
# 3D with the head-on repulsion GFS_VAR_AV_SQUEEZE=2 on top of the adopted default (solver_cd71a): $1 = run directory; $CORES from the sbatch wrapper
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/$1
n=$(python3 -c "
s='$CORES';c=0
for p in s.split(','):
    a,_,b=p.partition('-');c+=int(b or a)-int(a)+1
print(c)")
export OMP_NUM_THREADS=$n MKL_NUM_THREADS=$n MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close
export LAG3D_DYNAMIC_VARIATIONAL=1 LAG3D_CHECKPOINT=1 LAG3D_WRITE_WEIGHTS=1 GFS_VAR_AV_SQUEEZE=2
s=$(date +%s); taskset -c $CORES ./solver params.dat > log-local 2>&1; rc=$?
echo "[$(date '+%Y-%m-%d %H:%M')] run3d_sq $1: rc=$rc wall=$(( $(date +%s)-s )) s, $n threads" >> ../JOBS.txt
