#!/bin/bash
# 3D with the geometric kinematic metric (solver_cd65a, GFS_VAR_KIN_GEOM=1): $1 = run directory; $CORES from the sbatch wrapper
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/$1
n=$(echo $CORES | awk -F'[,-]' '{c=0;for(i=1;i<=NF;i++)c++;print c}')
n=$(python3 -c "
s='$CORES';c=0
for p in s.split(','):
    a,_,b=p.partition('-');c+=int(b or a)-int(a)+1
print(c)")
export OMP_NUM_THREADS=$n MKL_NUM_THREADS=$n MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close
export LAG3D_DYNAMIC_VARIATIONAL=1 LAG3D_CHECKPOINT=1 LAG3D_WRITE_WEIGHTS=1 GFS_VAR_KIN_GEOM=1
taskset -c $CORES ./solver params.dat > log-local 2>&1; echo "$1 rc=$?"
