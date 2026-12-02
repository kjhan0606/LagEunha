#!/bin/bash
# 3D with the compiled default solver in the run directory (no switches): $1 = run directory; $CORES from the sbatch wrapper
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/$1
n=$(python3 -c "
c=0
for p in '$CORES'.split(','):
    a,_,b=p.partition('-');c+=int(b or a)-int(a)+1
print(c)")
export OMP_NUM_THREADS=$n MKL_NUM_THREADS=$n MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close
export LAG3D_DYNAMIC_VARIATIONAL=1 LAG3D_CHECKPOINT=1 LAG3D_WRITE_WEIGHTS=1
k=0; while [ -f log-local$( [ $k -gt 0 ] && echo .$k) ]; do k=$((k+1)); done; L=log-local$( [ $k -gt 0 ] && echo .$k); [ -f variational.chk ] && echo "restart from variational.chk" > $L; taskset -c $CORES ./solver params.dat >> $L 2>&1; echo "$1 rc=$?"
