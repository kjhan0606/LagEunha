#!/bin/bash
# 3D timing breakdown with the built-in LAG3D_PATCH_TIMING lines (adopted default solver_cd71a, no squeeze): $1 = test (noh3d|sedov3d), cores 104-119
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
d=$R/time_$1; mkdir -p $d && cd $d || exit 1
cp -p $R/kg_$1/params.dat $R/kg_$1/ic.l3d . ; cp -p $R/sq_$1/solver .
printf 'project: LagForce FixedVariational_Fable_20261125_v1\npurpose: 3D timing breakdown\nDO_NOT_CANCEL\n' > OWNER.txt
export OMP_NUM_THREADS=16 MKL_NUM_THREADS=16 MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close
export LAG3D_DYNAMIC_VARIATIONAL=1 LAG3D_PATCH_TIMING=1 LAG3D_CONTACT_TIMING=1
s=$(date +%s); taskset -c 104-119 ./solver params.dat > log-local 2> log-err; rc=$?
echo "[$(date '+%Y-%m-%d %H:%M')] time3d $1: rc=$rc wall=$(( $(date +%s)-s )) s, 16 threads" >> $R/JOBS.txt
