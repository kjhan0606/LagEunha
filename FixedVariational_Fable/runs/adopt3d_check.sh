#!/bin/bash
# 3D Sedov: solver_cd73a without switches against solver_cd72j with the three switches set (must be the same run)
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
export OMP_NUM_THREADS=16 MKL_NUM_THREADS=16 MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close LAG3D_DYNAMIC_VARIATIONAL=1
for v in "cd73a" "cd72j"; do
  d=$R/adopt_sedov3d_$v; mkdir -p $d && cd $d || exit 1
  cp -p $R/kg_sedov3d/params.dat $R/kg_sedov3d/ic.l3d . ; cp -p $R/../build/solver_$v solver
  printf 'project: LagForce FixedVariational_Fable_20261125_v1\npurpose: adopted-default check\nDO_NOT_CANCEL\n' > OWNER.txt
  s=$(date +%s)
  if [ $v = cd72j ]; then LAG3D_TESS_BALL=1 LAG3D_TESS_LOCALW=1 GFS_VAR_AV_SQUEEZE=2 taskset -c 104-119 ./solver params.dat > log-local 2> log-err
  else taskset -c 104-119 ./solver params.dat > log-local 2> log-err; fi
  echo "[$(date '+%Y-%m-%d %H:%M')] adopt3d_check sedov3d $v: rc=$? wall=$(( $(date +%s)-s )) s" >> $R/JOBS.txt
done
echo "[$(date '+%Y-%m-%d %H:%M')] adopt3d_check: cd73a default vs cd72j+switches last snapshot $(cmp -s $R/adopt_sedov3d_cd73a/snap_000004.l3d $R/adopt_sedov3d_cd72j/snap_000004.l3d && echo bit-identical || echo DIFFERENT)" >> $R/JOBS.txt
