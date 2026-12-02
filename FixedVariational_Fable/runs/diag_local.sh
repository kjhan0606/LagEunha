#!/bin/bash
# One evaluation of the local-tick diagnostic (LAG3D_VAR_LOCAL_DIAG=K, solver_cd54a) from the restart file of an existing 3D run.
#   diag_local.sh <source run dir name> <K> [core]
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs || exit 1
src=$1; K=${2:-8}; core=${3:-29}; d=diag_local_${src}_K$K
rm -rf $d; mkdir $d || exit 1
cp $src/ic.l3d $src/params.dat $src/variational.chk $d/ || exit 1
cp ../build/solver_cd54a $d/solver; [ -n "$4" ] && sed -i "s/^define Hydro3D t_end .*/define Hydro3D t_end       = $4/" $d/params.dat
printf 'project: LagForce FixedVariational (Claude session 2026-11-30)\nrepo: /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1\npurpose: local-tick diagnostic, one evaluation from the restart file of %s\nDO_NOT_CANCEL\n' $src > $d/OWNER.txt
cd $d; export NT=1; source ../local3d_env.sh
while read kv; do export "$kv"; done < ../$src/env-local.txt
export LAG3D_VAR_LOCAL_DIAG=$K LAG3D_CHUNK_SECONDS=100000
taskset -c $core nice -n 10 ./solver params.dat > log-local 2>&1 &
pid=$!
for q in $(seq 1 240); do sleep 5; grep -q "LOCAL_DIAG\]  l=[3-6]" log-local && { sleep 3; break; }; kill -0 $pid 2>/dev/null || break; done
kill $pid 2>/dev/null; wait $pid 2>/dev/null
grep 'restored\|LOCAL_DIAG' log-local | cut -c1-200
rm -f variational.chk
