#!/bin/bash
# usage: local3d_run.sh <dir> <cores> <nthreads> ENV=VAL ...   (login-node run of the 3D solver)
d=$1; cores=$2; export NT=$3; shift 3
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/$d || exit 1
sha256sum -c input.sha256 > /dev/null || exit 2
source ../local3d_env.sh
for kv in "$@"; do export "$kv"; done
env | grep -E "^(GFS_VAR|LAG3D_SUPPORT)" | sort > env-local.txt
exec taskset -c $cores nice -n 10 ./solver params.dat > log-local 2>&1
