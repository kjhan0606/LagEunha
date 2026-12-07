#!/bin/bash
# toy collision runs on the login node LagEunha, cores 41-56 (free at 20:35), 16 threads pinned; sequential
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1; R=runs/toy_collide
module purge; module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
export PATH=/home/kjhan/miniconda3/bin:$PATH
for z in "lat_m2 0.15" "jit_m2 0.15" "lat_m03 0.4" "jit_m03 0.4" "mir_lat_m2 0.15" "mir_jit_m2 0.15" "mir_lat_m03 0.4" "mir_jit_m03 0.4"; do set -- $z
 for w in dyn fix; do o=$R/${1}_$w; [ -d $o ] && continue; ex=""; [ $w = fix ] && ex="--set GFS_VAR_FIXED_WEIGHT=1"
  python3 src2d/run2d.py --env runs/id235/khi_v235/environment.json --ic $R/ic_$1/khout.000001.dat --params $R/ic_$1/params.dat --tstop $2 --exe build2d/v247/native.exe --lib build2d/v247/libpressure_variational.so --out $o --cores 41-56 --dump-dt $(python3 -c "print($2/5)") --set OMP_NUM_THREADS=16 --set GFS_VAR_FACE_RESID_DIAG=10 $ex > $R/local_${1}_$w.out 2>&1
  echo "$(date +%T) $1 $w: $(tail -c 110 $R/local_${1}_$w.out | tr '\n' ' ')"
 done
done
