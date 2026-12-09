#!/bin/bash
# Rebuild the 2D dynamic-variational pair from src2d/:
#   $OUT/libpressure_variational.so   (operator, == sha 18ff1563... when unmodified)
#   $OUT/native.exe                   (host,     == sha 5615dc83... when IDENTICAL=1)
#
#   ./build2d.sh                 -> OUT=<root>/build2d, honest paths, RUNPATH=$OUT
#   IDENTICAL=1 ./build2d.sh     -> OUT=<root>/build2d/identical; maps every source
#                                   path and the RUNPATH onto the original build
#                                   locations so the outputs can be compared by sha256.
#                                   Do NOT run the IDENTICAL native.exe: its RUNPATH
#                                   points to the original gresho/build directory.
#   EXTRA_LIB_CFLAGS / EXTRA_HOST_CFLAGS are appended after the original flags.
set -euo pipefail

S=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(dirname "$S")
IDENTICAL=${IDENTICAL:-0}
if [ "$IDENTICAL" = 1 ]; then OUT=${OUT:-$ROOT/build2d/identical}; else OUT=${OUT:-$ROOT/build2d}; fi
mkdir -p "$OUT"
L=$S/lib2d
H=$S/host/Exam

C=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1
R=$C/Research
CN=$R/VariationalGeometricSupport_20261122_v1/orbit/forest_kinetic_bins/certified_native
BOUNDED=$R/VariationalGeometricSupport_20261122_v1/orbit/bounded/build
NFS=$R/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/native_full_source_v3/source

# Original locations (only used for IDENTICAL=1 path mapping).
ORIG_LIB=$CN/pressure_work_3d/rt2d-contact-cost/runs/sedov_full_heldout_viscosity_outer_evolve/instrumented
ORIG_FD=$R/VariationalSharedFaceEvolution_20261120_v1/conservative_surface/standard_pairs/impedance_trace/local_fraction/common_rate/integrated_fluid_work/shock_weight_impedance/face_motion/pressure_history/planar/face_difference
ORIG_VCFR=$R/VariationalCylinderFaceResponse_20261120_v1/source
ORIG_HOST=$CN/gresho/host/Exam
ORIG_OUT=$CN/gresho/build

# Toolchain environment = Research/MaterialVolume_20261105/material_finite_slack_20261107_v1/native_runtime_paths.json
export I_MPI_FABRICS=shm:ofi
export I_MPI_ROOT=/opt/ohpc/pub/intel/oneapi/mpi/2021.17
export FI_PROVIDER_PATH=/opt/ohpc/pub/intel/oneapi/mpi/2021.17/opt/mpi/libfabric/lib/prov:/usr/lib64/libfabric
export LD_LIBRARY_PATH=/home/kjhan/local/lib:/opt/ohpc/pub/intel/oneapi/mkl/latest/lib:/opt/ohpc/pub/cuda/13.0.2/lib64:/opt/ohpc/pub/intel/oneapi/debugger/2025.3/opt/debugger/lib:/opt/ohpc/pub/cuda/13.0.2/lib64:/opt/ohpc/pub/apps/nodejs/lib:/opt/ohpc/pub/utils/valgrind/3.24.0/lib:/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/intel/oneapi/mpi/2021.17/opt/mpi/libfabric/lib:/opt/ohpc/pub/intel/oneapi/mpi/2021.17/lib:/opt/ohpc/pub/intel/oneapi/compiler/2025.3/opt/compiler/lib:/opt/ohpc/pub/intel/oneapi/compiler/2025.3/lib:/opt/ohpc/pub/intel/oneapi/umf/1.0/lib:/opt/ohpc/pub/intel/oneapi/tbb/2022.3/lib:./:/home/kjhan/local/lib:/home/kjhan/local/lib64
export PATH=/opt/ohpc/pub/cuda/13.0.2/bin:/opt/ohpc/pub/compiler/gcc/13.2.0/bin:/opt/ohpc/pub/intel/oneapi/mpi/2021.17/opt/mpi/libfabric/bin:/opt/ohpc/pub/intel/oneapi/mpi/2021.17/bin:/opt/ohpc/pub/intel/oneapi/dev-utilities/2025.3/bin:/opt/ohpc/pub/intel/oneapi/compiler/2025.3/bin:/usr/local/bin:/usr/bin
unset I_MPI_PMI_LIBRARY

LIBMAP=()
HOSTMAP=()
RPATH=$OUT
if [ "$IDENTICAL" = 1 ]; then
  # gcc checks the most recently given map first, so the generic map comes first.
  LIBMAP=(-ffile-prefix-map=$L=$ORIG_LIB
          -ffile-prefix-map=$L/src/../ext/certified_native=$CN
          -ffile-prefix-map=$L/src/../ext/face_difference=$ORIG_FD
          -ffile-prefix-map=$L/ext/vcfr_source=$ORIG_VCFR)
  HOSTMAP=(-ffile-prefix-map=$H=$ORIG_HOST
           -ffile-prefix-map=$H/NativeU64/../../ext/material_work=$ORIG_FD/material_work)
  RPATH=$ORIG_OUT
fi

# ---------------------------------------------------------------- operator .so
# Recipe: pressure_work_3d/rt2d-contact-cost/run_sedov_heldout_viscosity.py --evolve --from-ic
#   = checked_tree_late_rt_solve_variants/build/command.json
#     + -DGFS_HELDOUT_FAST_TEST -DGFS_HELDOUT_EVOLVE -DGFS_HELDOUT_OUTER_TEST, cwd = tree.
echo "[build2d] operator -> $OUT/libpressure_variational.so"
( cd "$L" && gcc -DGFS_HELDOUT_FAST_TEST -DGFS_HELDOUT_EVOLVE -DGFS_HELDOUT_OUTER_TEST "${LIBMAP[@]}" \
    -I/opt/ohpc/pub/intel/oneapi/mkl/latest/include -I$L/ext/vcfr_source \
    -g -O2 -fPIC -shared -fopenmp -DGFS_VAR_PRESSURE_CUDA ${EXTRA_LIB_CFLAGS:-} -I$C/Exam \
    $L/workspace.c \
    $R/PressureWeightEvolution_20261115_v1/cylinder_box20_accel_20261116_v1/build/box_cuda.o \
    $R/PressureWeightEvolution_20261115_v1/cylinder_standard_v1/native_build/pressure_cuda.o \
    $R/BaselineEnergyDynamicWeight2D_20261113_v1/periodic_power_polygons_ragged_export.so \
    -L/opt/ohpc/pub/cuda/13.0.2/lib64 -Wl,-rpath,/opt/ohpc/pub/cuda/13.0.2/lib64 -lcudart -lstdc++ \
    $R/VariationalBlockSteps_20261116_v1/re/build_gpu80/gfs_material_diffusion.o \
    -L/opt/ohpc/pub/intel/oneapi/mkl/latest/lib -Wl,-rpath,/opt/ohpc/pub/intel/oneapi/mkl/latest/lib \
    -Wl,--no-as-needed -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -Wl,--as-needed -lm \
    -Wl,-soname,libpressure_variational.so -o $OUT/libpressure_variational.so ) > $OUT/compile_lib.log 2>&1

# ---------------------------------------------------------------- host native.exe
# Recipe: certified_native/gresho/build.py
#   = orbit/build_boundary.py host recipe (VariationalCylinderFaceResponse_20261120_v1/build/commands.json[3:])
#     + gresho admitted to the variational IC gate (already applied in host/Exam).
for f in libexam.a libcyl.a libkh.a diffusion_runtime.o; do cp -f $BOUNDED/$f $OUT/$f; done
# 2026-12-09 (v268): the dye runtime of this tree (same functions + rank-local mode for the distributed runner)
# replaces the prebuilt diffusion_runtime.o
( cd "$C" && mpiicx -g -O2 -fno-strict-aliasing -qopenmp -I$C/Exam -c $H/NativeU64/gfs_material_dye_runtime_local.c -o $OUT/diffusion_runtime.o ) > $OUT/compile_dye.log 2>&1 || { echo "[build2d] dye runtime FAILED"; cat $OUT/compile_dye.log; exit 1; }
INC=(-I$C/Exam/NativeU64 -I$C/Exam -I$C -I$C/Voro -I$C/RkS -I$C/Cosmos -I$C/Timer -I$C/MpiAux
     -I$C/Colorize -I$C/OST -I$C/Exam/KH -I/home/kjhan/local/include)
if [ "${BUILD_CYL:-0}" = 1 ]; then   # cylinder driver from this tree (default: the prebuilt libcyl.a, same source without GFS_VAR_MERGE)
  echo "[build2d] host cylinder.o"
  ( cd "$C" && mpiicx "${HOSTMAP[@]}" -g -O2 -fno-strict-aliasing -qopenmp -DINTEL -DXYZDBL -DGOTPM -DUSE_CUDA -DGFS_WEIGHT_DYNAMICS \
      -DGFS_FIXEDPOLY_SIDES=1024 -DGFS_MATERIAL_FIXED_SOLID -DGFS_VARIATIONAL_PRESSURE -DGFS_MATERIAL_SEARCH_EXTENT "${INC[@]}" \
      -I$C/Exam/Cylinder -c $H/Cylinder/cylinder.c -o $OUT/cylinder.o && ar r $OUT/libcyl.a $OUT/cylinder.o ) > $OUT/compile_cyl.log 2>&1
fi
echo "[build2d] host exam.o"
( cd "$C" && mpiicx -DGFS_MATERIAL_PHYSICAL_DIFFUSION "${HOSTMAP[@]}" -g -O2 -fno-strict-aliasing -qopenmp \
    -DINTEL -DXYZDBL -DGOTPM -DUSE_CUDA -DGFS_WEIGHT_DYNAMICS -DGFS_FIXEDPOLY_SIDES=1024 \
    -DGFS_MATERIAL_FIXED_SOLID -DGFS_VARIATIONAL_PRESSURE -DGFS_MATERIAL_VOLUME_PRIMARY \
    -DGFS_MATERIAL_SEARCH_EXTENT -DGFS_VARIATIONAL_PRESSURE ${EXTRA_HOST_CFLAGS:-} "${INC[@]}" \
    -c $H/NativeU64/exam.c -o $OUT/exam.o ) > $OUT/compile_host0.log 2>&1
( cd "$C" && ar r $OUT/libexam.a $OUT/exam.o ) > $OUT/compile_host1.log 2>&1

NL=()
for d in .native-u64 MpiAux Cosmos/CosmosIC/CAMB_Sources Params Cosmos Cosmos/CosmosIC SPH Voro RkS OST \
         RECFAST SPH/JShin/cooling SPH/JShin/ssp SPH/JShin/Extern Cosmos/CosmosRW Timer FFT DenRW \
         ParallelIO Colorize Exam/RT_LF Exam/RT Exam/Kepler Exam/MkGlass2D Exam/Cylinder Exam/Sedov2D; do
  NL+=(-L$NFS/$d)
done
echo "[build2d] host link -> $OUT/native.exe"
( cd "$C" && mpiifx -L$OUT -nofor-main -g -O2 -qopenmp -DINTEL -DXYZDBL -DGOTPM $NFS/.native-u64/eunha2.o \
    -L$R/KeplerSharedVertexRestart_20261114_v1/build "${NL[@]}" \
    -lheader -lcosmology -ltwolpt -lkjhrw -lrks -ltimerutil -lsph -lrecfast -ldenrw -lmpiaux -lparallelIO \
    $OUT/libkh.a -lrt -lrtold -lkp -lglass2d -lcyl -lsedov2d -lexam -lost -lcolor -lmyvoro -lget_lambda \
    -lnew_ssp -lextforce -lfft -lcamb -L/home/kjhan/local/lib -lfftw3f_mpi -lfftw3f -lfftw3f_threads \
    -L/opt/ohpc/pub/cuda/13.0.2/lib64 -lcudart -lcudadevrt -lstdc++ \
    -L/opt/ohpc/pub/intel/oneapi/mkl/latest/lib -Wl,-rpath,/opt/ohpc/pub/intel/oneapi/mkl/latest/lib -lmkl_rt \
    -o $OUT/native.exe -L$OUT -Wl,-rpath,$RPATH -lpressure_variational $OUT/diffusion_runtime.o ) \
    > $OUT/compile_host2.log 2>&1

sha256sum $OUT/libpressure_variational.so $OUT/native.exe | tee $OUT/SHA256SUMS
