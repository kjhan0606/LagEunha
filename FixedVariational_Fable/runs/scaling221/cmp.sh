#!/bin/bash
# cmp.sh <build> <tag> [extra run2d args]: the four cases at 16 threads with a build; wall per step and identity against v221
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
R=runs/scaling221; V=build2d/$1; tag=$2; shift 2; N=${NT:-16}
t(){ local nm=$1 e=$2 ic=$3 ts=$4; shift 4; local o=$R/c_${tag}_$nm; [ -d $o ] || python3 src2d/run2d.py --env $e/environment.json --ic $ic --params $e/params.dat --tstop $ts --exe $V/native.exe --lib $V/libpressure_variational.so --nice 10 --out $o --cores 41-$((40+N)) --set OMP_NUM_THREADS=$N "$@" > $R/local_c_${tag}_$nm.out 2>&1
 printf "%-6s %-12s wall/step %s (v221 %s)  " $nm $tag $(grep VAR_PRESSURE_ACCEPT $o/log | grep -o "total_s=[0-9.]*" | cut -d= -f2 | awk '{s+=$1}END{printf "%.4f", s/NR}') $(grep VAR_PRESSURE_ACCEPT $R/${nm}_n$N/log | grep -o "total_s=[0-9.]*" | cut -d= -f2 | awk '{s+=$1}END{printf "%.4f", s/NR}'); OPENBLAS_NUM_THREADS=1 taskset -c 28 /home/kjhan/miniconda3/bin/python3 analysis/cmp_snapshot_fields.py $R/${nm}_n16 $o | tail -1 | cut -c1-10; }
t cyl runs/b6_cyl_t3.25205 runs/b6_cyl_t3.002/cylmat.000652.dat 3.022 "$@"
t khi runs/b6_khi_t2.1 runs/b6_khi_t1.725/khout.003243.dat 1.735 "$@"
t sedov runs/b6_sedov2d_t0.1 $(python3 -c "import json;print(json.load(open('runs/b6_sedov2d_t0.1/launch.json'))['ic'])") 0.1 "$@"
t noh runs/b6_noh_t0.6 runs/noh2d_ic/rp09/khout.000001.dat 0.6 "$@"
