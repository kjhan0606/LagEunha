#!/bin/bash
# Subsonic (Mach 0.3) inviscid cylinder with the adopted DV default (build2d/v175): $1 = n (200|800), $2 = cores, $3 = end time, $4 = segment length
# IC runs/subcyl_ic${1}_m03g/cylmat.000002.dat (stream tag relabelled to GFSVFRC1 as run2d.py does for the archived IC); environment of runs/kg_cyl
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1; cd $R || exit 1
n=$1; cores=$2; tend=$3; seg=$4; icd=$R/runs/${ICD:-subcyl_ic${n}_m03pv}; work=$R/runs/${WORK:-subcyl${n}_m03}
# 2026-12-04: ICFILE = snapshot (with .exterior / .stream) to continue from, BUILD = build2d/<name> (default v175), ENVJ = environment json
build=$R/build2d/${BUILD:-v175}; envj=${ENVJ:-runs/kg_cyl_t0.25025/environment.json}
if [ -z "$ICFILE" ]; then
mkdir -p $work/ic && cp -p $icd/cylmat.000002.dat $icd/cylmat.000002.dat.exterior $icd/params.dat $work/ic/ || exit 1
python3 -c "
r=open('$icd/cylmat.000002.dat.stream','rb').read(); open('$work/ic/cylmat.000002.dat.stream','wb').write(b'GFSVCPV2'+r[8:])"
fi
printf 'project: LagForce FixedVariational_Fable_20261125_v1\npurpose: subsonic cylinder, DV\nDO_NOT_CANCEL\n' > $work/OWNER.txt
ic=${ICFILE:-$work/ic/cylmat.000002.dat}; t=0; s=$(date +%s)
while python3 -c "import sys; sys.exit(0 if $t < $tend-1e-9 else 1)"; do
  t=$(python3 -c "print(round(min($t+$seg,$tend),6))"); o=$work/to_t$t
  if grep -qs '"rc": 0' $work/local_t$t.out; then ic=$(python3 -c "import json;print(json.loads(open('$work/local_t$t.out').read().strip().splitlines()[-1])['output'])"); continue; fi   # finished segment (resume)
  [ -d $o ] && mv $o $o.aborted_$(date +%s)
  python3 src2d/run2d.py --env $envj --ic $ic --params $work/ic/params.dat --tstop $t --exe $build/native.exe --lib $build/libpressure_variational.so --nice 10 --out $o --cores ${CORES_OVERRIDE:-$cores} --dump-dt ${DUMP:-0.5} > $work/local_t$t.out 2>&1
  grep -q '"rc": 0' $work/local_t$t.out || { echo "[$(date '+%Y-%m-%d %H:%M')] subcyl_run n=$n: FAILED in segment to t=$t ($(tail -c 300 $work/local_t$t.out | tr '\n' ' '))" >> $R/runs/JOBS.txt; exit 1; }
  ic=$(python3 -c "import json;print(json.loads(open('$work/local_t$t.out').read().strip().splitlines()[-1])['output'])")
  echo "[$(date '+%Y-%m-%d %H:%M')] subcyl_run n=$n: t=$t done, wall $(( $(date +%s)-s )) s, cores $cores" >> $R/runs/JOBS.txt
done
