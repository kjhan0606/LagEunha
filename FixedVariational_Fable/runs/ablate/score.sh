#!/bin/bash
# scores of the nine families for a list of tags against the Riemann references: score.sh <out prefix> tag1 tag2 ...
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
PY="env OPENBLAS_NUM_THREADS=1 taskset -c ${CORE:-28} /home/kjhan/miniconda3/bin/python3"; O=$1; shift; TAGS="$@"
last(){ ls $1/$2.*.dat 2>/dev/null | grep -v "\.dat\." | sort -t. -k2 -n | tail -1; }
{ echo "== KH vs Riemann (density L1, t=2.4 and 2.5)"; $PY analysis/kh2d_vs_riemann.py $(for t in $TAGS; do echo ${t}=runs/${t}_khi_t2.4; done) 2>&1 | tail -3
  $PY analysis/kh2d_vs_riemann.py $(for t in $TAGS; do echo ${t}=runs/${t}_khi_t2.5; done) 2>&1 | tail -2; } > ${O}_kh.txt &
{ for t in $TAGS; do echo "== RT vs Riemann: $t"; $PY analysis/rt_vs_riemann.py runs/${t}_rt_t3.75 runs/${t}_rt_t4.0 2>&1 | tail -3; done; } > ${O}_rt.txt
{ for t in $TAGS; do echo "== Noh: $t"; $PY analysis/noh2d_score.py $(last runs/${t}_noh_t0.6 khout) 2>&1 | tail -2; done; } > ${O}_noh.txt
{ for t in $TAGS; do echo "== Kepler: $t"; $PY analysis/kepler_score.py $(last runs/${t}_kepler_t62.83185307179586 khout) 2>&1 | tail -2; done; } > ${O}_kepler.txt
{ echo "== Sedov 2D"; $PY analysis/sedov2d_compare.py $(for t in $TAGS; do echo ${t}=runs/${t}_sedov2d_t0.1; done) 2>&1 | tail -$(( $(echo $TAGS | wc -w)+3 )); } > ${O}_sedov.txt
{ echo "== Gresho"; for T in .6 1.2 1.8 2.4 3.0; do echo "t=$T"; $PY analysis/gresho2d_compare.py $(for t in $TAGS; do echo ${t}=runs/${t}_gresho_t$T; done) 2>&1 | tail -$(( $(echo $TAGS | wc -w)+1 )); done; } > ${O}_gresho.txt
{ echo "== Riemann problems"; $PY analysis/rp2d_compare.py analysis/riemann2d_ref/config3_n800.npz ${O}_rp3.png $(for t in $TAGS; do echo ${t}=$(last runs/${t}_rp3_t0.1 khout); done) --box 3 2>&1 | tail -$(( $(echo $TAGS | wc -w)+2 ))
  $PY analysis/rp2d_compare.py analysis/riemann2d_ref/config12_n800.npz ${O}_rp12.png $(for t in $TAGS; do echo ${t}=$(last runs/${t}_rp12_t0.0833333333333 khout); done) --box 3 2>&1 | tail -$(( $(echo $TAGS | wc -w)+2 )); } > ${O}_rp.txt
{ echo "== Cylinder t=3.50025"; $PY analysis/cyl_compare.py 3.50025 $(for t in $TAGS; do echo ${t}=runs/${t}_cyl_t3.50025; done) 2>&1 | tail -$(( 2*$(echo $TAGS | wc -w)+6 )); } > ${O}_cyl.txt
wait
{ echo "== identical to b6 at the last snapshot of each family?"; for t in $TAGS; do [ $t = b6 ] && continue; printf "%-5s " $t
   for f in gresho_t3.0 kepler_t62.83185307179586 khi_t2.5 noh_t0.6 rp12_t0.0833333333333 rp3_t0.1 rt_t4.0 sedov2d_t0.1 cyl_t3.50025; do r=$($PY analysis/cmp_snapshot_fields.py runs/b6_$f runs/${t}_$f 2>&1 | tail -1 | cut -c1-9); printf "%s:%s " ${f%%_t*} ${r:0:5}; done; echo; done
  echo "== wall seconds per family (Slurm, 4 lanes)"; for t in $TAGS; do printf "%-5s " $t; for f in cyl gresho kepler khi noh rp12 rp3 rt sedov2d; do w=$(grep -h "reg218 $t $f:" runs/JOBS.txt | tail -1 | sed 's/.*wall=\([0-9]*\) s.*/\1/'); printf "%s:%s " $f ${w:--}; done; echo; done; } > ${O}_id.txt
cat ${O}_id.txt
