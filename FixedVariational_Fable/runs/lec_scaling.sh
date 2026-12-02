#!/bin/bash
# Thread scaling of 2D KH 512x1024 (Lecoanet+2016, drho=1, Re=1e5, build2d/v161): same short run on 16, 32 and all allocated cores ($CORES)
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1; cd $R
all=$(python3 -c "
s='$CORES';c=[]
for p in s.split(','):
    a,_,b=p.partition('-');c+=range(int(a),int(b or a)+1)
print(' '.join(map(str,c)))")
set -- $all; n=$#
for k in 16 32 $n; do
  cs=$(echo $all | tr ' ' '\n' | head -$k | paste -sd,)
  o=runs/lec_scale_n512_c$k; rm -rf $o
  python3 src2d/run2d.py --env runs/kg_kh256_re1e5_t3.0/environment.json --ic runs/lec_ic/d1_n512/khout.000001.dat --params runs/lec_ic/d1_n512/params.dat --tstop 0.004 --exe build2d/v161/native.exe --lib build2d/v161/libpressure_variational.so --out $o --cores $cs > runs/local-lec_scale_c$k.out 2>&1
  echo "cores $k: $(tail -1 runs/local-lec_scale_c$k.out)"
done
