#!/bin/bash
# Riemann Taylor-Green (runs/tgv64_riemann) on the allocated Slurm cores; continues from material.chk (old log kept)
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/tgv64_riemann; cd $R
if [ -f log-local ]; then t=$(grep -o 'step=[0-9]* t=[0-9.]*' log-local | tail -n 1 | sed 's/.*t=//'); mv log-local log-local.to_t${t:-x}_$(date +%m%d%H%M); fi
n=$(python3 -c "
c=0
for p in '$CORES'.split(','):
    a,_,b=p.partition('-');c+=int(b or a)-int(a)+1
print(c)")
bash run.sh $CORES $n
