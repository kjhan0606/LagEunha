#!/bin/bash
# when runs/kg_noh3d_L3 writes snap_000003 (t=0.75): score it, put the plateau into the manuscript placeholder NOHL3PLAT, log
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
until [ -f $R/runs/kg_noh3d_L3/snap_000003.l3d ]; do sleep 60; done; sleep 60
A=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/Noh3D/analyze.py
cd $R/runs; OPENBLAS_NUM_THREADS=1 taskset -c 29 /home/kjhan/miniconda3/bin/python3 $A --snap kg_noh3d_L3/snap_000003.l3d --ic kg_noh3d_L3/ic.l3d -o kg_noh3d_L3/score_3 > /dev/null 2>&1
p=$(python3 -c "import json;print('%.1f'%json.load(open('kg_noh3d_L3/score_3_summary.json'))['rho_plat'])")
echo "[$(date '+%Y-%m-%d %H:%M')] SIDE-3 3D NOH with the new default (runs/kg_noh3d_L3): plateau $p at t=0.75 (r_s/h0 = 5.3; old default 60.36); inserted into the manuscript (NOHL3PLAT)." >> JOBS.txt
sed -i "s/NOHL3PLAT/$p/" $R/Manuscript/overleaf_20261129/main.tex
echo "plateau $p"
