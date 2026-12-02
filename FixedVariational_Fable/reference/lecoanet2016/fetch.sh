#!/bin/bash
# Lecoanet+2016 KH reference solutions (Zenodo 10.5281/zenodo.5803759): Re=1e5, drho=0 (D2048) and drho=1 (D4096), t=2,4,6,8
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/reference/lecoanet2016
for f in 5_2048_1_2 5_2048_1_4 5_2048_1_6 5_2048_1_8 5_4096_2_2 5_4096_2_4 5_4096_2_6 5_4096_2_8; do
  curl -s -L -C - -o $f.h5 https://zenodo.org/api/records/5803759/files/$f.h5/content || echo "fail $f"
done
curl -s https://zenodo.org/api/records/5803759 > record.json
ls -la *.h5 > fetched.txt
echo "[$(date '+%Y-%m-%d %H:%M')] Lecoanet+2016 reference files fetched into reference/lecoanet2016 (see fetched.txt)" >> /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/JOBS.txt
