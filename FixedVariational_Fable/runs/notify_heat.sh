#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
until grep -q '"rc"' local-diagkh_heat.out 2>/dev/null; do sleep 120; done
echo "[$(date '+%Y-%m-%d %H:%M')] diagkh_heat ended: $(tail -n 1 local-diagkh_heat.out | cut -c1-120); last t $(grep -o 'Time= [0-9.]*' diagkh_heat/log | tail -n 1); identity messages $(grep -c 'heat identity' diagkh_heat/log)" >> JOBS.txt
