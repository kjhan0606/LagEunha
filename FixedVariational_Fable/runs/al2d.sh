#!/bin/bash
# 2D family $1 with the adopted default of 2026-12-03 (build2d/v175, no switches: v174 + distance-resolved weight bound of the cell search (same rule as 3D)), same environment/params/targets as runs/kg_$1; $CORES from the caller
s=$(date +%s)
FAM=kg_$1 NEW=al_$1 VER=v175 EXTRA="" bash /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/rerun_family.sh; rc=$?
echo "[$(date '+%Y-%m-%d %H:%M')] al2d $1: rc=$rc wall=$(( $(date +%s)-s )) s, cores $CORES" >> /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/JOBS.txt
