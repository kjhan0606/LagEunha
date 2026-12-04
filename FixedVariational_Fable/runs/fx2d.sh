#!/bin/bash
# 2D family $1 with build2d/v178 (v175 + defaults installed before the cylinder's first operator call; new switches off), no extra switches,
# same environment/params/targets as runs/kg_$1, output runs/fx_$1_t*; $CORES from the caller
s=$(date +%s)
FAM=kg_$1 NEW=fx_$1 VER=v178 EXTRA="" bash /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/rerun_family.sh; rc=$?
echo "[$(date '+%Y-%m-%d %H:%M')] fx2d $1: rc=$rc wall=$(( $(date +%s)-s )) s, cores $CORES" >> /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/JOBS.txt
