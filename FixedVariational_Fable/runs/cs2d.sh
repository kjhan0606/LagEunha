#!/bin/bash
# 2D family $1 rerun with build2d/v173 + GFS_FV_CELL_SEARCH_BALL=1 (vertex-ball candidate search; physics unchanged), same environment/params/targets as runs/kg_$1; $CORES from the caller
s=$(date +%s)
FAM=kg_$1 NEW=cs_$1 VER=v173 EXTRA="--set GFS_FV_CELL_SEARCH_BALL=1" bash /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/rerun_family.sh; rc=$?
echo "[$(date '+%Y-%m-%d %H:%M')] cs2d $1: rc=$rc wall=$(( $(date +%s)-s )) s, cores $CORES" >> /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/JOBS.txt
