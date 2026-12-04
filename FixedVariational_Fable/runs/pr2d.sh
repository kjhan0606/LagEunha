#!/bin/bash
# EXPERIMENT (user 2026-12-04: "가까운 쌍이 많은 시험에서 한 번 더 재시오"): 2D family $1 with build2d/v179, GFS_VAR_BLOCK_PAIR=$2
# (1 = only the cells below the macro step are ticked, 0 = adopted patch), output runs/$3_$1_t*; $CORES from the caller
s=$(date +%s)
FAM=kg_$1 NEW=$3_$1 VER=v179 EXTRA="--set GFS_VAR_BLOCK_PAIR=$2" bash /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/rerun_family.sh; rc=$?
echo "[$(date '+%Y-%m-%d %H:%M')] pr2d $1 pair=$2 ($3): rc=$rc wall=$(( $(date +%s)-s )) s, cores $CORES" >> /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/JOBS.txt
