#!/bin/bash
# 2D family $1 rerun with build2d/v169 (adopted default) + GFS_VAR_AV_SQUEEZE=2, same environment/params/targets as runs/kg_$1 ($CORES from the sbatch wrapper)
s=$(date +%s)
FAM=kg_$1 NEW=sq_$1 VER=v169 EXTRA="--set GFS_VAR_AV_SQUEEZE=2" bash /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/rerun_family.sh; rc=$?
echo "[$(date '+%Y-%m-%d %H:%M')] sq2d $1: rc=$rc wall=$(( $(date +%s)-s )) s" >> /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/JOBS.txt
