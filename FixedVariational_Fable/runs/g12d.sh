#!/bin/bash
# EXPERIMENT (no default change): 2D family $1 with build2d/v175 and ONE guard ring (GFS_VAR_BLOCK_REGION=2 GFS_VAR_BLOCK_GUARD=1; adopted 3 / 2), same environment/params/targets as runs/kg_$1; $CORES from the caller
s=$(date +%s)
FAM=kg_$1 NEW=g1_$1 VER=v175 EXTRA="--set GFS_VAR_BLOCK_REGION=2 --set GFS_VAR_BLOCK_GUARD=1" bash /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/rerun_family.sh; rc=$?
echo "[$(date '+%Y-%m-%d %H:%M')] g12d $1: rc=$rc wall=$(( $(date +%s)-s )) s, cores $CORES" >> /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/JOBS.txt
