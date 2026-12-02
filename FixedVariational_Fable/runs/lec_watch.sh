#!/bin/bash
# Login-node watcher (every 30 min): resubmits each Slurm chain of the Lecoanet KH runs until it is done (t=10, as in Lecoanet+2016) or failed.
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs; cd $R
while :; do
  alldone=1
  for spec in "d0_n256 16 runs/lec_ic/d0_n256/khout.000001.dat runs/lec_ic/d0_n256/params.dat" "d0_n512 24 runs/lec_ic/d0_n512/khout.000001.dat runs/lec_ic/d0_n512/params.dat" "d1_n512 24 runs/lec_ic/d1_n512/khout.000001.dat runs/lec_ic/d1_n512/params.dat"; do
    set -- $spec; name=$1; nc=$2; ic=$3; par=$4
    [ "$(cat lec_$name.done 2>/dev/null)" = 10 ] && continue
    [ -e lec_$name.failed ] && continue
    alldone=0
    q=$(ssh -o BatchMode=yes syntax "squeue -h -u kjhan -n LAGFORCE_lec_$name -o %i" 2>/dev/null)
    if [ -z "$q" ]; then
      j=$(ssh -o BatchMode=yes syntax "cd $R && sbatch -p a100_pcie,h100,a40,a10 -c $nc -t 2-00:00:00 -J LAGFORCE_lec_$name LAGFORCE_cmd.sbatch 'bash runs/lec_chain.sh $name $ic $par 10'" 2>&1 | grep -o '[0-9]*$')
      echo "[$(date '+%Y-%m-%d %H:%M')] lec_watch: submitted $j LAGFORCE_lec_$name ($nc cores)" >> JOBS.txt
    fi
  done
  [ $alldone = 1 ] && { echo "[$(date '+%Y-%m-%d %H:%M')] lec_watch: all Lecoanet chains done or failed" >> JOBS.txt; exit 0; }
  sleep 1800
done
