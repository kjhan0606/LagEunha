#!/bin/bash
# Login-node watcher (every 30 min) for the Slurm Riemann Taylor-Green: resubmits LAGFORCE_tgv_riemann until t=20;
# stops if a job ends without progress.
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs; cd $R
last=-1
while :; do
  q=$(ssh -o BatchMode=yes syntax "squeue -h -u kjhan -n LAGFORCE_tgv_riemann -o %i" 2>/dev/null)
  if [ -z "$q" ]; then
    t=$(cat tgv64_riemann/log-local* 2>/dev/null | grep -o 'step=[0-9]* t=[0-9.]*' | sed 's/.*t=//' | sort -g | tail -n 1)
    if python3 -c "import sys; sys.exit(0 if float('${t:-0}')>=19.999 else 1)"; then echo "[$(date '+%Y-%m-%d %H:%M')] tgv_riemann_watch: reached t=$t, done" >> JOBS.txt; exit 0; fi
    if [ "$t" = "$last" ]; then echo "[$(date '+%Y-%m-%d %H:%M')] tgv_riemann_watch: no progress since the last submission (t=$t); watcher stops" >> JOBS.txt; exit 1; fi
    j=$(ssh -o BatchMode=yes syntax "cd $R && sbatch -p a100_pcie,h100,a40 -c 48 -t 2-00:00:00 -J LAGFORCE_tgv_riemann LAGFORCE_cmd.sbatch 'bash runs/tgv_riemann_slurm.sh'" 2>&1 | grep -o '[0-9]*$')
    echo "[$(date '+%Y-%m-%d %H:%M')] tgv_riemann_watch: submitted $j LAGFORCE_tgv_riemann (48 cores) from t=$t" >> JOBS.txt
    last=$t
  fi
  sleep 1800
done
