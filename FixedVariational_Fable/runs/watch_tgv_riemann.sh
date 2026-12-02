#!/bin/bash
# keep runs/tgv64_riemann going: when its solver stops at a chunk limit ("checkpoint for continuation") and t<20, start it again (old log kept)
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/tgv64_riemann
while true; do
  sleep 600
  alive=0; for p in $(pgrep -u kjhan -x solver); do [ "$(readlink /proc/$p/cwd)" = "$R" ] && alive=1; done
  if [ $alive = 0 ]; then
    t=$(grep -o 'step=[0-9]* t=[0-9.]*' $R/log-local | tail -n 1 | sed 's/.*t=//')
    if tail -n 1 $R/log-local | grep -q 'checkpoint for continuation' && python3 -c "import sys; sys.exit(0 if float('${t:-0}')<19.999 else 1)"; then
      mv $R/log-local $R/log-local.to_t$t; setsid nohup bash $R/run.sh 47-58 12 > /dev/null 2>&1 < /dev/null &
      echo "[$(date '+%Y-%m-%d %H:%M')] tgv64_riemann stopped at its chunk limit at t=$t; continued from material.chk (watch_tgv_riemann.sh)." >> $R/../JOBS.txt
    else echo "[$(date '+%Y-%m-%d %H:%M')] tgv64_riemann stopped at t=$t without a continuation checkpoint; watcher ends." >> $R/../JOBS.txt; break; fi
  fi
done
