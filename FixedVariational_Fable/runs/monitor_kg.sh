#!/bin/bash
# progress monitor (every 30 min) of KH 256 (local chain) and Taylor-Green (Slurm); resubmits kg_tgv64 from its checkpoint if the job ends before t=20
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs; cd $R
jid=483445
while true; do
  kh=$(ls -dt kg_kh256_re1e5_t* | head -n 1); kt=$(grep -o 'Time= [0-9.]*' $kh/log | tail -n 1)
  tl=$(ls -t kg_tgv64/log-local* | head -n 1); tt=$(grep -o 'var3d\] step=[0-9]* t=[0-9.e-]*' $tl | tail -n 1 | sed 's/.*t=//')
  rt=$(grep 'material3d timing' tgv64_riemann/log-local | tail -n 1 | grep -o ' t=[0-9.]*')
  q=$(timeout 30 ssh -o BatchMode=yes syntax "squeue -h -j $jid -o %T" 2>/dev/null)
  echo "$(date '+%F %T') KH256 $kh $kt | TGV var t=$tt job $jid ${q:-gone} | TGV Riemann$rt" >> monitor_kg.log
  if [ -z "$q" ] && python3 -c "import sys; sys.exit(0 if float('${tt:-0}')<19.999 else 1)"; then
    new=$(timeout 60 ssh -o BatchMode=yes syntax "cd $R && sbatch -c 16 -J LAGFORCE_kg_tgv64 LAGFORCE_cmd.sbatch 'bash runs/run3d_def.sh kg_tgv64'" 2>&1 | grep -o '[0-9]*$')
    [ -n "$new" ] && { echo "[$(date '+%Y-%m-%d %H:%M')] kg_tgv64 job $jid ended at t=$tt; resubmitted from variational.chk as $new (monitor_kg.sh)." >> JOBS.txt; jid=$new; }
  fi
  if grep -q 'kg_kh256_re1e5_t4.0' <(ls -d kg_kh256_re1e5_t4.0 2>/dev/null) && ! pgrep -u kjhan -f 'chain_ADOPTED2D.sh' >/dev/null && python3 -c "import sys; sys.exit(0 if float('${tt:-0}')>=19.999 else 1)"; then echo "all done" >> monitor_kg.log; break; fi
  sleep 1800
done
