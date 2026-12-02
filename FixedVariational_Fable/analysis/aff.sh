#!/bin/bash
for p in $(pgrep -u kjhan -x solver; pgrep -u kjhan -x native.exe); do
  cwd=$(readlink /proc/$p/cwd 2>/dev/null); case "$cwd" in *FixedVariational_Fable_20261125_v1*) ;; *) continue;; esac
  echo "pid=$p cwd=${cwd##*/runs/} allowed=$(awk '/Cpus_allowed_list/{print $2}' /proc/$p/status) threads=$(ls /proc/$p/task | wc -l) omp=$(tr '\0' '\n' < /proc/$p/environ | grep -E '^OMP_NUM_THREADS=' )"
  for t in /proc/$p/task/*; do awk '{print $39}' $t/stat; done | sort -n | uniq -c | awk '{printf "%s:%s ",$2,$1} END{print ""}'
done
