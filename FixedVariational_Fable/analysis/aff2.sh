#!/bin/bash
for p in $(pgrep -u kjhan -x native.exe); do
  cwd=$(readlink /proc/$p/cwd); case "$cwd" in *FixedVariational_Fable_20261125_v1*) ;; *) continue;; esac
  tr '\0' '\n' < /proc/$p/environ | grep -E '^(OMP_|GOMP|KMP_|MKL_NUM|OPENBLAS)' | tr '\n' ' '; echo
  for t in /proc/$p/task/*; do echo "$(basename $t) psr=$(awk '{print $39}' $t/stat) allowed=$(awk '/Cpus_allowed_list/{print $2}' $t/status) util=$(awk '{print $14+$15}' $t/stat)"; done
done
