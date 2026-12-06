#!/bin/bash
# sample a running 2D solver: number of running threads and the main thread's stack.  sample_threads.sh <run dir> <out file> [interval s]
# the process is found by its working directory (never by a name pattern alone)
D=$(readlink -f $1); O=$2; I=${3:-0.4}; pid=
for k in $(seq 100); do
  for p in $(pgrep -u $USER -x native.exe); do [ "$(readlink /proc/$p/cwd 2>/dev/null)" = "$D" ] && pid=$p; done
  [ -n "$pid" ] && break; sleep 0.2
done
[ -z "$pid" ] && { echo "no process in $D"; exit 1; }
: > $O
while [ -d /proc/$pid ]; do
  r=0; for s in /proc/$pid/task/*/stat; do st=$(sed 's/.*) //' $s 2>/dev/null | cut -c1); [ "$st" = R ] && r=$((r+1)); done
  eu-stack -p $pid 2>/dev/null | awk '/^TID/{n++} n==1' | cut -d' ' -f1-4 >> $O
  echo "#### $r running" >> $O
  sleep $I
done
