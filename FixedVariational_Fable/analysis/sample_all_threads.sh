#!/bin/bash
# sample every thread's stack of a running 2D solver (eu-stack -s, all threads).  sample_all_threads.sh <run dir> <out file> [interval s]
# the process is found by its working directory (never by a name pattern alone)
D=$(readlink -f $1); O=$2; I=${3:-0.3}; pid=
for k in $(seq 150); do
  for p in $(pgrep -u $USER -x native.exe); do [ "$(readlink /proc/$p/cwd 2>/dev/null)" = "$D" ] && pid=$p; done
  [ -n "$pid" ] && break; sleep 0.2
done
[ -z "$pid" ] && { echo "no process in $D"; exit 1; }
: > $O
while [ -d /proc/$pid ]; do
  eu-stack -s -p $pid 2>/dev/null >> $O
  echo "#### sample" >> $O
  sleep $I
done
