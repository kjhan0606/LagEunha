#!/bin/bash
# Per-thread CPU occupancy of my native.exe runs on this node over an interval (default 20 s): utime+stime of every thread
# from /proc/<pid>/task/<tid>/stat, two samples. thread_occupancy.sh [seconds] [cwd pattern]
T=${1:-20}; PAT=${2:-FixedVariational_Fable}; HZ=$(getconf CLK_TCK)
snap(){ for t in /proc/$1/task/*; do awk -v id=${t##*/} '{n=split($0,a,") "); split(a[n],b," "); print id, b[12]+b[13], b[37]}' $t/stat 2>/dev/null; done; }
for p in $(pgrep -u $USER native.exe); do c=$(readlink /proc/$p/cwd); case "$c" in *$PAT*) ;; *) continue;; esac
  snap $p > /tmp/occ_a_$p; done
sleep $T
for f in /tmp/occ_a_*; do p=${f##*_}; [ -d /proc/$p ] || continue; c=$(readlink /proc/$p/cwd)
  snap $p > /tmp/occ_b_$p
  echo "pid $p ${c##*runs/}  allowed $(grep Cpus_allowed_list /proc/$p/status | cut -f2)"
  join <(sort /tmp/occ_a_$p) <(sort /tmp/occ_b_$p) | awk -v T=$T -v HZ=$HZ -v main=$p '{u=100*($4-$2)/HZ/T; if($1==main)m=u; else if(u>0.5){w[++n]=u; s+=u; printf "%.0f(c%s) ",u,$5}} END{printf "\n   main thread %.0f %%; %d worker threads above 0.5 %%, mean %.0f %%; total %.0f %% = %.1f cores of 16\n", m, n, n?s/n:0, m+s, (m+s)/100}'
  rm -f /tmp/occ_a_$p /tmp/occ_b_$p; done
