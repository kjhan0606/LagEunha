#!/bin/bash
# one-line status of the experiments of 2026-11-27 (t, dt, max |dW|/d^2, retries)
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
one(){ L=$(ls -dt runs/$1* 2>/dev/null | head -1)/log; [ -f "$L" ] && echo "$2: $(grep -a VAR_PRESSURE_ACCEPT $L | tail -1 | awk '{printf "%s %s",substr($2,1,10),substr($3,1,12)}') $(grep -a VAR_PRESSURE_ACCEPT $L | tail -1 | grep -o 'cap=[^ ]*' | cut -c1-9) r$(grep -ac VAR_PRESSURE_RETRY $L) $(pgrep -u kjhan -x native.exe | while read p; do [ "$(readlink /proc/$p/cwd)" = "$(dirname $(readlink -f $L))" ] && echo alive; done)"; }
date '+%T'
one cyl2d_v67_final_own_vmat_t "cyl own+vmat"
one cyl2d_v67_final_vmat32_t "cyl vmat32"
one cyl2d_v68_final_vmat_leak_t "cyl vmat+leak"
one cyl2d_v67_final_vmat200_t "cyl vmat200"
one gresho2d_v66_final_proj_long_t "gresho proj"
one gresho2d_v68_final_leak_long_t "gresho leak"
one kep2d_v67_final_vproj_t "kepler vproj"
one kep2d_v68_final_vproj_leak_t "kepler leak"
