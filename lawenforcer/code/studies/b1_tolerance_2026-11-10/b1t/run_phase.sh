#!/bin/bash
# Test B1T job runner: staggered starts, because three workers loading at the same moment ran out of memory (D2).
# Usage: bash run_phase.sh checks | bash run_phase.sh sets <set> [<set> ...]
cd "$(dirname "$0")"
if [ "$1" = "checks" ]; then
  "$PY" b1t_run.py kfull > kfull_W_run1_output.txt 2>&1 &
  ping -n 75 127.0.0.1 > /dev/null
  "$PY" b1t_run.py mono > mono_W_run1_output.txt 2>&1 &
  wait
  cat kfull_W_run1_output.txt mono_W_run1_output.txt
else
  shift
  for s in "$@"; do
    for k in 0 1 2; do
      "$PY" b1t_run.py tol $s $k 3 > tol_${s}_w${k}_run1_output.txt 2>&1 &
      ping -n 75 127.0.0.1 > /dev/null
    done
    wait
    "$PY" b1t_summary.py $s > summary_${s}_run1_output.txt 2>&1
    cat summary_${s}_run1_output.txt
    grep -l "Traceback" tol_${s}_w*_run1_output.txt
  done
fi
