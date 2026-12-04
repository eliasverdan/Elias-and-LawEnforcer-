#!/bin/bash
# RR4 second post-scan chain: competitors by class at representative points, then the heavy-partner-mass stress test.
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
PY="<home>/AppData/Local/Microsoft/WindowsApps/python.exe"
until grep -q "END margin YC" run_post_log.txt; do sleep 5; done
echo "START margin2 $(date -u +%H:%M:%S)"
"$PY" -B rr4_margin2.py > rr4_margin2_run1_output.txt 2> rr4_margin2_run1_stderr.txt
echo "END margin2 $(date -u +%H:%M:%S) exit $?"
echo "START sens $(date -u +%H:%M:%S)"
"$PY" -B rr4_sens.py > rr4_sens_run1_output.txt 2> rr4_sens_run1_stderr.txt
echo "END sens $(date -u +%H:%M:%S) exit $?"
