#!/bin/bash
# RR4 scan chain: one worker process at a time (sequential), BLAS threads limited to 2.
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
PY="<home>/AppData/Local/Microsoft/WindowsApps/python.exe"
for G in G1 G2 C6 YC; do
  echo "START $G $(date -u +%H:%M:%S)"
  "$PY" -B rr4_scan.py $G rr4_scan_${G}_run1.jsonl > rr4_scan_${G}_run1_output.txt 2> rr4_scan_${G}_run1_stderr.txt
  echo "END $G $(date -u +%H:%M:%S) exit $?"
done
