#!/bin/bash
# RR4 post-scan chain: tables, margins by class, decomposition. One worker at a time, BLAS threads limited to 2.
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
PY="<home>/AppData/Local/Microsoft/WindowsApps/python.exe"
echo "START diag $(date -u +%H:%M:%S)"
"$PY" -B rr4_diag.py > rr4_diag_run1_output.txt 2> rr4_diag_run1_stderr.txt
echo "END diag $(date -u +%H:%M:%S) exit $?"
for G in G1 G2 YC; do
  echo "START margin $G $(date -u +%H:%M:%S)"
  "$PY" -B rr4_margin.py rr4_scan_${G}_run1.jsonl > rr4_margin_${G}_run1_output.txt 2> rr4_margin_${G}_run1_stderr.txt
  echo "END margin $G $(date -u +%H:%M:%S) exit $?"
done
