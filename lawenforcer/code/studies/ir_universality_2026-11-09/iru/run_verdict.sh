#!/bin/bash
# Test IRU: wait for the starts, then Part C's verdict set (R = 1e4) and R = 1, three single-threaded workers.
cd "$(dirname "$0")"
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
export PYTHONPATH="<repo>\spectral_route_2026-09\scripts\_deps"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
until [ -f starts_E0_1.json ] && [ -f starts_E0_2.json ]; do sleep 20; done
echo "starts ready $(date)"
for k in 0 1 2; do "$PY" iru_partC.py $k 3 96 > partC_w${k}_run1_output.txt 2>&1 & done
wait
echo "Part C done $(date)"
"$PY" iru_summary.py > partC_summary_run1_output.txt 2>&1
cat partC_summary_run1_output.txt
