#!/bin/bash
# reruns with the two-step D5-first check, shortened
cd "$(dirname "$0")"
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
export PYTHONPATH="<repo>\spectral_route_2026-09\scripts\_deps"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
until grep -q -E "SUMMARY|Traceback" ref_fair_metric_E0_s0.2_R1_output.txt 2>/dev/null; do sleep 5; done
"$PY" -B ref_runaway2.py > ref_runaway2_output.txt 2>&1
"$PY" -B ref_fair.py deep E0 0.003 1 8 > ref_fair_deep_E0_s0.003_R1_output.txt 2>&1
"$PY" -B ref_fair.py deep E0 0.01 1 12 > ref_fair_deep_E0_s0.01_R1_output.txt 2>&1
"$PY" -B ref_fair.py small E0 1 0.03 24 > ref_fair_small_E0_1_R0.03_output.txt 2>&1
"$PY" -B ref_fair.py small E0 1 0.01 12 > ref_fair_small_E0_1_R0.01_output.txt 2>&1
echo queue12 done
