#!/bin/bash
cd "$(dirname "$0")"
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
export PYTHONPATH="<repo>\spectral_route_2026-09\scripts\_deps"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
until grep -q -E "SUMMARY|Traceback" ref_fair_deep_E0_s0.01_R1_output.txt 2>/dev/null; do sleep 5; done
"$PY" -B ref_fair.py deep E0 0.003 1 8 > ref_fair_deep_E0_s0.003_R1_output.txt 2>&1
"$PY" -B ref_fair.py deep E0 0.03 1 12 > ref_fair_deep_E0_s0.03_R1_output.txt 2>&1
"$PY" -B ref_fair.py deep E 0.03 1e4 12 > ref_fair_deep_E_s0.03_R1e4_output.txt 2>&1
echo queue4 done
