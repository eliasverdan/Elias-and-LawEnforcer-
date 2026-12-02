#!/bin/bash
cd "$(dirname "$0")"
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
export PYTHONPATH="<repo>\spectral_route_2026-09\scripts\_deps"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
until grep -q -E "SUMMARY|Traceback" ref_fair_deep_E0_s0.03_R1e4_output.txt 2>/dev/null; do sleep 5; done
"$PY" -B ref_norms.py > ref_norms_output.txt 2>&1
"$PY" -B ref_angles.py > ref_angles_output.txt 2>&1
"$PY" -B ref_fair.py small E0 1 0.1 12 > ref_fair_small_E0_1_R0.1_output.txt 2>&1
"$PY" -B ref_fair.py small E0 1 0.01 12 > ref_fair_small_E0_1_R0.01_output.txt 2>&1
echo queue3 done
