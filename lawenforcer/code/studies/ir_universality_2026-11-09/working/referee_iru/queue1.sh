#!/bin/bash
# referee queue 1 (one python process at a time)
cd "$(dirname "$0")"
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
export PYTHONPATH="<repo>\spectral_route_2026-09\scripts\_deps"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
until [ -f ref_cert_E0_1_R1.json ]; do sleep 5; done
"$PY" -B ref_frozen.py E0 1 14,18,20 heavy > ref_frozen_E0_1_a_output.txt 2>&1
"$PY" -B ref_frozen.py E0 1 22,0,9 > ref_frozen_E0_1_b_output.txt 2>&1
"$PY" -B ref_fair.py deep E0 0 1 1 > ref_fair_control_output.txt 2>&1
"$PY" -B ref_fair.py small E0 1 0.03 24 > ref_fair_small_E0_1_R0.03_output.txt 2>&1
"$PY" -B ref_fair.py deep E0 0.03 1e4 16 > ref_fair_deep_E0_s0.03_R1e4_output.txt 2>&1
echo queue1 done
