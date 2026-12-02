#!/bin/bash
# referee queue 2 (one python process at a time)
cd "$(dirname "$0")"
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
export PYTHONPATH="<repo>\spectral_route_2026-09\scripts\_deps"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
until [ -f ref_sinks_F.json ]; do sleep 5; done
"$PY" -B ref_cert.py E0 2 > ref_cert_E0_2_output.txt 2>&1
"$PY" -B ref_frozen.py E0 2 1,2,17 > ref_frozen_E0_2_output.txt 2>&1
"$PY" -B ref_d2.py > ref_d2_output.txt 2>&1
"$PY" -B ref_fair.py partB E 0 1 8 > ref_fair_partB_E_0_output.txt 2>&1
"$PY" -B ref_fair.py partB E 1 1 5 > ref_fair_partB_E_1_output.txt 2>&1
"$PY" -B ref_fair.py small E0 2 0.03 12 > ref_fair_small_E0_2_R0.03_output.txt 2>&1
"$PY" -B ref_fair.py deep E0 0.01 1 12 > ref_fair_deep_E0_s0.01_R1_output.txt 2>&1
echo queue2 done
