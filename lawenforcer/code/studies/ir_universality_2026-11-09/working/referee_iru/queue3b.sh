#!/bin/bash
cd "$(dirname "$0")"
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
export PYTHONPATH="<repo>\spectral_route_2026-09\scripts\_deps"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
"$PY" -B ref_frozen.py E0 2 21 heavy > ref_frozen_E0_2_21_output.txt 2>&1
"$PY" -B ref_norms.py > ref_norms_output.txt 2>&1
"$PY" -B ref_fair.py metric E0 0.5 1 16 > ref_fair_metric_E0_s0.5_R1_output.txt 2>&1
"$PY" -B ref_angles.py > ref_angles_output.txt 2>&1
"$PY" -B ref_fair.py small E0 1 0.1 12 > ref_fair_small_E0_1_R0.1_output.txt 2>&1
"$PY" -B ref_fair.py small E0 1 0.01 12 > ref_fair_small_E0_1_R0.01_output.txt 2>&1
"$PY" -B ref_runaway.py > ref_runaway_output.txt 2>&1
"$PY" -B ref_fair.py metric E0 0.2 1 12 > ref_fair_metric_E0_s0.2_R1_output.txt 2>&1
"$PY" -B ref_fair.py metric E0 1.0 1 12 > ref_fair_metric_E0_s1_R1_output.txt 2>&1
echo queue3b done
