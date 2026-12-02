#!/bin/bash
cd "$(dirname "$0")"
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
export PYTHONPATH="<repo>\spectral_route_2026-09\scripts\_deps"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
"$PY" -B ref_fair.py metric E0 0.2 1 12 > ref_fair_metric_E0_s0.2_R1_output.txt 2>&1
"$PY" -B ref_fair.py metric E0 1.0 1 12 > ref_fair_metric_E0_s1_R1_output.txt 2>&1
"$PY" -B ref_runaway.py > ref_runaway_output.txt 2>&1
echo queue8 done
