#!/bin/bash
cd "$(dirname "$0")"
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
export PYTHONPATH="<repo>\spectral_route_2026-09\scripts\_deps"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
until grep -q -E "SUMMARY|Traceback" ref_fair_metric_E0_s0.5_R1e4_output.txt 2>/dev/null; do sleep 5; done
"$PY" -B ref_runaway2.py > ref_runaway2_output.txt 2>&1
echo queue11 done
