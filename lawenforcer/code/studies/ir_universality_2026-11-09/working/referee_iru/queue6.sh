#!/bin/bash
cd "$(dirname "$0")"
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
export PYTHONPATH="<repo>\spectral_route_2026-09\scripts\_deps"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
until grep -q -E "SUMMARY|Traceback" ref_fair_deep_E_s0.03_R1e4_output.txt 2>/dev/null; do sleep 5; done
"$PY" -B ref_measure.py > ref_measure_output.txt 2>&1
"$PY" -B ref_post.py > ref_post_output.txt 2>&1
echo queue6 done
