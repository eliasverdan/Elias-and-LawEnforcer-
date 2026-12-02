#!/bin/bash
# reruns with the two-step D5-first check (0.98 and 0.999 x_D5); the single-check outputs are kept as *_v1
cd "$(dirname "$0")"
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
export PYTHONPATH="<repo>\spectral_route_2026-09\scripts\_deps"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
until [ "$(grep -c "most negative direction" ref_runaway_output.txt 2>/dev/null)" -ge 10 ] || grep -q Traceback ref_runaway_output.txt 2>/dev/null; do sleep 5; done
mkdir -p v1_single_check
for t in small_E0_1_R0.03 small_E0_1_R0.01 deep_E0_s0.003_R1 deep_E0_s0.01_R1 metric_E0_s0.2_R1 metric_E0_s1_R1; do cp ref_fair_${t}_output.txt v1_single_check/ 2>/dev/null; cp ref_fair_${t}.json v1_single_check/ 2>/dev/null; done
"$PY" -B ref_fair.py metric E0 0.2 1 12 > ref_fair_metric_E0_s0.2_R1_output.txt 2>&1
"$PY" -B ref_fair.py metric E0 1.0 1 12 > ref_fair_metric_E0_s1_R1_output.txt 2>&1
"$PY" -B ref_fair.py deep E0 0.003 1 8 > ref_fair_deep_E0_s0.003_R1_output.txt 2>&1
"$PY" -B ref_fair.py deep E0 0.01 1 12 > ref_fair_deep_E0_s0.01_R1_output.txt 2>&1
"$PY" -B ref_fair.py small E0 1 0.03 24 > ref_fair_small_E0_1_R0.03_output.txt 2>&1
"$PY" -B ref_fair.py small E0 1 0.01 12 > ref_fair_small_E0_1_R0.01_output.txt 2>&1
echo queue10 done
