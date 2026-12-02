#!/usr/bin/env bash
# The tree-level vacuum check's run (TV_FROZEN.txt CONVENTIONS): parts K, A, B, then C in the frozen order.
# Usage: bash tv_run_all.sh <run id>   (each part logs to tv_<part>..._run<id>_output.txt)
set -u
cd "$(dirname "$0")"
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
export TV_RUN="$1" PYTHONIOENCODING=utf-8 OPENBLAS_NUM_THREADS=12 OMP_NUM_THREADS=12
for part in K A B; do
  "$PY" tv_check.py "$part" > "tv_${part}_run${TV_RUN}_output.txt" 2>&1
  echo "exit $?" >> "tv_${part}_run${TV_RUN}_output.txt"
done
for mk in "FD 1.07" "Honly 1.07" "FD 1.10" "Honly 1.10" "FD 1.00" "Honly 1.00"; do
  set -- $mk
  f="tv_C_${1}_${2}_run${TV_RUN}_output.txt"
  "$PY" tv_check.py C "$1" "$2" > "$f" 2>&1
  echo "exit $?" >> "$f"
done
echo "all parts done"
