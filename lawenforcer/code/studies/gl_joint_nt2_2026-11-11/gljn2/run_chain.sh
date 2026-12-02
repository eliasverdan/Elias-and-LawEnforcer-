#!/bin/bash
# Test GL-JN2, chain driver for the phase with ONE engine worker (w0) and one neutrino-side process (machinery
# only; it decides nothing): queues the S2 jobs (copies of stubs/s2.py) and runs S3 after each, for the candidates
# given, iterations 0 and 1. Iteration 1 is queued for every candidate that has a frame at iteration 0 (protocol
# s.3.6). Iteration 2 is NOT queued here (it is decided by hand from the rule of s.3.6 and recorded).
# Restartable: every step is skipped if its output exists.
# Usage: bash run_chain.sh <candidate ids...>
cd "$(dirname "$0")" || exit 1
unset PYTHONPATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
stamp() { date -u +%Y-%m-%dT%H:%M:%SZ; }
queue() {  # queue <prefix> <c> <it>
  if [ -f "out/S2_c$2_it$3.json" ]; then return; fi
  if ls jobs/j*_s2_c$2_it$3_w0.py >/dev/null 2>&1; then
    if ls jobs/j*_s2_c$2_it$3_w0.failed >/dev/null 2>&1; then echo "$(stamp) S2 c$2 it$3 FAILED earlier: not requeued"; fi
    return
  fi
  cp stubs/s2.py "jobs/$1_s2_c$2_it$3_w0.py"; echo "$(stamp) queued S2 c$2 it$3"
}
wait_s2() {  # wait_s2 <c> <it>: 0 if the output exists, 1 if the job failed
  while true; do
    [ -f "out/S2_c$1_it$2.json" ] && return 0
    ls jobs/j*_s2_c$1_it$2_w0.failed >/dev/null 2>&1 && return 1
    sleep 5
  done
}
s3() {  # s3 <c> <it>
  if [ -f "out/S3_c$1_it$2.json" ]; then return; fi
  while true; do   # no two neutrino-side processes start within 80 s
    now=$(date +%s); last=$(cat s3_last_start.txt 2>/dev/null || echo 0)
    if [ $((now - last)) -ge 80 ]; then break; fi
    sleep 5
  done
  date +%s > s3_last_start.txt
  echo "$(stamp) S3 c$1 it$2 start"
  py -3.11 -B gljn2_nu.py s3 "$1" "it$2" 1 > "nu_s3_c$1_it$2_run1_console.txt" 2>&1
  echo "$(stamp) S3 c$1 it$2 end exit $?"
}
n=10
for c in "$@"; do queue "j$n" "$c" 0; n=$((n + 1)); done
n=20
for c in "$@"; do
  if wait_s2 "$c" 0; then
    s3 "$c" 0
    if grep -q '"frame": null' "out/S3_c${c}_it0.json"; then echo "$(stamp) c$c: no frame at iteration 0: no iteration 1"
    else queue "j$n" "$c" 1; fi
  else echo "$(stamp) S2 c$c it0 FAILED"; fi
  n=$((n + 1))
done
for c in "$@"; do
  if ls jobs/j*_s2_c${c}_it1_w0.py >/dev/null 2>&1 || [ -f "out/S2_c${c}_it1.json" ]; then
    if wait_s2 "$c" 1; then s3 "$c" 1; else echo "$(stamp) S2 c$c it1 FAILED"; fi
  fi
done
echo "$(stamp) chain driver done"
