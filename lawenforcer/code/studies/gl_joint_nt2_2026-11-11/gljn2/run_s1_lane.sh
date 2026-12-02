#!/bin/bash
# Test GL-JN2, stage S1 driver (machinery only): one lane = one angle setting, seed sets P then Q, one after the
# other. Two lanes run side by side (BF and FREE); a lane waits until at least 80 s have passed since the last
# start of any S1 process (file s1_last_start.txt), so that no two processes start within 75 s.
# Usage: bash run_s1_lane.sh <BF|FREE> <initial delay in s>
cd "$(dirname "$0")" || exit 1
ANG=$1
sleep "${2:-0}"
unset PYTHONPATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for SET in P Q; do
  if [ -f "out/S1_${ANG}_${SET}_run1.json" ]; then echo "S1 $ANG $SET exists: skipped"; continue; fi
  while true; do
    now=$(date +%s); last=$(cat s1_last_start.txt 2>/dev/null || echo 0)
    if [ $((now - last)) -ge 80 ]; then break; fi
    sleep 5
  done
  date +%s > s1_last_start.txt
  echo "start S1 $ANG $SET $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  py -3.11 -B gljn2_nu.py s1 "$ANG" "$SET" 1 > "nu_s1_${ANG}_${SET}_run1_console.txt" 2>&1
  echo "end   S1 $ANG $SET $(date -u +%Y-%m-%dT%H:%M:%SZ) exit $?"
done
