#!/bin/sh
# U16 scan launcher: three workers (A: global 1e16, B: global 2e15, C: library-only rest + controls)
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
RS="-0.5 -0.3 -0.2 -0.1 -0.05 0 0.05 0.1 0.2 0.5"
A=""; B=""; C=""
for r in $RS; do
  A="$A RLPSXY:1e16:1:0.5681:D:$r:1:1"
  B="$B RLPSXY:2e15:1:0.5681:D:$r:1:1"
done
A="$A RLPSXY:1e16:1:0.5681:D:-0.9:1:1"
for Lb in 2e15 1e16; do for lam in 1 0.1; do for p in 0.5681:D 0.3:D 1e-05:S; do for r in $RS; do
  if [ "$lam" = "1" ] && [ "$p" = "0.5681:D" ]; then continue; fi
  C="$C RLPSXY:$Lb:$lam:$p:$r:0:1"
done; done; done; done
C="$C RLPSXY:2e15:1:0.5681:D:-0.3:0:-1 RLPSXY:2e15:1:0.5681:D:0.05:0:-1 RLPSXY:2e15:1:0.5681:D:0:0:-1"
nohup py -3.11 -u u_run.py run_A.jsonl $A > run_A_log.txt 2>&1 &
nohup py -3.11 -u u_run.py run_B.jsonl $B > run_B_log.txt 2>&1 &
nohup py -3.11 -u u_run.py run_C.jsonl $C > run_C_log.txt 2>&1 &
echo launched
