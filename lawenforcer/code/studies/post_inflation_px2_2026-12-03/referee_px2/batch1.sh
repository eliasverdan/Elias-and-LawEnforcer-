#!/bin/bash
# referee PX2 batch 1: full 10-step bisections (PIX's h_crit, guard 3000 s) on the oscillating background, three lanes
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
run() { py -3.11 -B ref_cells.py "$@" > "log_$1.txt" 2>&1; }
( run F_P_0.4515_ceil 0.4515 iii 0.01 ceil osc full 3000; run F_P_0.4515_2e11 0.4515 iii 0.01 2e11 osc full 3000; run F_P_0.38_ceil 0.38 iii 0.01 ceil osc full 3000; run F_P_0.3468_ceil 0.3468 iii 0.01 ceil osc full 3000 ) &
( run F_P_0.42_ceil 0.42 iii 0.01 ceil osc full 3000; run F_C_0.4515_ceil 0.4515 ii 0.03 ceil osc full 3000; run F_C_0.3468_ceil 0.3468 ii 0.03 ceil osc full 3000; run F_C_0.3468_1.5e11 0.3468 ii 0.03 1.5e11 osc full 3000 ) &
( run F_Q_0.4515_ceil 0.4515 ii 0.01 ceil osc full 3000; run F_Q_0.4515_1e11 0.4515 ii 0.01 1e11 osc full 3000; run F_Q_0.4515_1.5e11 0.4515 ii 0.01 1.5e11 osc full 3000; run F_Q_0.4515_2e11 0.4515 ii 0.01 2e11 osc full 3000; run A_Q_0.4515_ceil 0.4515 ii 0.01 ceil avg full 3000; run A_Q_0.4515_1e11 0.4515 ii 0.01 1e11 avg full 3000 ) &
wait
echo BATCH1 DONE
