#!/bin/bash
# referee PX2 batch 2: T2 variant (mu 'pos') on deciding cells; (ii)/0.01 low H_*; TI edge refinement (averaged + osc)
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
run() { py -3.11 -B ref_cells.py "$@" > "log_$1.txt" 2>&1; }
( run F_P_0.4515_ceil_pos 0.4515 iii 0.01 ceil osc full 3000 - pos; run F_C_0.4515_1e11_pos 0.4515 ii 0.03 1e11 osc full 3000 - pos; run F_C_0.4515_1e11 0.4515 ii 0.03 1e11 osc full 3000 - abs; run F_P_0.42_ceil_pos 0.42 iii 0.01 ceil osc full 3000 - pos ) &
( run F_Q_0.3468_ceil 0.3468 ii 0.01 ceil osc full 3000; run F_Q_0.3468_1e11 0.3468 ii 0.01 1e11 osc full 3000; for t in 2e9 3e9 5e9; do run A_TI_0.4515_$t 0.4515 ii 0.03 $t avg full 3000 - abs E TI; run A_TI_0.3468_$t 0.3468 ii 0.03 $t avg full 3000 - abs E TI; done; run F_TI_0.4515_3e9 0.4515 ii 0.03 3e9 osc full 3000 - abs E TI; run F_TI_0.4515_1e10 0.4515 ii 0.03 1e10 osc full 3000 - abs E TI ) &
wait
echo BATCH2 DONE
