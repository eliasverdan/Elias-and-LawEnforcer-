#!/bin/bash
# referee job chain 5 (after chain 4): direction-aware windows for the Z-A S jobs; at most two python processes
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
cd "<repo>/spectral_route_2026-09/notes/gl_mechanisms_2026-11-06/working/referee_glz"
until grep -q "CHAIN4 DONE" rz_chain4_log.txt 2>/dev/null; do sleep 5; done
timeout 3000 python rz_s100win.py S40 > rz_s100win_S40_run1_output.txt 2>&1 &
P1=$!
timeout 3000 python rz_s100win.py S07 > rz_s100win_S07_run1_output.txt 2>&1 &
P2=$!
wait $P1 $P2
timeout 3000 python rz_s100win.py S08 > rz_s100win_S08_run1_output.txt 2>&1 &
P1=$!
timeout 3000 python rz_s100win.py S20 > rz_s100win_S20_run1_output.txt 2>&1 &
P2=$!
wait $P1 $P2
timeout 3000 python rz_s100win.py S4pi > rz_s100win_S4pi_run1_output.txt 2>&1
echo CHAIN5 DONE
