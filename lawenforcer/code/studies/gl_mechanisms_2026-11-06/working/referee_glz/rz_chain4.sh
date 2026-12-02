#!/bin/bash
# referee job chain 4 (after chain 2f): at most two python processes at once
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
cd "<repo>/spectral_route_2026-09/notes/gl_mechanisms_2026-11-06/working/referee_glz"
until grep -q "CHAIN2F DONE" rz_chain2f_log.txt 2>/dev/null; do sleep 5; done
timeout 3000 python rz_s100win.py S100 > rz_s100win_S100_run1_output.txt 2>&1 &
P1=$!
timeout 3000 python rz_yukawa.py > rz_yukawa_run3_output.txt 2>&1 &
P2=$!
wait $P1
timeout 3000 python rz_cross400.py > rz_cross400_run1_output.txt 2>&1 &
P3=$!
wait $P2 $P3
echo CHAIN4 DONE
