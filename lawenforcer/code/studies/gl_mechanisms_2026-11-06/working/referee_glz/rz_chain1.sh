#!/bin/bash
# referee job chain: at most two python processes at once
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
cd "<repo>/spectral_route_2026-09/notes/gl_mechanisms_2026-11-06/working/referee_glz"
until [ -f rz_ladder_F400.json ] && [ -f rz_ladder_F1000.json ]; do sleep 5; if grep -q Traceback rz_ladder_F400_run1_output.txt rz_ladder_F1000_run1_output.txt; then break; fi; done
timeout 3000 python rz_ladder.py S400 2 > rz_ladder_S400_run1_output.txt 2>&1 &
P1=$!
timeout 3000 python rz_ladder.py S1000 2 > rz_ladder_S1000_run1_output.txt 2>&1 &
P2=$!
wait $P1 $P2
timeout 3000 python rz_threshold.py D 4.518e13 "" > rz_threshold_D_mR_run1_output.txt 2>&1 &
P1=$!
timeout 3000 python rz_threshold.py S 4.518e13 "" > rz_threshold_S_mR_run1_output.txt 2>&1 &
P2=$!
wait $P1 $P2
timeout 3000 python rz_yukawa.py > rz_yukawa_run1_output.txt 2>&1 &
P1=$!
python rz_verdict.py > rz_verdict_run1_output.txt 2>&1 &
P2=$!
wait $P1 $P2
echo CHAIN1 DONE
