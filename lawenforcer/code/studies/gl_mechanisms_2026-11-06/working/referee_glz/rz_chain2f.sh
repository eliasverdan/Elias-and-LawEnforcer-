#!/bin/bash
# referee job chain 2f: at most two python processes of mine at once (rz_bubble.py is already running)
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
cd "<repo>/spectral_route_2026-09/notes/gl_mechanisms_2026-11-06/working/referee_glz"
timeout 3000 python rz_yukawa.py > rz_yukawa_run2_output.txt 2>&1 &
PY=$!
until grep -q -E "done in|Traceback" rz_bubble_run1_output.txt 2>/dev/null; do sleep 5; done
sleep 3
run2 () {
  timeout 3000 python $1 > $2 2>&1 &
  local P1=$!
  timeout 3000 python $3 > $4 2>&1 &
  local P2=$!
  wait $P1 $P2
}
timeout 3000 python rz_landing.py > rz_landing_run1_output.txt 2>&1 &
PL=$!
wait $PY $PL
run2 "rz_ladder.py S100 2" rz_ladder_S100_run1_output.txt "rz_threshold.py D 4.518e13 0.9,1.0" rz_threshold_D_mR_run2_output.txt
run2 "rz_threshold.py S 4.518e13 1.2,1.3" rz_threshold_S_mR_run2_output.txt "rz_r10.py" rz_r10_run1_output.txt
run2 "rz_ladder.py S40 2" rz_ladder_S40_run1_output.txt "rz_ladder.py E100 4" rz_ladder_E100_run1_output.txt
run2 "rz_ladder.py E1000 4" rz_ladder_E1000_run1_output.txt "rz_ladder.py S20 4" rz_ladder_S20_run1_output.txt
run2 "rz_ladder.py S07 4" rz_ladder_S07_run1_output.txt "rz_ladder.py S08 4" rz_ladder_S08_run1_output.txt
timeout 3000 python rz_ladder.py S4pi 4 > rz_ladder_S4pi_run1_output.txt 2>&1
echo CHAIN2F DONE
