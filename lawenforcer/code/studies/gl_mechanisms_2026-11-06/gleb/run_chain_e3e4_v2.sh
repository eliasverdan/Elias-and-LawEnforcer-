#!/usr/bin/env bash
# GL-EB orchestration v2 (D3: order of runs only). Replaces run_chain_e3e4.sh from 21:10Z; the two python processes
# that script had started (E-4 MAIN w0 in slot A, E-3 LN in slot B) keep running and are waited for here.
#   slot A: (E-4 MAIN w0, running)
#   slot B: (E-3 LN, running) -> E-4 MAIN w1
#   then:   E-4 FINE (2 workers) -> E-3 ONE and E-4 COARSE (one worker) -> E-4 WIDE (2 workers)
# Never more than two python processes of this test at a time.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONIOENCODING=utf-8
stamp() { date -u +"%Y-%m-%dT%H:%M:%SZ"; }
waitfor() { until grep -q "done$\|Traceback" "$1" 2>/dev/null; do sleep 15; done; }
slotA() {
  waitfor gleb_e4_MAIN_w0_run1_output.txt
  echo "$(stamp) slot A: E-4 MAIN w0 finished"
}
slotB() {
  waitfor gleb_e3_LN_run1_output.txt
  echo "$(stamp) slot B: E-3 LN finished; E-4 MAIN w1 starts"
  python gleb_e4.py 1 2 MAIN > gleb_e4_MAIN_w1_run1_output.txt 2>&1
  echo "$(stamp) slot B: E-4 MAIN w1 finished"
}
slotA &
slotB &
wait
echo "$(stamp) E-4 MAIN finished; E-4 FINE starts"
python gleb_e4.py 0 2 FINE > gleb_e4_FINE_w0_run1_output.txt 2>&1 &
python gleb_e4.py 1 2 FINE > gleb_e4_FINE_w1_run1_output.txt 2>&1 &
wait
echo "$(stamp) E-4 FINE finished; E-3 ONE and E-4 COARSE (one worker) start"
python gleb_e3.py ONE > gleb_e3_ONE_run1_output.txt 2>&1 &
python gleb_e4.py 0 1 COARSE > gleb_e4_COARSE_w0_run1_output.txt 2>&1 &
wait
echo "$(stamp) E-3 ONE and E-4 COARSE finished; E-4 WIDE starts"
python gleb_e4.py 0 2 WIDE > gleb_e4_WIDE_w0_run1_output.txt 2>&1 &
python gleb_e4.py 1 2 WIDE > gleb_e4_WIDE_w1_run1_output.txt 2>&1 &
wait
echo "$(stamp) E-4 WIDE finished; chain done"
