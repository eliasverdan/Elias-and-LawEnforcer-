#!/usr/bin/env bash
# GL-EB orchestration v3 (D4). Replaces run_chain_e3e4_v2.sh; the two running E-4 MAIN workers are waited for.
#   E-4 MAIN (both workers, running) -> E-4 FINE (two workers)
#   -> E-3 ONE (with D4's pole filter) beside E-4 WIDEDEC (declared widening, one worker)
#   -> E-4 WIDECTRL (controlled widening at the D4-selected roots, two workers).
# E-4 COARSE is cut (D4). Never more than two python processes of this test at a time.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONIOENCODING=utf-8
stamp() { date -u +"%Y-%m-%dT%H:%M:%SZ"; }
waitfor() { until grep -q "done$\|Traceback" "$1" 2>/dev/null; do sleep 15; done; }
waitfor gleb_e4_MAIN_w0_run1_output.txt
waitfor gleb_e4_MAIN_w1_run1_output.txt
echo "$(stamp) E-4 MAIN finished; E-4 FINE starts"
python gleb_e4.py 0 2 FINE > gleb_e4_FINE_w0_run1_output.txt 2>&1 &
python gleb_e4.py 1 2 FINE > gleb_e4_FINE_w1_run1_output.txt 2>&1 &
wait
echo "$(stamp) E-4 FINE finished; E-3 ONE and E-4 WIDEDEC start"
python gleb_e3.py ONE > gleb_e3_ONE_run1_output.txt 2>&1 &
python gleb_e4.py 0 1 WIDEDEC > gleb_e4_WIDEDEC_w0_run1_output.txt 2>&1 &
wait
echo "$(stamp) E-3 ONE and E-4 WIDEDEC finished; E-4 WIDECTRL starts"
python gleb_e4.py 0 2 WIDECTRL > gleb_e4_WIDECTRL_w0_run1_output.txt 2>&1 &
python gleb_e4.py 1 2 WIDECTRL > gleb_e4_WIDECTRL_w1_run1_output.txt 2>&1 &
wait
echo "$(stamp) E-4 WIDECTRL finished; chain done"
