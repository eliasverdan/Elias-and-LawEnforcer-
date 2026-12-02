#!/usr/bin/env bash
# GL-EB orchestration v4 (D5). Replaces run_chain_e3e4_v3.sh; the two running E-4 FINE workers are waited for.
#   E-4 FINE (both workers, running) -> E-3 ONE (D4 filter) beside E-4 WIDEDEC (declared widening, one worker)
#   -> the back-reaction reading (gleb_diag_backreaction.py) -> gleb_analyze.py.
# E-4 WIDECTRL is cut (D5). Never more than two python processes of this test at a time.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONIOENCODING=utf-8
stamp() { date -u +"%Y-%m-%dT%H:%M:%SZ"; }
waitfor() { until grep -q "done$\|Traceback" "$1" 2>/dev/null; do sleep 15; done; }
waitfor gleb_e4_FINE_w0_run1_output.txt
waitfor gleb_e4_FINE_w1_run1_output.txt
echo "$(stamp) E-4 FINE finished; E-3 ONE and E-4 WIDEDEC start"
python gleb_e3.py ONE > gleb_e3_ONE_run1_output.txt 2>&1 &
python gleb_e4.py 0 1 WIDEDEC > gleb_e4_WIDEDEC_w0_run1_output.txt 2>&1 &
wait
echo "$(stamp) E-3 ONE and E-4 WIDEDEC finished; back-reaction reading starts"
python gleb_diag_backreaction.py > gleb_diag_backreaction_run1_output.txt 2>&1
echo "$(stamp) back-reaction reading finished; analysis starts"
python gleb_analyze.py > gleb_analyze_run1_output.txt 2>&1
echo "$(stamp) analysis finished; chain done"
