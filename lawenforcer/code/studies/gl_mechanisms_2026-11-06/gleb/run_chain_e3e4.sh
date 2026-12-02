#!/usr/bin/env bash
# GL-EB orchestration after E-2 (protocol s.8), never more than two python processes of this test at a time.
#   slot A: (E-3 ATT, started by its own watcher at 20:15Z) -> E-4 MAIN worker 0
#   slot B: wait for E-2 P2 -> E-3 LN -> E-3 ONE -> E-4 MAIN worker 1
#   then:   E-4 FINE (2 workers) -> E-4 COARSE (2 workers) -> E-4 WIDE (2 workers)
# Printed output: <script>_<part>[_w<k>]_run1_output.txt beside the scripts.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONIOENCODING=utf-8
stamp() { date -u +"%Y-%m-%dT%H:%M:%SZ"; }
waitfor() { until grep -q "done$\|Traceback" "$1" 2>/dev/null; do sleep 15; done; }
slotA() {
  waitfor gleb_e3_ATT_run1_output.txt
  echo "$(stamp) slot A: E-3 ATT finished; E-4 MAIN w0 starts"
  python gleb_e4.py 0 2 MAIN > gleb_e4_MAIN_w0_run1_output.txt 2>&1
  echo "$(stamp) slot A: E-4 MAIN w0 finished"
}
slotB() {
  waitfor gleb_e2_P2_run2_output.txt
  echo "$(stamp) slot B: E-2 P2 finished; E-3 LN starts"
  python gleb_e3.py LN > gleb_e3_LN_run1_output.txt 2>&1
  echo "$(stamp) slot B: E-3 LN finished; E-3 ONE starts"
  python gleb_e3.py ONE > gleb_e3_ONE_run1_output.txt 2>&1
  echo "$(stamp) slot B: E-3 ONE finished; E-4 MAIN w1 starts"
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
echo "$(stamp) E-4 FINE finished; E-4 COARSE starts"
python gleb_e4.py 0 2 COARSE > gleb_e4_COARSE_w0_run1_output.txt 2>&1 &
python gleb_e4.py 1 2 COARSE > gleb_e4_COARSE_w1_run1_output.txt 2>&1 &
wait
echo "$(stamp) E-4 COARSE finished; E-4 WIDE starts"
python gleb_e4.py 0 2 WIDE > gleb_e4_WIDE_w0_run1_output.txt 2>&1 &
python gleb_e4.py 1 2 WIDE > gleb_e4_WIDE_w1_run1_output.txt 2>&1 &
wait
echo "$(stamp) E-4 WIDE finished; chain done"
