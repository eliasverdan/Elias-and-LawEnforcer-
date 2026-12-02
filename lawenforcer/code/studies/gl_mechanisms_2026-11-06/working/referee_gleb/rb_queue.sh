#!/bin/bash
# referee job queue (one process at a time, beside rb8_order.py): waits for rb7b_iv.py to finish its 11 records
export PYTHONIOENCODING=utf-8 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
until [ -f rb7b_iv.jsonl ] && [ "$(wc -l < rb7b_iv.jsonl)" -ge 11 ] || grep -q Traceback rb7b_iv_run1_output.txt; do sleep 3; done
sleep 5
python -W ignore rb7c_iv_e4.py > rb7c_iv_e4_run1_output.txt 2>&1; echo "rb7c exit $?"
python -W ignore rb10_c2_r7.py > rb10_c2_r7_run1_output.txt 2>&1; echo "rb10 exit $?"
python -W ignore rb4_scale.py P2 > rb4_scale_P2_run1_output.txt 2>&1; echo "rb4 P2 exit $?"
python -W ignore rb9_fp_plain.py > rb9_fp_plain_run1_output.txt 2>&1; echo "rb9 exit $?"
echo queue done
