@echo off
set OPENBLAS_NUM_THREADS=1
set OMP_NUM_THREADS=1
set TL_POINT=H_b
py -3.11 -u -B tl_bv_run.py 1 > log_bv_run_H_b_x1.txt 2>&1
py -3.11 -u -B tl_bv_btreat.py 2 0.5 > log_bv_btreat_H_b.txt 2>&1
