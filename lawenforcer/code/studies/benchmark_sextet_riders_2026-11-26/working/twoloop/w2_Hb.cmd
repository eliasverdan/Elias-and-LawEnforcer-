@echo off
set OPENBLAS_NUM_THREADS=1
set OMP_NUM_THREADS=1
set TL_POINT=K1p191
py -3.11 -u -B tl_controls.py > ctl_K1p191_log.txt 2>&1
set TL_POINT=H_b
py -3.11 -u -B tl_ri_run.py 1 > log_ri_run_H_b_k1.txt 2>&1
py -3.11 -u -B tl_ri_run.py 2 > log_ri_run_H_b_k2.txt 2>&1
py -3.11 -u -B tl_ri_run.py 0.5 > log_ri_run_H_b_k0.5.txt 2>&1
