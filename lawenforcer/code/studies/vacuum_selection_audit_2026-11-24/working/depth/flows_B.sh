export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py -3.11 flow_run.py D5681_c1 D 0.5681 1.0 14 4 1.0 1e16 -1.6 > flow_D5681_c1.log 2>&1
py -3.11 flow_run.py D03_c1 D 0.3 1.0 14 5 1.0 1e16 -1.6 > flow_D03_c1.log 2>&1
py -3.11 flow_run.py S1e5_c1 S 1e-5 1.0 14 6 1.0 1e16 -1.6 > flow_S1e5_c1.log 2>&1
