export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py -3.11 flow_run.py D5681_c05 D 0.5681 0.5 30 1 > flow_D5681_c05.log 2>&1
py -3.11 flow_run.py D03_c05 D 0.3 0.5 30 2 > flow_D03_c05.log 2>&1
py -3.11 flow_run.py S1e5_c05 S 1e-5 0.5 30 3 > flow_S1e5_c05.log 2>&1
