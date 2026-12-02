export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
until grep -q DONE flow_S1e5_c05.log 2>/dev/null; do sleep 10; done
py -3.11 make_found.py > make_found.log 2>&1
py -3.11 scan_subset.py > scan_subset.log 2>&1
