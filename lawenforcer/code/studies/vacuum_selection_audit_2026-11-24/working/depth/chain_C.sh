export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
until grep -q DONE lamb_T1.log; do sleep 10; done
py -3.11 ctrl_rg.py > ctrl_rg.log 2>&1
bash flows_B.sh
