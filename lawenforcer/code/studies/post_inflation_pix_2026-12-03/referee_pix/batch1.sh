#!/bin/sh
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for a in "RI_k1 0.3468 iii 1e11 TD" "RI_k1 0.4515 iii 1e11 TD" "RI_k1 0.3468 iii ceil TD" "RI_k1 0.4515 iii ceil TD" "RI_k1 0.4515 ii 1e11 TD" "RI_k1 0.3468 ii 1e11 TD"; do
  py -3.11 -B ref_cell.py $a > "log_$(echo $a | tr ' ' '_').txt" 2>&1 &
done
wait
echo ALLDONE
