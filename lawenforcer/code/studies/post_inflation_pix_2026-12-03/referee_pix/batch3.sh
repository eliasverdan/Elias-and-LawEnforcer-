#!/bin/sh
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for a in "RI_k1 0.4515 i 1e11 TD --alpha 0.01" "RI_k1 0.4515 i ceil TD --alpha 0.01" "RI_k1 0.4515 iii ceil TD --alpha 0.01" "RI_k1 0.4515 i 1e10 TD --alpha 0.01"; do
  py -3.11 -B ref_cell.py $a > "log3_$(echo $a | tr ' ' '_').txt" 2>&1 &
done
wait
echo ALLDONE
