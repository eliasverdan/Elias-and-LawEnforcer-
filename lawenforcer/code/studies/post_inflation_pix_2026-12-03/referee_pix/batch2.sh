#!/bin/sh
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for a in "RI_k1 0.42 1e10 TD 0.98" "RI_k1 0.42 1e10 TI 0.98" "RI_k1 0.4515 ceil TD 0.98" "RI_k1 0.3468 1e11 TI 0.98" "RI_k1 0.42 1e10 TD 1.02" "RI_k2 0.4515 1e10 TD 0.98"; do
  py -3.11 -B ref_v1.py $a 700 > "logv1_$(echo $a | tr ' ' '_').txt" 2>&1 &
done
wait
echo ALLDONE
