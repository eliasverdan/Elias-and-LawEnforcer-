#!/bin/sh
# GL-M: one worker's chain after set D (at most three chains at once: k = 0, 1, 2 of 3).
# Usage: sh run_chain.sh <k>   (from glm/). Each step resumes if its .jsonl already holds finished jobs.
k=$1
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
python glm_flat.py $k 3 > glm_flat_w${k}_run1_output.txt 2>&1
for S in V C B F T; do
  python glm_window.py $S $k 3 > glm_window_${S}_w${k}_run1_output.txt 2>&1
done
echo "chain $k finished" >> run_chain_w${k}_done.txt
