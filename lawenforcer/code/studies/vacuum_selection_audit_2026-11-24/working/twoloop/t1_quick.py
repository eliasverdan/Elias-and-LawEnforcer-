"""Quick timing/sanity test of the Task B machinery at one point (no result used)."""
import sys, math, time
import numpy as np
import tl_paths
import tl_common as T
import taskB

sys.stdout.reconfigure(encoding='utf-8')
m = T.model(); poly = T.Poly(); lib0 = T.library(m.C)
for mode in ('1L', '2L'):
    t1 = time.time()
    o = taskB.analyse(m, poly, 1e16, 1.0, 'D', 0.5681, mode, lib0, n_random=6, n_each=1)
    print(mode, {k: v for k, v in o.items() if k not in ('lib_values', 'minima', 'g_star', 'fam_star', 'g_b', 'fam_b')}, time.time() - t1, flush=True)
    for mn in o.get('minima', []):
        print('   ', mn)
