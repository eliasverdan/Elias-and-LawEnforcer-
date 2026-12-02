"""Referee check R4d: why the script's two_loop() misses four prefiltered solutions. Imports g5_scan.py as a module
(its top level only prints hashes and builds the engine; controls() and test() do not run) and evaluates its own F2 on
its own 36-point grid around the roots found by r4_rge.py / r4b_refine.py. Run: python -B r4d_missed.py"""
import os, sys, math, pathlib, io, contextlib
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
from fractions import Fraction as Fr
import numpy as np
W = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(W))
sys.dont_write_bytecode = True
with contextlib.redirect_stdout(io.StringIO()):
    import g5_scan as g5
grid = np.linspace(math.log(1e2), math.log(1e19), 36)
for (k3, k, kt), root in (((19, 18, Fr(5)), 1.775e18), ((20, 19, Fr(17, 3)), 1.086e18), ((23, 22, Fr(7)), 8.549e17),
                          ((24, 23, Fr(23, 3)), 5.911e17), ((8, 7, Fr(25, 3)), 1.278e5)):
    j = int(np.searchsorted(grid, math.log(root)))
    vals = []
    for L in (grid[j - 1], grid[j]):
        r = g5.F2(L, k3, k, kt)
        vals.append('mR %.2e: %s' % (math.exp(L), 'None' if r is None else 'F2 %+.4f mu %.2e' % (r[0], r[1])))
    print('(%d;%d,%d; kt %s) root %.3e  grid neighbours: %s' % (k3, k, k, kt, root, ' | '.join(vals)))
