"""s2_posthoc_equalizers.py -- Test S2, post-hoc (after the decisive runs; no condition evaluated): how the orbits'
first-order equalizers A_EQ(H) sit inside each other. For each ordered pair (X, Y) it prints whether
A_EQ(X) is contained in A_EQ(Y) (joint real span equal to dim A_EQ(Y)), and lists equal pairs.
Usage: python s2_posthoc_equalizers.py > s2_posthoc_equalizers_run1_output.txt   (from working/)
"""
import sys
import time
import hashlib
import pathlib

sys.dont_write_bytecode = True
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s2_lib as L


def say(*a):
    print(*a, flush=True)


say('s2_posthoc_equalizers.py started (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
say('source_sha256 s2_posthoc_equalizers.py =', hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest())
say('source_sha256 s2_lib.py                =', hashlib.sha256((HERE / 's2_lib.py').read_bytes()).hexdigest())
R = L.orbit_reps()
Q = {}
for o, H in R.items():
    A = L.equalizer(L.maj_L(H / np.linalg.norm(H)))
    Q[o] = np.array([L.vecR(x) for x in L.real_span(A)])
names = list(R)
say('dims: %s' % {o: Q[o].shape[0] for o in names})
say('containments A_EQ(X) in A_EQ(Y), X != Y (rows X):')
for x in names:
    inside = [y for y in names if y != x and
              np.linalg.matrix_rank(np.vstack([Q[x], Q[y]]), tol=1e-8) == Q[y].shape[0]]
    say('  %-11s in %s' % (x, inside))
say('done (UTC)', time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
