"""Development test of bau_common on SYNTHETIC textures only (no T0 input: D replaced), for speed and fast/exact
consistency.  Not part of the protocol's evidence."""
import sys
import time
import pathlib

HERE = pathlib.Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3] / 'scripts'))
import bau_common as B  # noqa: E402
import numpy as np  # noqa: E402

D_SYN = np.array([2e-3, 1.0, 60.0])            # synthetic Dirac masses (not T0)
rng = np.random.default_rng(5)
A = rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))
V_SYN, _ = np.linalg.qr(A)

t0 = time.time()
tabs = B.build_tables()
print('tables %.0f s' % (time.time() - t0))

for typeII, hist in ((True, 'H1'), (True, 'H2'), (False, 'H2')):
    card = B.Card('SYN', typeII, VL=V_SYN, D=D_SYN, history=hist)
    U = B.sobol_points(card.dim, 13, 123)
    for bits in card.branches[:3]:
        t0 = time.time()
        R = B.fast_eval(card, U, bits, tabs)
        dt = time.time() - t0
        fin = np.isfinite(R)
        print('typeII %s %s branch %s: %d pts in %.2f s (%.1f us/pt); accepted %d; R max %.3e'
              % (typeII, hist, bits, len(U), dt, dt / len(U) * 1e6, fin.sum(), np.max(np.where(fin, R, -np.inf)) if fin.any() else np.nan))
        if fin.sum() == 0:
            continue
        top = np.argsort(-np.where(fin, R, -np.inf))[:3]
        for t in top:
            t1 = time.time()
            x, r = B.polish(card, U[t], bits, tabs, maxiter=200)
            t2 = time.time()
            e = B.exact_eval(card, x, bits)
            t3 = time.time()
            print('    start %.3e -> polished %.3e (%.1f s) ; exact R_lo %.3e R_hi %.3e hier %s staged %s M %s (%.1f s)'
                  % (R[t], r, t2 - t1, e.get('R_lo', np.nan), e.get('R_hi', np.nan), e.get('hierarchical'),
                     e.get('staged'), np.array2string(np.array(e.get('M', [np.nan] * 3)), precision=2), t3 - t2))
